#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <algorithm>
#include <vector>
#include "h5utilities.h"

#include "mpi/EnzoMpiFOF.h"
#include "allvars.h"
#include "proto.h"

// Orchestrates distributed Subfind substructure identification across all FOF halos and writes
// final binary, ASCII, and HDF5 halo/subhalo catalogues.
//
// Pipeline role & batching:
//   Iterates over GroupDatAll in descending particle-count order in batches of up to NTask
//   halos (at most one halo per rank). Each active rank gathers its halo via get_particles,
//   shifts coordinates periodically around Pbuf[0].Pos, calls do_subfind_in_group, wraps
//   positions back into [0, BoxSize], and streams results to rank 0 via
//   gather_subfind_batch_root in deterministic descending-group-size order.
//
// Algorithm steps:
//   Step 1: Format temporary per-field shard filenames and shell cat concatenation commands.
//   Step 2: Rank 0 opens FOF catalogue/property files and writes ASCII and HDF5 headers.
//   Step 3: Rank 0 opens binary particle, subhalo topology, and subhalo property files.
//   Step 4: Gather each batch of halos, recenter periodically, and run do_subfind_in_group.
//   Step 5: Stream each batch to rank 0, compute properties, and write binary/ASCII/HDF5 data.
//   Step 6: Rank 0 closes handles, writes NSubGroupsAll, concatenates shards, and unlinks them.
//
// MPI invariants:
//   All ranks participate in get_particles and gather_subfind_batch_root for every batch;
//   all file I/O runs exclusively on rank 0. Active ranks allocate Pbuf, sublen, and suboffset
//   (sized max(1, len / DesLinkNgb)) per batch and release them before the next batch.
void subfind(char *particles_fname, char *catalogue_fname, char *subhalo_fname,
             char *parttypes_fname, char *partids_fname, char *subprop_fname, char *prop_fname,
             char *sparticles_fname5, char *scataloguetxt) {
  FILE *fd = NULL, *fdpart = NULL, *fdlen = NULL, *fdoffset = NULL, *fdparent = NULL,
       *fdtypes = NULL, *fdids = NULL;
  FILE *fdsubcenter = NULL, *fdsubmtot = NULL, *fdsubmgas = NULL, *fdsubmstars = NULL,
       *fdsubsfr = NULL, *fdsubmcloud = NULL;
  FILE *fdcenter = NULL, *fdmtot = NULL, *fdmgas = NULL, *fdmstars = NULL, *fdsfr = NULL,
       *fdmcloud = NULL;
  FILE *fdtxt = NULL;
  char buflen[500], bufoffset[500], bufparent[500], bufcount[500], command[5000];
  char bufsubcenter[500], bufsubmtot[500], bufsubmgas[500], bufsubmstars[500], bufsubsfr[500],
      bufsubmcloud[500], commandsubprop[5000];
  char bufcenter[500], bufmtot[500], bufmgas[500], bufmstars[500], bufsfr[500], bufmcloud[500],
      commandprop[5000];
  int i, k, dim, gr, task, head = 0, len = 0, nsubs = 0, offset, start = 0, NSubGroupsAll = 0;
  int ntot, _idx;
  char ctype;
  float cm[3], cmv[3], AM[3], mtot, mgas, mstars, sfr, mcloud, redshift, spin, vrms;
  float mvir, rvir;
  float corner[3];
  struct particle_data *Pbuf = NULL;
  int *sublen = NULL, *suboffset = NULL;

  char halo_name[200];
  PINT *TempPINT;
  double *temp;

  hid_t file_id = -1, dset_id, dspace_id, group_id;
  hsize_t hdims[2];

  // Step 1: Build temporary per-field shard paths and cat commands for final assembly.
  enzo::format_to_buf(buflen, "{}.len", subhalo_fname);
  enzo::format_to_buf(bufoffset, "{}.offset", subhalo_fname);
  enzo::format_to_buf(bufparent, "{}.parent", subhalo_fname);
  enzo::format_to_buf(bufcount, "{}.count", subhalo_fname);
  enzo::format_to_buf(command, sizeof(command), "cat {} {} {} {} > {}", bufcount, buflen, bufoffset,
                      bufparent, subhalo_fname);

  enzo::format_to_buf(bufsubcenter, "{}.subcenter", subhalo_fname);
  enzo::format_to_buf(bufsubmtot, "{}.submtot", subhalo_fname);
  enzo::format_to_buf(bufsubmgas, "{}.submgas", subhalo_fname);
  enzo::format_to_buf(bufsubmstars, "{}.submstars", subhalo_fname);
  enzo::format_to_buf(bufsubsfr, "{}.subsfr", subhalo_fname);
  enzo::format_to_buf(bufsubmcloud, "{}.submcloud", subhalo_fname);
  enzo::format_to_buf(commandsubprop, sizeof(commandsubprop), "cat {} {} {} {} {} {} {} > {}",
                      bufcount, bufsubcenter, bufsubmtot, bufsubmgas, bufsubmstars, bufsubsfr,
                      bufsubmcloud, subprop_fname);

  enzo::format_to_buf(bufcenter, "{}.center", catalogue_fname);
  enzo::format_to_buf(bufmtot, "{}.mtot", catalogue_fname);
  enzo::format_to_buf(bufmgas, "{}.mgas", catalogue_fname);
  enzo::format_to_buf(bufmstars, "{}.mstars", catalogue_fname);
  enzo::format_to_buf(bufsfr, "{}.sfr", catalogue_fname);
  enzo::format_to_buf(bufmcloud, "{}.mcloud", catalogue_fname);
  enzo::format_to_buf(commandprop, sizeof(commandprop), "cat {} {} {} {} {} {} > {}", bufcenter,
                      bufmtot, bufmgas, bufmstars, bufsfr, bufmcloud, prop_fname);

  // Step 2: Open FOF catalogue/property files on rank 0 and write ASCII and HDF5 headers.
  if (ThisTask == 0) {
    enzo::print("writing group catalogue...\n");

    if (!(fd = fopen(catalogue_fname, "w"))) {
      enzo::print("can't open file `{}`\n", catalogue_fname);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    fwrite(&NgroupsAll, sizeof(int), 1, fd);

    for (gr = NgroupsAll - 1; gr >= 0; gr--)
      fwrite(&GroupDatAll[gr].Len, sizeof(int), 1, fd);

    for (gr = NgroupsAll - 1, offset = 0; gr >= 0; gr--) {
      fwrite(&offset, sizeof(int), 1, fd);
      offset += GroupDatAll[gr].Len;
    }

    // Open separate temporary shard files for parent halo properties (concatenated later).
    if (!(fdcenter = fopen(bufcenter, "w"))) {
      enzo::print("can't open file `{}`\n", bufcenter);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdmtot = fopen(bufmtot, "w"))) {
      enzo::print("can't open file `{}`\n", bufmtot);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdmgas = fopen(bufmgas, "w"))) {
      enzo::print("can't open file `{}`\n", bufmgas);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdmstars = fopen(bufmstars, "w"))) {
      enzo::print("can't open file `{}`\n", bufmstars);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdsfr = fopen(bufsfr, "w"))) {
      enzo::print("can't open file `{}`\n", bufsfr);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdmcloud = fopen(bufmcloud, "w"))) {
      enzo::print("can't open file `{}`\n", bufmcloud);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    fwrite(&NgroupsAll, sizeof(int), 1, fdcenter);

    enzo::print(stdout, "Saving subhalo list to {}\n", scataloguetxt);
    enzo::print(stdout, "Saving (sub)halo particle list to {}\n", sparticles_fname5);

    if ((fdtxt = fopen(scataloguetxt, "w")) == NULL) {
      enzo::print("can't open file `{}`\n", scataloguetxt);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    // Write header

    redshift = 1.0 / Time - 1.0;
    enzo::print(fdtxt, "# Scale factor = {:g}\n", Time);
    enzo::print(fdtxt, "# Redshift = {:f}\n", redshift);
    //fprintf(fdtxt, "# Number of subhalos = %"ISYM"\n", AllVars.NgroupsAll);
    enzo::print(fdtxt, "#\n");
    enzo::print(fdtxt, "# Column 1.  Center of mass (x)\n");
    enzo::print(fdtxt, "# Column 2.  Center of mass (y)\n");
    enzo::print(fdtxt, "# Column 3.  Center of mass (z)\n");
    enzo::print(fdtxt, "# Column 4.  Subhalo number\n");
    enzo::print(fdtxt, "# Column 5.  Parent halo number\n");
    enzo::print(fdtxt, "# Column 6.  First particle in halo particle list\n");
    enzo::print(fdtxt, "#            --> All subgroup particles are consecutively listed in\n");
    enzo::print(fdtxt, "#                particle list (if written)\n");
    enzo::print(fdtxt, "# Column 7.  Number of particles\n");
    enzo::print(fdtxt, "# Column 8.  Halo mass [solar masses]\n");
    enzo::print(fdtxt, "# Column 9.  Stellar mass [solar masses]\n");
    enzo::print(fdtxt, "# Column 10. Mean x-velocity [km/s]\n");
    enzo::print(fdtxt, "# Column 11. Mean y-velocity [km/s]\n");
    enzo::print(fdtxt, "# Column 12. Mean z-velocity [km/s]\n");
    enzo::print(fdtxt, "# Column 13. Velocity dispersion [km/s]\n");
    enzo::print(fdtxt, "# Column 14. Mean x-angular momentum [Mpc * km/s]\n");
    enzo::print(fdtxt, "# Column 15. Mean y-angular momentum [Mpc * km/s]\n");
    enzo::print(fdtxt, "# Column 16. Mean z-angular momentum [Mpc * km/s]\n");
    enzo::print(fdtxt, "# Column 17. Spin parameter\n");
    enzo::print(fdtxt, "#\n");
    // Emit Partiview datavar metadata matching the ASCII subhalo catalog columns.
    enzo::print(fdtxt,
                "# datavar lines are for partiview.  Ignore them if you're not partiview.\n");
    enzo::print(fdtxt, "#\n");
    enzo::print(fdtxt, "datavar 1 subhalo_number\n");
    enzo::print(fdtxt, "datavar 2 parent_number\n");
    enzo::print(fdtxt, "datavar 3 particle_offset\n");
    enzo::print(fdtxt, "datavar 4 number_of_particles\n");
    enzo::print(fdtxt, "datavar 5 halo_mass\n");
    enzo::print(fdtxt, "datavar 6 stellar_mass\n");
    enzo::print(fdtxt, "datavar 7 x_velocity\n");
    enzo::print(fdtxt, "datavar 8 y_velocity\n");
    enzo::print(fdtxt, "datavar 9 z_velocity\n");
    enzo::print(fdtxt, "datavar 10 velocity_dispersion\n");
    enzo::print(fdtxt, "datavar 11 x_angular_momentum\n");
    enzo::print(fdtxt, "datavar 12 y_angular_momentum\n");
    enzo::print(fdtxt, "datavar 13 z_angular_momentum\n");
    enzo::print(fdtxt, "datavar 14 spin\n");
    enzo::print(fdtxt, "\n");

    file_id = H5Fcreate(sparticles_fname5, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    group_id = H5Gcreate(file_id, "/Parameters", 0);
    writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Redshift", &redshift);
    writeScalarAttribute(group_id, H5T_NATIVE_DOUBLE, "Scale Factor", &Time);
    writeScalarAttribute(group_id, H5T_NATIVE_INT, "Number of groups", &NgroupsAll);
    H5Gclose(group_id);

  }  // ENDIF TASK 0

  // Step 3: Open binary particle lists and subhalo topology/property shard files on rank 0.
  if (ThisTask == 0) {
    enzo::print("finding subhaloes...\n");

    if (!(fdpart = fopen(particles_fname, "w"))) {
      enzo::print("can't open file `{}`\n", particles_fname);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdtypes = fopen(parttypes_fname, "w"))) {
      enzo::print("can't open file `{}`\n", parttypes_fname);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdids = fopen(partids_fname, "w"))) {
      enzo::print("can't open file `{}`\n", partids_fname);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    for (gr = NgroupsAll - 1, ntot = 0; gr >= 0; gr--)
      ntot += GroupDatAll[gr].Len;

    fwrite(&ntot, sizeof(int), 1, fdpart);
    fwrite(&ntot, sizeof(int), 1, fdtypes);
    fwrite(&ntot, sizeof(int), 1, fdids);

    // Open temporary subhalo length, particle-offset, and parent-ID topology shards.
    if (!(fdlen = fopen(buflen, "w"))) {
      enzo::print("can't open file `{}`\n", buflen);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdoffset = fopen(bufoffset, "w"))) {
      enzo::print("can't open file `{}`\n", bufoffset);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdparent = fopen(bufparent, "w"))) {
      enzo::print("can't open file `{}`\n", bufparent);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdsubcenter = fopen(bufsubcenter, "w"))) {
      enzo::print("can't open file `{}`\n", bufsubcenter);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    // Open temporary subhalo mass, gas, star, SFR, and cold-cloud property shards.
    if (!(fdsubmtot = fopen(bufsubmtot, "w"))) {
      enzo::print("can't open file `{}`\n", bufsubmtot);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdsubmgas = fopen(bufsubmgas, "w"))) {
      enzo::print("can't open file `{}`\n", bufsubmgas);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdsubmstars = fopen(bufsubmstars, "w"))) {
      enzo::print("can't open file `{}`\n", bufsubmstars);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdsubsfr = fopen(bufsubsfr, "w"))) {
      enzo::print("can't open file `{}`\n", bufsubsfr);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    if (!(fdsubmcloud = fopen(bufsubmcloud, "w"))) {
      enzo::print("can't open file `{}`\n", bufsubmcloud);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }
  }

  // Step 4: Process FOF halos in batches of min(NTask, gr + 1), one halo per active rank.
  for (gr = NgroupsAll - 1; gr >= 0;) {
    const int batch_tasks = std::min(NTask, gr + 1);
    std::vector<int> batch_lens(static_cast<std::size_t>(batch_tasks), 0);
    for (task = 0; task < batch_tasks; task++) {
      batch_lens[static_cast<std::size_t>(task)] = GroupDatAll[gr - task].Len;
      if (ThisTask == task) {
        head = GroupDatAll[gr - task].Tag;
        len = GroupDatAll[gr - task].Len;
        const int max_subs = std::max(1, len / DesLinkNgb);
        sublen = static_cast<int *>(mymalloc(max_subs * sizeof(int)));
        suboffset = static_cast<int *>(mymalloc(max_subs * sizeof(int)));
        Pbuf = static_cast<struct particle_data *>(mymalloc(sizeof(struct particle_data) * len));
      }
      get_particles(task, head, len, Pbuf);
    }

    nsubs = 0;
    if (ThisTask < batch_tasks) {
      len = GroupDatAll[gr - ThisTask].Len;

      for (k = 0; k < 3; k++)
        corner[k] = Pbuf[0].Pos[k];

      for (i = 0; i < len; i++)
        for (k = 0; k < 3; k++)
          Pbuf[i].Pos[k] = periodic(Pbuf[i].Pos[k] - corner[k]);

      nsubs = do_subfind_in_group(Pbuf, len, sublen, suboffset);

      for (i = 0; i < len; i++)
        for (k = 0; k < 3; k++)
          Pbuf[i].Pos[k] = periodic_wrap(Pbuf[i].Pos[k] + corner[k]);
    }

    // Step 5: Stream batch results to rank 0 in descending halo-size order and emit records.
    enzo::mpi::fof::gather_subfind_batch_root(
        batch_tasks, ThisTask, nsubs, sublen, suboffset, Pbuf, batch_lens.data(),
        [&](int task_idx, int grp_nsubs, int *grp_sublen, int *grp_suboffset,
            struct particle_data *grp_pbuf, int grp_len) {
          std::vector<int> local_fsuboffset(static_cast<std::size_t>(std::max(0, grp_nsubs)), 0);
          std::vector<int> global_suboffset(static_cast<std::size_t>(std::max(0, grp_nsubs)), 0);
          std::vector<float> grp_msub(static_cast<std::size_t>(std::max(0, grp_nsubs)), 0.0f);

          // Write binary subhalo lengths and global cumulative offsets across parent halos.
          if (grp_nsubs > 0) {
            for (i = 0; i < grp_nsubs; i++) {
              local_fsuboffset[static_cast<std::size_t>(i)] = grp_suboffset[i];
              global_suboffset[static_cast<std::size_t>(i)] = grp_suboffset[i] + start;
            }
            fwrite(grp_sublen, sizeof(int), grp_nsubs, fdlen);
            fwrite(global_suboffset.data(), sizeof(int), grp_nsubs, fdoffset);
          }

          const int bin_parent = NgroupsAll - (gr - task_idx);
          for (i = 0; i < grp_nsubs; i++)
            fwrite(&bin_parent, sizeof(int), 1, fdparent);

          for (i = 0; i < grp_len; i++)
            fwrite(&grp_pbuf[i].Pos[0], sizeof(double), 3, fdpart);
          for (i = 0; i < grp_len; i++)
            fwrite(&grp_pbuf[i].PartID, sizeof(PINT), 1, fdids);
          for (i = 0; i < grp_len; i++) {
            ctype = grp_pbuf[i].Type;
            fwrite(&ctype, sizeof(char), 1, fdtypes);
          }

          fwrite(&grp_nsubs, sizeof(int), 1, fd);

          // Compute and write per-subhalo properties (subgroup flag 1) and ASCII rows.
          const int txt_parent = NgroupsAll - (gr - task_idx) - 1;
          for (i = 0; i < grp_nsubs; i++) {
            get_properties(grp_pbuf + local_fsuboffset[static_cast<std::size_t>(i)], grp_sublen[i],
                           cm, &mtot, &mgas, &mstars, &sfr, &mcloud, 1, cmv, &mvir, &rvir, AM,
                           &vrms, &spin);
            grp_msub[static_cast<std::size_t>(i)] = mtot;
            fwrite(cm, sizeof(float), 3, fdsubcenter);
            fwrite(&mtot, sizeof(float), 1, fdsubmtot);
            fwrite(&mgas, sizeof(float), 1, fdsubmgas);
            fwrite(&mstars, sizeof(float), 1, fdsubmstars);
            fwrite(&sfr, sizeof(float), 1, fdsubsfr);
            fwrite(&mcloud, sizeof(float), 1, fdsubmcloud);

            enzo::print(fdtxt,
                        "{:12.6g} {:12.6g} {:12.6g} {:12d} {:12d} {:12d} {:12d} {:12.6g} {:12.6g} "
                        "{:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g}\n",
                        cm[0], cm[1], cm[2], i, txt_parent,
                        global_suboffset[static_cast<std::size_t>(i)], grp_sublen[i], mtot, mstars,
                        cmv[0], cmv[1], cmv[2], vrms, AM[0], AM[1], AM[2], spin);
          }

          get_properties(grp_pbuf, grp_len, cm, &mtot, &mgas, &mstars, &sfr, &mcloud, 1, cmv, &mvir,
                         &rvir, AM, &vrms, &spin);
          fwrite(cm, sizeof(float), 3, fdcenter);
          fwrite(&mtot, sizeof(float), 1, fdmtot);
          fwrite(&mgas, sizeof(float), 1, fdmgas);
          fwrite(&mstars, sizeof(float), 1, fdmstars);
          fwrite(&sfr, sizeof(float), 1, fdsfr);
          fwrite(&mcloud, sizeof(float), 1, fdmcloud);

          // Repack particle positions (normalized to BoxSize) and IDs for HDF5 output.
          temp = static_cast<double *>(malloc(3 * grp_len * sizeof(double)));
          TempPINT = static_cast<PINT *>(malloc(grp_len * sizeof(PINT)));
          _idx = 0;
          for (dim = 0; dim < 3; dim++)
            for (i = 0; i < grp_len; i++, _idx++)
              temp[_idx] = grp_pbuf[i].Pos[dim] / BoxSize;
          for (i = 0; i < grp_len; i++)
            TempPINT[i] = grp_pbuf[i].PartID;

          enzo::format_to_buf(halo_name, "Halo{:08d}", txt_parent);
          group_id = H5Gcreate(file_id, halo_name, 0);
          writeScalarAttribute(group_id, H5T_NATIVE_INT, "NumberOfSubhalos", &grp_nsubs);
          writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Total Mass", &mtot);
          writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Stellar Mass", &mstars);
          writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Spin parameter", &spin);
          writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Velocity dispersion", &vrms);
          writeArrayAttribute(group_id, H5T_NATIVE_FLOAT, 3, "Center of mass", cm);
          writeArrayAttribute(group_id, H5T_NATIVE_FLOAT, 3, "Mean velocity [km/s]", cmv);
          writeArrayAttribute(group_id, H5T_NATIVE_FLOAT, 3, "Angular momentum [Mpc * km/s]", AM);

          // Write 1D subhalo mass, size, and halo-local offset datasets when subhalos exist.
          if (grp_nsubs > 0) {
            hdims[0] = static_cast<hsize_t>(grp_nsubs);
            hdims[1] = 1;
            dspace_id = H5Screate_simple(1, hdims, NULL);
            dset_id = H5Dcreate(group_id, "Subhalo Mass", H5T_NATIVE_FLOAT, dspace_id, H5P_DEFAULT);
            H5Dwrite(dset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     static_cast<void *>(grp_msub.data()));
            H5Sclose(dspace_id);
            H5Dclose(dset_id);

            dspace_id = H5Screate_simple(1, hdims, NULL);
            dset_id = H5Dcreate(group_id, "Subhalo Size", H5T_NATIVE_INT, dspace_id, H5P_DEFAULT);
            H5Dwrite(dset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     static_cast<void *>(grp_sublen));
            H5Sclose(dspace_id);
            H5Dclose(dset_id);

            dspace_id = H5Screate_simple(1, hdims, NULL);
            dset_id = H5Dcreate(group_id, "Subhalo Offset", H5T_NATIVE_INT, dspace_id, H5P_DEFAULT);
            H5Dwrite(dset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     static_cast<void *>(local_fsuboffset.data()));
            H5Sclose(dspace_id);
            H5Dclose(dset_id);
          }

          // Write 2D (3 x grp_len) positions and 1D (grp_len) IDs, then release scratch.
          hdims[0] = 3;
          hdims[1] = static_cast<hsize_t>(grp_len);
          dspace_id = H5Screate_simple(2, hdims, NULL);
          dset_id =
              H5Dcreate(group_id, "Particle Position", H5T_NATIVE_DOUBLE, dspace_id, H5P_DEFAULT);
          H5Dwrite(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                   static_cast<void *>(temp));
          H5Sclose(dspace_id);
          H5Dclose(dset_id);

          hdims[0] = static_cast<hsize_t>(grp_len);
          hdims[1] = 1;
          dspace_id = H5Screate_simple(1, hdims, NULL);
          dset_id = H5Dcreate(group_id, "Particle ID", enzo::hdf5_mem_type<PINT>(), dspace_id,
                              H5P_DEFAULT);
          H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                   static_cast<void *>(TempPINT));
          H5Sclose(dspace_id);
          H5Dclose(dset_id);

          H5Gclose(group_id);

          free(temp);
          free(TempPINT);

          start += grp_len;
          NSubGroupsAll += grp_nsubs;
        });

    if (ThisTask < batch_tasks) {
      free(Pbuf);
      Pbuf = NULL;
      free(suboffset);
      suboffset = NULL;
      free(sublen);
      sublen = NULL;
    }

    gr -= batch_tasks;
  }

  // Step 6: Close all handles on rank 0, record NSubGroupsAll, concatenate, and unlink shards.
  if (ThisTask == 0) {
    H5Fclose(file_id);
    fclose(fdtxt);
    fclose(fdpart);
    fclose(fdids);
    fclose(fdlen);
    fclose(fdoffset);
    fclose(fdparent);
    fclose(fdtypes);
    fclose(fdsubcenter);
    fclose(fdsubmtot);
    fclose(fdsubmgas);
    fclose(fdsubmstars);
    fclose(fdsubsfr);
    fclose(fdsubmcloud);
    fclose(fdcenter);
    fclose(fdmtot);
    fclose(fdmgas);
    fclose(fdmstars);
    fclose(fdsfr);
    fclose(fdmcloud);
    fclose(fd);

    if (!(fd = fopen(bufcount, "w"))) {
      enzo::print("can't open file `{}`\n", bufcount);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }
    fwrite(&NSubGroupsAll, sizeof(int), 1, fd);
    enzo::print("NSubGroupsAll= {}\n", NSubGroupsAll);
    fclose(fd);

    // Merge per-field shards into final .subcat, .subprop, and .fofprop files and clean up.
    if (system(command) != 0) {
      enzo::print(stderr, "P-GroupFinder: command failed: {}\n", command);
    }
    if (system(commandsubprop) != 0) {
      enzo::print(stderr, "P-GroupFinder: command failed: {}\n", commandsubprop);
    }
    if (system(commandprop) != 0) {
      enzo::print(stderr, "P-GroupFinder: command failed: {}\n", commandprop);
    }

    enzo::print("{} \n", commandsubprop);

    unlink(bufcount);
    unlink(buflen);
    unlink(bufoffset);
    unlink(bufparent);
    unlink(bufsubcenter);
    unlink(bufsubmtot);
    unlink(bufsubmgas);
    unlink(bufsubmstars);
    unlink(bufsubsfr);
    unlink(bufsubmcloud);
    unlink(bufcenter);
    unlink(bufmtot);
    unlink(bufmgas);
    unlink(bufmstars);
    unlink(bufsfr);
    unlink(bufmcloud);

    enzo::print("done.\n");
  }
}

// Identifies gravitationally bound subhalos within a single periodically recentered FOF halo
// (Springel et al. 2001, MNRAS, 328, 726) and packs surviving subgroups contiguously in pbuf.
//
// Algorithm steps:
//   Step 1: Save global FOF pointers, adopt a 1-based view P = pbuf - 1, and allocate subgroup
//           workspaces plus GroupTree (MaxNodes = NumInGroup / 10).
//   Step 2: When NumInGroup >= 2 * DesLinkNgb and > DesDensityNgb, build the neighbor tree,
//           compute SPH densities, and detect saddle-point candidate splits in GroupTree.
//   Step 3: Hierarchically unbind candidates (walk_tree_and_unbind) and count surviving
//           non-background (Head != 1) subgroups.
//   Step 4: Sort surviving subgroups by size, order each subgroup's particles by ascending
//           specific binding energy (order_subgroups_by_potential), record sublen/suboffset
//           (0-based), assign contiguous MinID ranks, and qsort pbuf in place.
//   Step 5: Release temporary subgroup buffers and restore saved global FOF array pointers.
//
// Residency & invariants:
//   Strictly rank-local (no MPI communication; only rank 0 prints subgroup counts). Preserves
//   total particle count grlen in pbuf; discarded/unbound particles follow retained slices.
int do_subfind_in_group(struct particle_data *pbuf, int grlen, int *sublen, int *suboffset) {
  int *Len_bak, *Head_bak, *Tail_bak, *Next_bak;
  struct particle_data *P_bak;
  int i, j, oldhead, gr;
  int saved;
  PINT offset, count, id;

  // Step 1: Back up global FOF pointers, set 1-based P view, and allocate subgroup workspaces.
  Len_bak = Len;
  Head_bak = Head;
  Tail_bak = Len;
  Next_bak = Next;
  P_bak = P;

  P = pbuf - 1;
  NumInGroup = grlen;

  Energy = vector(1, NumInGroup);
  Density = vector(1, NumInGroup);
  Potential = vector(1, NumInGroup);
  Next = ivector(1, NumInGroup);
  Head = ivector(1, NumInGroup);
  NewHead = ivector(1, NumInGroup);
  Tail = ivector(1, NumInGroup);
  Len = ivector(1, NumInGroup);
  Index = ivector(1, NumInGroup);
  Node = ivector(1, NumInGroup);
  SortId = ivector(1, NumInGroup);

  GroupTree = static_cast<struct grouptree_data *>(
      mymalloc((MaxNodes = (NumInGroup / 10)) * sizeof(struct grouptree_data)));

  for (i = 1; i <= NumInGroup; i++) /* initially, there are no subgroups */
  {
    Head[i] = Tail[i] = 0;
    Next[i] = 0;
    Len[i] = 0;
    Node[i] = 0;
  }

  // Step 2: Build neighbor tree, evaluate SPH densities, and populate candidate GroupTree.
  if (NumInGroup >= 2 * DesLinkNgb && NumInGroup > DesDensityNgb) {
    ngb_treeallocate(NumInGroup, 2.0 * NumInGroup + 200);
    ngb_treebuild(NumInGroup);

    density(); /* compute local densities */

    find_subgroups();

    ngb_treefree();
  } else
    AnzNodes = 0;

  // Step 3: Unbind candidate hierarchy and count surviving subgroups (Head != 1).
  walk_tree_and_unbind();

  iindexx(NumInGroup, Head, (unsigned int *)Index);

  for (i = 1, NSubGroups = 0, oldhead = 0; i <= NumInGroup; i++) {
    if (Head[Index[i]] != oldhead) {
      oldhead = Head[Index[i]];
      if (oldhead != 1) /* exclude background group */
        NSubGroups++;
    }
  }

  if (ThisTask == 0)
    enzo::print("---  {} subgroups found. ----\n", NSubGroups);

  // Step 4: Tabulate surviving subgroup slices, sort by size, order by energy, and pack pbuf.
  if (NSubGroups > 0) {
    /* determine sizes and tags of subgroups */

    SubGroupLen = ivector(1, NSubGroups);
    SubGroupTag = ivector(1, NSubGroups);

    for (i = 1, gr = 0, oldhead = 0; i <= NumInGroup; i++) {
      if (Head[Index[i]] != oldhead) {
        oldhead = Head[Index[i]];
        if (oldhead != 1) /* exclude background group */
        {
          gr++;
          SubGroupTag[gr] = i; /* first in that group */
          SubGroupLen[gr] = 0;
        }
      }
      if (oldhead != 1) /* exclude background group */
        SubGroupLen[gr]++;
    }

    sort2_int(NSubGroups, SubGroupLen, SubGroupTag); /* order the subgroups by len */

    for (i = 1; i <= NumInGroup; i++)
      Head[i] = Index[i]; /* index will be needed in order_subgroups_potential */

    order_subgroups_by_potential();

    for (i = NSubGroups, saved = 0, offset = 0, count = 0; i >= 1; i--) {
      for (j = 0; j < SubGroupLen[i]; j++) {
        id = Head[SubGroupTag[i] + j];

        P[id].MinID = count++; /* can be set newly at this point */
      }

      if (SubGroupLen[i] >= DesLinkNgb) {
        sublen[saved] = SubGroupLen[i];
        suboffset[saved] = offset;

        offset += SubGroupLen[i];
        saved++;
      }
    }

    /* sort the particles */

    qsort(P + 1, NumInGroup, sizeof(struct particle_data), comp_func_partminid);

    free_ivector(SubGroupTag, 1, NSubGroups);
    free_ivector(SubGroupLen, 1, NSubGroups);

    NSubGroups = saved;
  }

  // Step 5: Free temporary subgroup workspaces and restore global FOF array pointers.
  free(GroupTree);
  free_ivector(SortId, 1, NumInGroup);
  free_ivector(Node, 1, NumInGroup);
  free_ivector(Index, 1, NumInGroup);
  free_ivector(Len, 1, NumInGroup);
  free_ivector(Tail, 1, NumInGroup);
  free_ivector(NewHead, 1, NumInGroup);
  free_ivector(Head, 1, NumInGroup);
  free_ivector(Next, 1, NumInGroup);
  free_vector(Potential, 1, NumInGroup);
  free_vector(Density, 1, NumInGroup);
  free_vector(Energy, 1, NumInGroup);

  Len = Len_bak;
  Head = Head_bak;
  Tail = Tail_bak;
  Next = Next_bak;
  P = P_bak;

  return NSubGroups;
}
