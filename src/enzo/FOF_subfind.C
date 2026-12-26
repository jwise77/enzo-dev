#ifdef USE_MPI
#include <mpi.h>
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <hdf5.h>
#include "h5utilities.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#include <vector>

#include "FOF_allvars.h"
#include "FOF_proto.h"
#include "mpi/EnzoMpiFOF.h"

/*
 * Top-level MPI-distributed SUBFIND post-processing driver for FOF parent halos.
 *
 * Purpose & pipeline role:
 *   Invoked by `FOF` when `HaloFinderSubfind` is enabled after parent FOF groups
 *   (`D.GroupDatAll`) are compiled. Identifies gravitationally bound subhalos within
 *   each parent FOF group, writes the ASCII subhalo catalogue
 *   `FOF/subgroups_<CycleNumber>.dat` and optional HDF5 particle list
 *   `FOF/subparticles_<CycleNumber>.h5`, and accumulates `D.NSubGroupsAll`.
 *
 * Algorithm & distribution:
 *   Parent FOF groups are processed in descending index order in batches of up to
 *   `NumberOfProcessors` MPI ranks. Each active rank gathers one parent group's
 *   particles via `get_particles`, translates positions into a local periodic frame
 *   centered on `Pbuf[0].Pos` in [-BoxSize/2, BoxSize/2], executes
 *   `do_subfind_in_group`, restores [0, BoxSize) coordinates, and streams subhalo
 *   counts, offsets, and particles to `ROOT_PROCESSOR` via
 *   `gather_subfind_batch_root` for `get_properties` evaluation and disk I/O.
 *
 * Algorithm steps:
 *   Step 1: Open output files and write catalogue/HDF5 headers on `ROOT_PROCESSOR`,
 *           then broadcast `open_ok` to all ranks.
 *   Step 2: Distribute a batch of up to `NumberOfProcessors` parent groups, recenter
 *           periodic coordinates, and run `do_subfind_in_group` per rank.
 *   Step 3: Gather batch results on `ROOT_PROCESSOR`, compute subhalo properties,
 *           and write ASCII rows and optional HDF5 halo/particle datasets.
 *   Step 4: Release per-batch rank buffers, close output files on `ROOT_PROCESSOR`,
 *           and log the total count of non-host subgroups.
 *
 * Residency: Collective MPI routine across `MPI_COMM_WORLD`; disk I/O is confined to
 * `ROOT_PROCESSOR`. Temporary rank-local buffers (`Pbuf`, `sublen`, `suboffset`) are
 * freed at the end of every batch.
 */

void subfind(FOFData &D, int CycleNumber, FLOAT EnzoTime) {
  FILE *fd = NULL;
  hid_t file_id = -1, dset_id, dspace_id, group_id;
  hsize_t hdims[2];

  int i, k, Index, dim, gr, task, head = 0, len = 0, nsubs = 0;
  Real cm[3], cmv[3], AM[3], mtot, mstars, redshift, spin, vrms;
  Real mvir, rvir;
  Real corner[3];
  FOF_particle_data *Pbuf = NULL;
  int *sublen = NULL, *suboffset = NULL;

  const char *FOF_dirname = "FOF";
  char catalogue_fname[200];
  char particle_fname[200];
  char halo_name[200];

  PINT *TempPINT = NULL;
  double *temp = NULL;

  D.NSubGroupsAll = 0;

  enzo::format_to_buf(catalogue_fname, "{}/subgroups_{:05d}.dat", FOF_dirname, CycleNumber);
  enzo::format_to_buf(particle_fname, "{}/subparticles_{:05d}.h5", FOF_dirname, CycleNumber);

  int open_ok = 1;
  // Step 1: Open ASCII catalogue and optional HDF5 particle file on ROOT_PROCESSOR.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (debug)
      enzo::print(stdout, "FOF: Saving subhalo list to {}\n", catalogue_fname);

    if ((fd = fopen(catalogue_fname, "w")) == NULL) {
      open_ok = 0;
    } else {
      redshift = 1.0 / D.Time - 1.0;
      enzo::print(fd, "# Time     = {:f}\n", EnzoTime);
      enzo::print(fd, "# Redshift = {:f}\n", redshift);
      //fprintf(fd, "# Number of subhalos = %" ISYM"\n", AllVars.NgroupsAll);
      enzo::print(fd, "#\n");
      enzo::print(fd, "# Column 1.  Center of mass (x)\n");
      enzo::print(fd, "# Column 2.  Center of mass (y)\n");
      enzo::print(fd, "# Column 3.  Center of mass (z)\n");
      enzo::print(fd, "# Column 4.  Subhalo number\n");
      enzo::print(fd, "# Column 5.  Parent halo number\n");
      enzo::print(fd, "# Column 6.  First particle in halo particle list\n");
      enzo::print(fd, "#            --> All subgroup particles are consecutively listed in\n");
      enzo::print(fd, "#                particle list (if written)\n");
      enzo::print(fd, "# Column 7.  Number of particles\n");
      enzo::print(fd, "# Column 8.  Halo mass [solar masses]\n");
      enzo::print(fd, "# Column 9.  Stellar mass [solar masses]\n");
      enzo::print(fd, "# Column 10. Mean x-velocity [km/s]\n");
      enzo::print(fd, "# Column 11. Mean y-velocity [km/s]\n");
      enzo::print(fd, "# Column 12. Mean z-velocity [km/s]\n");
      enzo::print(fd, "# Column 13. Velocity dispersion [km/s]\n");
      enzo::print(fd, "# Column 14. Mean x-angular momentum [Mpc * km/s]\n");
      enzo::print(fd, "# Column 15. Mean y-angular momentum [Mpc * km/s]\n");
      enzo::print(fd, "# Column 16. Mean z-angular momentum [Mpc * km/s]\n");
      enzo::print(fd, "# Column 17. Spin parameter\n");
      enzo::print(fd, "#\n");
      // Emit partiview datavar metadata headers matching columns 4..17.
      enzo::print(fd, "# datavar lines are for partiview.  Ignore them if you're not partiview.\n");
      enzo::print(fd, "#\n");
      enzo::print(fd, "datavar 1 subhalo_number\n");
      enzo::print(fd, "datavar 2 parent_number\n");
      enzo::print(fd, "datavar 3 particle_offset\n");
      enzo::print(fd, "datavar 4 number_of_particles\n");
      enzo::print(fd, "datavar 5 halo_mass\n");
      enzo::print(fd, "datavar 6 stellar_mass\n");
      enzo::print(fd, "datavar 7 x_velocity\n");
      enzo::print(fd, "datavar 8 y_velocity\n");
      enzo::print(fd, "datavar 9 z_velocity\n");
      enzo::print(fd, "datavar 10 velocity_dispersion\n");
      enzo::print(fd, "datavar 11 x_angular_momentum\n");
      enzo::print(fd, "datavar 12 y_angular_momentum\n");
      enzo::print(fd, "datavar 13 z_angular_momentum\n");
      enzo::print(fd, "datavar 14 spin\n");
      enzo::print(fd, "\n");

      // Create HDF5 particle archive and store global run parameters when enabled.
      if (HaloFinderOutputParticleList) {
        if (debug)
          enzo::print(stdout, "FOF: Saving (sub)halo particle list to {}\n", particle_fname);

        file_id = H5Fcreate(particle_fname, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        if (file_id < 0) {
          open_ok = 0;
          fclose(fd);
          fd = NULL;
        } else {
          group_id = H5Gcreate(file_id, "/Parameters", 0);
          if (group_id < 0) {
            open_ok = 0;
            H5Fclose(file_id);
            file_id = -1;
            fclose(fd);
            fd = NULL;
          } else {
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Real>(), "Redshift", &redshift);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Coord>(), "Time", &EnzoTime);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<int>(), "Number of groups",
                                 &D.NgroupsAll);
            H5Gclose(group_id);
          }
        }
      }  // ENDIF output particle list
    }

  }  // ENDIF ROOT_PROCESSOR

#ifdef USE_MPI
  MPI_Bcast(&open_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif
  if (!open_ok) {
    ENZO_FAIL("Unable to open FOF subfind output file(s).");
  }

  for (gr = D.NgroupsAll - 1; gr >= 0;) {
    // Step 2: Gather a batch of parent FOF groups (one per rank) and run SUBFIND.
    const int batch_tasks = enzo::min(NumberOfProcessors, gr + 1);
    std::vector<int> batch_lens(static_cast<std::size_t>(batch_tasks), 0);
    for (task = 0; task < batch_tasks; task++) {
      batch_lens[static_cast<std::size_t>(task)] = D.GroupDatAll[gr - task].Len;
      if (MyProcessorNumber == task) {
        head = D.GroupDatAll[gr - task].Tag;
        len = D.GroupDatAll[gr - task].Len;
        const int max_subs = enzo::max(1, len / D.DesLinkNgb);
        sublen = new int[max_subs];
        suboffset = new int[max_subs];
        Pbuf = new FOF_particle_data[len];
      }

      get_particles(task, head, len, Pbuf, D);
    }

    nsubs = 0;
    // Step 4: Release rank-local batch buffers and advance to the next group batch.
    if (MyProcessorNumber < batch_tasks) {
      len = D.GroupDatAll[gr - MyProcessorNumber].Len;

      for (k = 0; k < 3; k++)
        corner[k] = Pbuf[0].Pos[k];

      for (i = 0; i < len; i++)
        for (k = 0; k < 3; k++)
          Pbuf[i].Pos[k] = FOF_periodic(Pbuf[i].Pos[k] - corner[k], D.BoxSize);

      nsubs = do_subfind_in_group(D, Pbuf, len, sublen, suboffset);

      for (i = 0; i < len; i++)
        for (k = 0; k < 3; k++)
          Pbuf[i].Pos[k] = FOF_periodic_wrap(Pbuf[i].Pos[k] + corner[k], D.BoxSize);
    }

    // Step 3: Gather batch results on ROOT_PROCESSOR for property calculation and I/O.
    enzo::mpi::fof::gather_subfind_batch_root(
        batch_tasks, MyProcessorNumber, nsubs, sublen, suboffset, Pbuf, batch_lens.data(),
        [&](int task_idx, int grp_nsubs, int *grp_sublen, int *grp_suboffset,
            FOF_particle_data *grp_pbuf, int grp_len) {
          const int parent = D.NgroupsAll - (gr - task_idx) - 1;
          std::vector<Real> grp_msub(static_cast<std::size_t>(enzo::max(0, grp_nsubs)),
                                     static_cast<Real>(0));

          for (i = 0; i < grp_nsubs; i++) {
            get_properties(D, grp_pbuf + grp_suboffset[i], grp_sublen[i], true, cm, cmv, &mtot,
                           &mstars, &mvir, &rvir, AM, &vrms, &spin);
            grp_msub[static_cast<std::size_t>(i)] = mtot;

            enzo::print(fd,
                        "{:12} {:12} {:12} {:12d} {:12d} {:12d} {:12d} {:12} {:12} {:12} {:12} "
                        "{:12} {:12} {:12} {:12} {:12} {:12}\n",
                        enzo::full_prec(cm[0]), enzo::full_prec(cm[1]), enzo::full_prec(cm[2]), i,
                        parent, grp_suboffset[i], grp_sublen[i], enzo::full_prec(mtot),
                        enzo::full_prec(mstars), enzo::full_prec(cmv[0]), enzo::full_prec(cmv[1]),
                        enzo::full_prec(cmv[2]), enzo::full_prec(vrms), enzo::full_prec(AM[0]),
                        enzo::full_prec(AM[1]), enzo::full_prec(AM[2]), enzo::full_prec(spin));
          }

          // Write parent halo attributes, subhalo summary arrays, and particle lists to HDF5.
          if (HaloFinderOutputParticleList) {
            temp = new double[3 * grp_len];
            TempPINT = new PINT[grp_len];
            Index = 0;
            for (dim = 0; dim < 3; dim++)
              for (i = 0; i < grp_len; i++, Index++)
                temp[Index] = grp_pbuf[i].Pos[dim] / D.BoxSize;
            for (i = 0; i < grp_len; i++)
              TempPINT[i] = grp_pbuf[i].PartID;

            get_properties(D, grp_pbuf, grp_len, true, cm, cmv, &mtot, &mstars, &mvir, &rvir, AM,
                           &vrms, &spin);

            enzo::format_to_buf(halo_name, "Halo{:08d}", parent);
            group_id = H5Gcreate(file_id, halo_name, 0);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<int>(), "NumberOfSubhalos",
                                 &grp_nsubs);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Real>(), "Total Mass", &mtot);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Real>(), "Stellar Mass", &mstars);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Real>(), "Spin parameter", &spin);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Real>(), "Velocity dispersion",
                                 &vrms);
            writeArrayAttribute(group_id, enzo::hdf5_mem_type<Real>(), 3, "Center of mass", cm);
            writeArrayAttribute(group_id, enzo::hdf5_mem_type<Real>(), 3, "Mean velocity [km/s]",
                                cmv);
            writeArrayAttribute(group_id, enzo::hdf5_mem_type<Real>(), 3,
                                "Angular momentum [Mpc * km/s]", AM);

            // Write per-subhalo mass, size, and particle-offset arrays when subgroups exist.
            if (grp_nsubs > 0) {
              hdims[0] = static_cast<hsize_t>(grp_nsubs);
              hdims[1] = 1;
              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Mass", enzo::hdf5_mem_type<Real>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       static_cast<void *>(grp_msub.data()));
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Size", enzo::hdf5_mem_type<int>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       static_cast<void *>(grp_sublen));
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Offset", enzo::hdf5_mem_type<int>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       static_cast<void *>(grp_suboffset));
              H5Sclose(dspace_id);
              H5Dclose(dset_id);
            }

            // Store normalized [0, 1) particle positions and 64-bit particle IDs.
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

            delete[] temp;
            delete[] TempPINT;
          }

          D.NSubGroupsAll += grp_nsubs;
        });

    // Step 4: Release rank-local batch buffers and advance to the next group batch.
    if (MyProcessorNumber < batch_tasks) {
      delete[] Pbuf;
      Pbuf = NULL;
      delete[] suboffset;
      suboffset = NULL;
      delete[] sublen;
      sublen = NULL;
    }

    gr -= batch_tasks;
  }  // ENDFOR groups

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    fclose(fd);
    if (HaloFinderOutputParticleList)
      H5Fclose(file_id);

  }  // ENDIF ROOT_PROCESSOR

  if (debug)
    enzo::print(stdout, "FOF: Found {} subgroups.\n", D.NSubGroupsAll - D.NgroupsAll);
}

/*
 * Executes the full SUBFIND subhalo-identification pipeline on a single parent FOF
 * halo stored in `pbuf[0..grlen-1]`.
 *
 * Purpose & algorithm:
 *   Temporarily rebinds `FOFData` work arrays to 1-based Numerical Recipes slices over
 *   `pbuf - 1` (saving and restoring the outer FOF `Len`, `Head`, `Tail`, `Next`, `P`
 *   pointers), builds an SPH neighbor tree when `grlen` exceeds `2 * DesLinkNgb` and
 *   `DesDensityNgb`, computes local densities, detects saddle-separated density peaks
 *   and merger tree nodes (`find_subgroups`), recursively unbinds particles
 *   (`walk_tree_and_unbind`), orders surviving subgroups (`>= DesLinkNgb`) by size and
 *   gravitational potential, reorders `pbuf` contiguously by subgroup membership via
 *   `MinID`, and returns the surviving subgroup count with 0-based `sublen` and
 *   `suboffset` slices.
 *
 * Algorithm steps:
 *   Step 1: Save outer FOF pointers and allocate 1-based SUBFIND work arrays.
 *   Step 2: Build neighbor tree, evaluate local densities, and construct merger tree.
 *   Step 3: Unbind candidate subgroups and count surviving non-background groups.
 *   Step 4: Order surviving subgroups, sort `pbuf` by `MinID`, and restore outer FOF state.
 *
 * Residency: Rank-local CPU routine; `pbuf` coordinates must already be wrapped into
 * the local periodic frame around the group anchor before entry.
 */
int do_subfind_in_group(FOFData &D, FOF_particle_data *pbuf, int grlen, int *sublen,
                        int *suboffset) {
  int *Len_bak, *Head_bak, *Tail_bak, *Next_bak;
  FOF_particle_data *P_bak;
  int i, j, oldhead, gr;
  int saved;
  PINT offset, count, id;

  // Step 1: Save outer FOF linked-list pointers and allocate 1-based SUBFIND arrays.
  Len_bak = D.Len;
  Head_bak = D.Head;
  Tail_bak = D.Tail;
  Next_bak = D.Next;
  P_bak = D.P;

  D.P = pbuf - 1;
  D.NumInGroup = grlen;

  D.Energy = vector(1, D.NumInGroup);
  D.Density = vector(1, D.NumInGroup);
  D.Potential = vector(1, D.NumInGroup);
  D.Next = ivector(1, D.NumInGroup);
  D.Head = ivector(1, D.NumInGroup);
  D.NewHead = ivector(1, D.NumInGroup);
  D.Tail = ivector(1, D.NumInGroup);
  D.Len = ivector(1, D.NumInGroup);
  D.Index = ivector(1, D.NumInGroup);
  D.Node = ivector(1, D.NumInGroup);
  D.SortId = ivector(1, D.NumInGroup);

  D.MaxNodes = D.NumInGroup / 10;
  D.GroupTree = new grouptree_data[D.MaxNodes];

  /* initially, there are no subgroups */

  for (i = 1; i <= D.NumInGroup; i++) {
    D.Head[i] = 0;
    D.Tail[i] = 0;
    D.Next[i] = 0;
    D.Len[i] = 0;
    D.Node[i] = 0;
  }

  // Step 2: Build neighbor tree, compute SPH densities, and build subgroup merger tree.
  if (D.NumInGroup >= 2 * D.DesLinkNgb && D.NumInGroup > D.DesDensityNgb) {
    ngb_treeallocate(D, D.NumInGroup, 2 * D.NumInGroup + 200);
    ngb_treebuild(D, D.NumInGroup);

    density(D); /* compute local densities */

    find_subgroups(D);

    ngb_treefree();
  }  // ENDIF
  else
    D.AnzNodes = 0;

  // Step 3: Unbind merger-tree nodes and count surviving groups (excluding background 1).
  walk_tree_and_unbind(D);

  iindexx(D.NumInGroup, D.Head, D.Index);

  for (i = 1, D.NSubGroups = 0, oldhead = 0; i <= D.NumInGroup; i++) {
    if (D.Head[D.Index[i]] != oldhead) {
      oldhead = D.Head[D.Index[i]];
      if (oldhead != 1) /* exclude background group */
        D.NSubGroups++;
    }  // ENDIF not oldhead
  }  // ENDFOR

  //  if(debug)
  //    printf("---  %" ISYM" subgroups found. ----\n", D.NSubGroups);

  if (D.NSubGroups > 0) {
    // Step 4: Collect subgroup sizes/tags, sort by size and potential, and pack pbuf.
    D.SubGroupLen = ivector(1, D.NSubGroups);
    D.SubGroupTag = ivector(1, D.NSubGroups);

    for (i = 1, gr = 0, oldhead = 0; i <= D.NumInGroup; i++) {
      if (D.Head[D.Index[i]] != oldhead) {
        oldhead = D.Head[D.Index[i]];

        if (oldhead != 1) { /* exclude background group */
          gr++;
          D.SubGroupTag[gr] = i; /* first in that group */
          D.SubGroupLen[gr] = 0;
        }  // ENDIF background group
      }  // ENDIF !oldhead

      if (oldhead != 1) /* exclude background group */
        D.SubGroupLen[gr]++;
    }  // ENDFOR

    /* order the subgroups by len */

    sort2_int(D.NSubGroups, D.SubGroupLen, D.SubGroupTag);

    /* index will be needed in order_subgroups_potential */
    for (i = 1; i <= D.NumInGroup; i++)
      D.Head[i] = D.Index[i];

    order_subgroups_by_potential(D);

    for (i = D.NSubGroups, saved = 0, offset = 0, count = 0; i >= 1; i--) {
      for (j = 0; j < D.SubGroupLen[i]; j++) {
        id = D.Head[D.SubGroupTag[i] + j];

        D.P[id].MinID = count++; /* can be set newly at this point */
      }  // ENDFOR j

      if (D.SubGroupLen[i] >= D.DesLinkNgb) {
        sublen[saved] = D.SubGroupLen[i];
        suboffset[saved] = offset;

        offset += D.SubGroupLen[i];
        saved++;
      }  // ENDIF
    }  // ENDFOR subgroups

    /* sort the particles */

    qsort(D.P + 1, D.NumInGroup, sizeof(FOF_particle_data), comp_func_partminid);

    free_ivector(D.SubGroupTag, 1, D.NSubGroups);
    free_ivector(D.SubGroupLen, 1, D.NSubGroups);

    D.NSubGroups = saved;
  }

  // Free 1-based SUBFIND work arrays and restore outer FOF linked-list pointers.
  delete[] D.GroupTree;
  free_ivector(D.SortId, 1, D.NumInGroup);
  free_ivector(D.Node, 1, D.NumInGroup);
  free_ivector(D.Index, 1, D.NumInGroup);
  free_ivector(D.Len, 1, D.NumInGroup);
  free_ivector(D.Tail, 1, D.NumInGroup);
  free_ivector(D.NewHead, 1, D.NumInGroup);
  free_ivector(D.Head, 1, D.NumInGroup);
  free_ivector(D.Next, 1, D.NumInGroup);
  free_vector(D.Potential, 1, D.NumInGroup);
  free_vector(D.Density, 1, D.NumInGroup);
  free_vector(D.Energy, 1, D.NumInGroup);

  D.Len = Len_bak;
  D.Head = Head_bak;
  D.Tail = Tail_bak;
  D.Next = Next_bak;
  D.P = P_bak;

  return D.NSubGroups;
}
