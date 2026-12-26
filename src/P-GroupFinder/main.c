#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <mpi.h>
#include <hdf5.h>

#include <sys/stat.h>
#include <sys/types.h>
#include <fcntl.h>
#include <unistd.h>

#include "mpi/EnzoMpiFOF.h"
#include "allvars.h"
#include "nrsrc/nrutil.h"
#include "proto.h"
#include "h5utilities.h"

double LinkLength = 0.2; /* in terms of mean interparticle seperation */
int GroupMinLen = 50;    /*  store only groups in the catalogue 
                               with at least this number of particles */

int MaxPlacements = 4;
int Grid = 256; /* dimension of coarse grid. Note: the actual
                         size of a mesh cell will usually be set to
                         its optimal size, i.e. equal to the linking
                         distance. The coarse grid will then be
                         shifted around to cover the full volume */

void set_units(void) {
  UnitLength_in_cm = enzo::phys::kpc_cm;
  UnitMass_in_g = 1.0e10 * enzo::phys::SolarMass;
  UnitVelocity_in_cm_per_s = enzo::phys::km_cm;

  Theta = 0.8; /* opening angle for potential computation */

  DesDensityNgb = 32;
  DesLinkNgb = DesDensityNgb; /* DesLinkNgb is also the minimum
				       size of a subgroup */

  if (DesDensityNgb > GroupMinLen) {
    if (ThisTask == 0)
      enzo::print("One must have DesDensityNgb<=GroupMinLen\n");
    MPI_Finalize();
    exit(1);
  }

  UnitTime_in_s = UnitLength_in_cm / UnitVelocity_in_cm_per_s;
  UnitTime_in_Megayears = UnitTime_in_s / SEC_PER_MEGAYEAR;
  G = GRAVITY / pow(UnitLength_in_cm, 3) * UnitMass_in_g * pow(UnitTime_in_s, 2);
  UnitDensity_in_cgs = UnitMass_in_g / pow(UnitLength_in_cm, 3);
  UnitPressure_in_cgs = UnitMass_in_g / UnitLength_in_cm / pow(UnitTime_in_s, 2);
  UnitCoolingRate_in_cgs = UnitPressure_in_cgs / UnitTime_in_s;
  UnitEnergy_in_cgs = UnitMass_in_g * pow(UnitLength_in_cm, 2) / pow(UnitTime_in_s, 2);
  H0 = HUBBLE * UnitTime_in_s;
}

// Entry point for parallel FOF halo finding (and optional Subfind substructure analysis).
//
// Pipeline role:
//   Decomposes simulation particles into NTask periodic 1D x-slabs (requiring an even rank
//   count when NTask > 1), links local and cross-slab Friends-of-Friends (FOF) groups with
//   linking length SearchRadius = LinkLength * BoxSize / NumPart^(1/3), writes FOF binary,
//   ASCII, and HDF5 catalogues, and runs Subfind unless compiled with FOF_ONLY.
//
// Governing algorithm & steps:
//   Step 1: Initialize MPI, validate rank count and CLI arguments (GADGET or Enzo/HDF).
//   Step 2: Configure input/output paths and create the output directory.
//   Step 3: Set physical code units (kpc, 1e10 Msun, km/s) and discover snapshot files.
//   Step 4: Compute comoving SearchRadius and softening Epsilon; count and load slab data.
//   Step 5: Perturb coincident particles, exchange periodic x-slab shadows, link local
//           slabs, iterate find_minids/link_accross until converged, and stitch MinID/GrLen.
//   Step 6: Compile and broadcast GroupDatAll, write FOF outputs, run subfind, finalize MPI.
//
// MPI invariants:
//   All ranks execute collective slab I/O, shadow exchanges, and group gathers; rank 0 owns
//   all catalogue file creation and console diagnostics.
int main(int argc, char **argv) {
  char input_fname[1024];
  char cataloguetxt[1024];
  char scataloguetxt[1024];
  char catalogue_fname[1024];
  char subhalos_fname[1024];
  char particles_fname[1024];
  char particles_fname5[1024];
  char sparticles_fname5[1024];
  char parttypes_fname[1024];
  char partids_fname[1024];
  char subprop_fname[1024];
  char fofprop_fname[1024];
  char basename[200];
  char buf[1024];
  int Snapshot;
  int Files;
  int formatType;
  char path[500];

  // Step 1: Initialize MPI and enforce an even rank count for periodic slab pairing.
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &ThisTask);
  MPI_Comm_size(MPI_COMM_WORLD, &NTask);

  //  if(NTask<=1)
  //    {
  //      if(ThisTask==0)
  //	fprintf(stdout, "Number of processors MUST be a larger than 1.\n");
  //      MPI_Finalize();
  //      exit(1);
  //    }

  if (NTask & 1 && NTask > 1) {
    if (ThisTask == 0)
      enzo::print(stdout, "Number of processors MUST be a multiple of 2.\n");
    MPI_Finalize();
    exit(1);
  }

  if (argc != 5) {
    if (ThisTask == 0) {
      enzo::print(stderr, "\n\nwrong argument(s).  Specify:\n\n");
      enzo::print(stderr, "<path>      (path)\n");
      enzo::print(stderr, "<basename>  (basename of snapshot files)\n");
      enzo::print(stderr, "<num>       (number of snapshot)\n");
      enzo::print(stderr, "<format>    (0 = GADGET, 1 = Enzo/HDF)\n");
      enzo::print(stderr, "\n\n");
    }
    MPI_Finalize();
    exit(1);
  }

  enzo::copy_str(path, argv[1]);
  enzo::copy_str(basename, argv[2]);
  Snapshot = atoi(argv[3]);
  formatType = atoi(argv[4]);

  if (formatType != GADGET && formatType != ENZO) {
    enzo::print(stderr, "error: please specify a correct format\n0 = GADGET, 1 = Enzo/HDF\n");
    MPI_Finalize();
    exit(1);
  }

  // Step 2: Parse CLI parameters and construct snapshot input and catalogue output paths.
  if (formatType == GADGET) {
    enzo::format_to_buf(input_fname, "{}/{}_{:03d}", path, basename, Snapshot);
    enzo::format_to_buf(particles_fname, "{}/groups/groups_{:03d}.pos", path, Snapshot);
    enzo::format_to_buf(parttypes_fname, "{}/groups/groups_{:03d}.types", path, Snapshot);
    enzo::format_to_buf(partids_fname, "{}/groups/groups_{:03d}.ids", path, Snapshot);
    enzo::format_to_buf(catalogue_fname, "{}/groups/groups_{:03d}.fofcat", path, Snapshot);
    enzo::format_to_buf(cataloguetxt, "{}/groups/groups_{:03d}.dat", path, Snapshot);
    enzo::format_to_buf(subhalos_fname, "{}/groups/groups_{:03d}.subcat", path, Snapshot);
    enzo::format_to_buf(subprop_fname, "{}/groups/groups_{:03d}.subprop", path, Snapshot);
    enzo::format_to_buf(fofprop_fname, "{}/groups/groups_{:03d}.fofprop", path, Snapshot);
    enzo::format_to_buf(buf, "{}/groups", path);
    mkdir(buf, 0xffff);
  } else if (formatType == ENZO) {
    enzo::format_to_buf(input_fname, "{}/{}{:04d}", path, basename, Snapshot);
    mkdir("FOF", 0xffff);
  }

  // Step 3: Initialize internal units (kpc, 1e10 Msun, km/s) and locate snapshot files.
  set_units();

  if (formatType == GADGET)
    Files = find_files(input_fname);
  else if (formatType == ENZO) {
    Files = enzoFindFiles(input_fname);
  }

  if (formatType == ENZO) {
    enzo::format_to_buf(particles_fname, "FOF/groups_{:05d}.pos", CycleNumber);
    enzo::format_to_buf(parttypes_fname, "FOF/groups_{:05d}.types", CycleNumber);
    enzo::format_to_buf(partids_fname, "FOF/groups_{:05d}.ids", CycleNumber);
    enzo::format_to_buf(catalogue_fname, "FOF/groups_{:05d}.fofcat", CycleNumber);
    enzo::format_to_buf(cataloguetxt, "FOF/groups_{:05d}.dat", CycleNumber);
    enzo::format_to_buf(scataloguetxt, "FOF/subgroups_{:05d}.dat", CycleNumber);
    enzo::format_to_buf(particles_fname5, "FOF/particles_{:05d}.h5", CycleNumber);
    enzo::format_to_buf(sparticles_fname5, "FOF/subparticles_{:05d}.h5", CycleNumber);
    enzo::format_to_buf(subhalos_fname, "FOF/groups_{:05d}.subcat", CycleNumber);
    enzo::format_to_buf(subprop_fname, "FOF/groups_{:05d}.subprop", CycleNumber);
    enzo::format_to_buf(fofprop_fname, "FOF/groups_{:05d}.fofprop", CycleNumber);
  }

  // Step 4: Set comoving linking length and softening, then count and load slab particles.
  SearchRadius = LinkLength * BoxSize / pow(NumPart, 1.0 / 3);
  Epsilon = 0.05 * BoxSize / pow(NumPart, 1.0 / 3); /* softening length
						     for potential
						     computation */

  if (ThisTask == 0)
    enzo::print("\nComoving linking length: {:g} kpc/h \n\n", SearchRadius);

  if (formatType == GADGET)
    count_local_particles(input_fname, Files);
  else if (formatType == ENZO)
    enzoCountLocalParticles(input_fname, Files);

  if (formatType == GADGET)
    loadpositions(input_fname, Files);
  else if (formatType == ENZO)
    enzoLoadPositions(input_fname, Files);

  /*  adjust_sfr();*/

  marking();

  // Step 5: Exchange periodic x-slab shadow particles, link within slabs, iterate cross-slab
  // merges until global convergence, and stitch final MinID/GrLen values.
  if (NTask > 1)
    exchange_shadow();

  init_coarse_grid();

  link_local_slab();

  if (NTask > 1)
    do {
      find_minids();
    } while (link_accross() > 0);

  find_minids();

  if (NTask > 1)
    stitch_together();

  // Step 6: Build global group catalogue, write FOF outputs, and optionally run Subfind.
  compile_group_catalogue();

  save_groups(particles_fname, particles_fname5, catalogue_fname, parttypes_fname, partids_fname,
              cataloguetxt);
#ifndef FOF_ONLY
  subfind(particles_fname, catalogue_fname, subhalos_fname, parttypes_fname, partids_fname,
          subprop_fname, fofprop_fname, sparticles_fname5, scataloguetxt);
  //write_ascii_catalog(catalogue_fname, fofprop_fname, cataloguetxt);
#endif

  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize(); /* clean up & finalize MPI */
  exit(0);
}

// Writes the global FOF group catalogue, particle lists, ASCII summary, and HDF5 archive.
//
// Pipeline role:
//   Serializes GroupDatAll in descending particle-count order (index Gr = NgroupsAll - 1 down
//   to 0) into binary .fofcat/.pos/.types/.ids files, an ASCII halo table with Partiview
//   datavar headers, and an HDF5 file storing normalized positions (Pos / BoxSize) and PartIDs.
//
// Algorithm steps:
//   Step 1: On rank 0, write group counts, lengths, and cumulative offsets to catalogue_fname.
//   Step 2: On rank 0, open binary particle files and write the total grouped particle count.
//   Step 3: On rank 0, write ASCII catalog metadata headers and HDF5 /Parameters attributes.
//   Step 4: Gather each halo onto rank 0 via get_particles, compute properties, and write all
//           binary, ASCII, and HDF5 records (normalizing positions to [0, 1]).
//   Step 5: On rank 0, close all output file handles.
//
// MPI invariants:
//   Every rank enters get_particles for every group; all disk I/O and Pbuf allocations occur
//   exclusively on rank 0. Halo positions/masses follow internal code units except HDF5
//   positions (dimensionless box units) and ASCII header columns (Msun, kpc, km/s).
void save_groups(char *particles_fname, char *particles_fname5, char *catalogue_fname,
                 char *parttypes_fname, char *partids_fname, char *cataloguetxt) {
  FILE *fd = NULL, *fdtypes = NULL, *fdids = NULL, *fdtxt = NULL;
  int i, gr, offset, index, dim;
  int ntot;
  int head = 0, len = 0;
  char ctype;
  char halo_name[200];
  double *temp;
  PINT *TempPINT;
  float cm[3], cmv[3], AM[3], vrms, spin, mtot, mgas, mstars, sfr, mcloud, mvir, rvir;
  struct particle_data *Pbuf = NULL;

  hid_t file_id = -1, dset_id, dspace_id, group_id;
  hsize_t hdims[2];

  // Step 1: Write group count, lengths, and cumulative particle offsets (largest first).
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
    fclose(fd);
  }

  // Step 2: Open binary particle files and emit total particle count across all groups.
  if (ThisTask == 0) {
    enzo::print("writing group particles...\n");

    if (!(fd = fopen(particles_fname, "w"))) {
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

    fwrite(&ntot, sizeof(int), 1, fd);
    fwrite(&ntot, sizeof(int), 1, fdtypes);
    fwrite(&ntot, sizeof(int), 1, fdids);
  }

  // Step 3: Open ASCII halo catalog and HDF5 archive and emit metadata headers.
  if (ThisTask == 0) {
    enzo::print(stdout, "Saving halo ASCII list to {}\n", cataloguetxt);
    enzo::print(stdout, "Saving halo HDF5 particle list to {}\n", particles_fname5);
    if ((fdtxt = fopen(cataloguetxt, "w")) == NULL) {
      enzo::print("can't open file `{}`\n", cataloguetxt);
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    // Write halo catalog column descriptions and redshift metadata (Time is scale factor).

    float redshift = 1.0 / Time - 1.0;
    enzo::print(fdtxt, "# Scale Factor = {:f}\n", Time);
    enzo::print(fdtxt, "# Redshift = {:f}\n", redshift);
    enzo::print(fdtxt, "# Number of halos = {}\n", NgroupsAll);
    enzo::print(fdtxt, "#\n");
    enzo::print(fdtxt, "# Column 1.  Center of mass (x)\n");
    enzo::print(fdtxt, "# Column 2.  Center of mass (y)\n");
    enzo::print(fdtxt, "# Column 3.  Center of mass (z)\n");
    enzo::print(fdtxt, "# Column 4.  Halo number\n");
    enzo::print(fdtxt, "# Column 5.  Number of particles\n");
    enzo::print(fdtxt, "# Column 6.  Halo mass [solar masses]\n");
    enzo::print(fdtxt, "# Column 7.  Virial mass [solar masses]\n");
    enzo::print(fdtxt, "# Column 8.  Stellar mass [solar masses]\n");
    enzo::print(fdtxt, "# Column 9.  Virial radius (r200) [kpc]\n");
    enzo::print(fdtxt, "# Column 10. Mean x-velocity [km/s]\n");
    enzo::print(fdtxt, "# Column 11. Mean y-velocity [km/s]\n");
    enzo::print(fdtxt, "# Column 12. Mean z-velocity [km/s]\n");
    enzo::print(fdtxt, "# Column 13. Velocity dispersion [km/s]\n");
    enzo::print(fdtxt, "# Column 14. Mean x-angular momentum [Mpc * km/s]\n");
    enzo::print(fdtxt, "# Column 15. Mean y-angular momentum [Mpc * km/s]\n");
    enzo::print(fdtxt, "# Column 16. Mean z-angular momentum [Mpc * km/s]\n");
    enzo::print(fdtxt, "# Column 17. Spin parameter\n");
    enzo::print(fdtxt, "#\n");
    // Emit Partiview datavar metadata mapping ASCII columns to field names.
    enzo::print(fdtxt,
                "# datavar lines are for partiview.  Ignore them if you're not partiview.\n");
    enzo::print(fdtxt, "#\n");
    enzo::print(fdtxt, "datavar 0 halo_number\n");
    enzo::print(fdtxt, "datavar 1 number_of_particles\n");
    enzo::print(fdtxt, "datavar 2 halo_mass\n");
    enzo::print(fdtxt, "datavar 3 virial_mass\n");
    enzo::print(fdtxt, "datavar 4 stellar_mass\n");
    enzo::print(fdtxt, "datavar 5 virial_radius\n");
    enzo::print(fdtxt, "datavar 6 x_velocity\n");
    enzo::print(fdtxt, "datavar 7 y_velocity\n");
    enzo::print(fdtxt, "datavar 8 z_velocity\n");
    enzo::print(fdtxt, "datavar 9 velocity_dispersion\n");
    enzo::print(fdtxt, "datavar 10 x_angular_momentum\n");
    enzo::print(fdtxt, "datavar 11 y_angular_momentum\n");
    enzo::print(fdtxt, "datavar 12 z_angular_momentum\n");
    enzo::print(fdtxt, "datavar 13 spin\n");
    enzo::print(fdtxt, "\n");

    // Create HDF5 particle archive with snapshot cosmology attributes under /Parameters.
    file_id = H5Fcreate(particles_fname5, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    group_id = H5Gcreate(file_id, "/Parameters", 0);
    writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Redshift", &redshift);
    writeScalarAttribute(group_id, H5T_NATIVE_DOUBLE, "Scale Factor", &Time);
    writeScalarAttribute(group_id, H5T_NATIVE_INT, "Number of groups", &NgroupsAll);
    H5Gclose(group_id);

  }  // ENDIF Task 0

  // Step 4: Gather each group onto rank 0 (largest first) and write binary/ASCII/HDF5 data.
  for (gr = NgroupsAll - 1; gr >= 0; gr--) {
    if (ThisTask == 0) {
      head = GroupDatAll[gr].Tag;
      len = GroupDatAll[gr].Len;
      Pbuf = static_cast<struct particle_data *>(mymalloc(sizeof(struct particle_data) * len));
    }

    get_particles(0, head, len, Pbuf);

    if (ThisTask == 0) {
      /* sort the particles 
	     qsort(Pbuf, len, sizeof(struct particle_data), comp_func_partcoord);
	  */

      for (i = 0; i < len; i++)
        fwrite(&Pbuf[i].Pos[0], sizeof(double), 3, fd);

      for (i = 0; i < len; i++)
        fwrite(&Pbuf[i].PartID, sizeof(PINT), 1, fdids);

      for (i = 0; i < len; i++) {
        ctype = Pbuf[i].Type;
        fwrite(&ctype, sizeof(char), 1, fdtypes);
      }

      get_properties(Pbuf, len, &cm[0], &mtot, &mgas, &mstars, &sfr, &mcloud, 0, &cmv[0], &mvir,
                     &rvir, AM, &vrms, &spin);

      /* Write to ASCII catalog */

      enzo::print(fdtxt,
                  "{:12.6f} {:12.6f} {:12.6f} {:12d} {:12d} {:12.6g} {:12.6g} {:12.6g} {:12.6g} "
                  "{:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g} {:12.6g}\n",
                  cm[0], cm[1], cm[2], NgroupsAll - 1 - gr, len, mtot, mvir, mstars, rvir, cmv[0],
                  cmv[1], cmv[2], vrms, AM[0], AM[1], AM[2], spin);

      /* Write to HDF5 particle list */

      temp = (double *)malloc(3 * len * sizeof(double));
      TempPINT = (PINT *)malloc(len * sizeof(PINT));

      index = 0;
      for (dim = 0; dim < 3; dim++)
        for (i = 0; i < len; i++, index++)
          temp[index] = Pbuf[i].Pos[dim] / BoxSize;
      for (i = 0; i < len; i++)
        TempPINT[i] = Pbuf[i].PartID;

      enzo::format_to_buf(halo_name, "Halo{:08d}", NgroupsAll - 1 - gr);
      group_id = H5Gcreate(file_id, halo_name, 0);
      writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Total Mass", &mtot);
      writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Stellar Mass", &mstars);
      writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Spin parameter", &spin);
      writeScalarAttribute(group_id, H5T_NATIVE_FLOAT, "Velocity dispersion", &vrms);
      writeArrayAttribute(group_id, H5T_NATIVE_FLOAT, 3, "Center of mass", cm);
      writeArrayAttribute(group_id, H5T_NATIVE_FLOAT, 3, "Mean velocity [km/s]", cmv);
      writeArrayAttribute(group_id, H5T_NATIVE_FLOAT, 3, "Angular momentum [Mpc * km/s]", AM);

      // Write 2D (3 x len) normalized positions and 1D (len) IDs into the halo group.
      hdims[0] = 3;
      hdims[1] = (hsize_t)len;
      dspace_id = H5Screate_simple(2, hdims, NULL);
      dset_id = H5Dcreate(group_id, "Particle Position", H5T_NATIVE_DOUBLE, dspace_id, H5P_DEFAULT);
      H5Dwrite(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
      H5Sclose(dspace_id);
      H5Dclose(dset_id);

      hdims[0] = (hsize_t)len;
      hdims[1] = 1;
      dspace_id = H5Screate_simple(1, hdims, NULL);
      dset_id =
          H5Dcreate(group_id, "Particle ID", enzo::hdf5_mem_type<PINT>(), dspace_id, H5P_DEFAULT);
      H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
               (void *)TempPINT);
      H5Sclose(dspace_id);
      H5Dclose(dset_id);

      H5Gclose(group_id);

      free(temp);
      free(TempPINT);

      free(Pbuf);
    }
  }

  // Step 5: Close all binary, ASCII, and HDF5 output handles on rank 0.
  if (ThisTask == 0) {
    fclose(fdtxt);
    fclose(fd);
    fclose(fdids);
    fclose(fdtypes);
    H5Fclose(file_id);
    enzo::print("done.\n");
  }
}

// Gathers all len particles belonging to the FOF group identified by minid onto rank dest.
// On NTask == 1 copies directly from the local Head/Next list; under MPI broadcasts minid
// and len, locates local slab-owned members (via Head[] or bisection on sorted ContribID[]),
// and collects them via gather_group_particles_nbx (dest first, then ascending source rank).
// Aborts all ranks if the gathered count on dest does not equal len; buf is written on dest.
int get_particles(int dest, int minid, int len, struct particle_data *buf) {
  int i, imin, imax, pp, nlocal;
  struct particle_data *localbuf;

  if (NTask == 1) {
    // No communication required.  Just created an array of particles
    // from the linked list.

    i = 0;
    pp = Head[minid - Noffset[ThisTask]];
    do {
      buf[i++] = P[pp];
    } while ((pp = Next[pp]));

    return len;
  }  // ENDIF

  MPI_Bcast(&minid, 1, MPI_INT, dest, MPI_COMM_WORLD);
  MPI_Bcast(&len, 1, MPI_INT, dest, MPI_COMM_WORLD);

  localbuf = static_cast<struct particle_data *>(mymalloc(sizeof(struct particle_data) * len));

  nlocal = 0;

  if (minid >= (1 + Noffset[ThisTask]) && minid < (1 + Noffset[ThisTask] + Nslab[ThisTask])) {
    pp = Head[minid - Noffset[ThisTask]];
    do {
      if (pp <= Nslab[ThisTask])
        localbuf[nlocal++] = P[pp];
    } while ((pp = Next[pp]));
  } else {
    if (Ncontrib) {
      imin = 0;
      imax = Ncontrib - 1; /* do a bisection to speed things up */

      if (ContribID[imin] <= minid && minid <= ContribID[imax]) {
        i = (imin + imax) / 2;

        while (ContribID[i] != minid) {
          i = (imin + imax) / 2;

          if (ContribID[i] < minid)
            imin = i;

          if (minid < ContribID[i])
            imax = i;

          if ((imax - imin) <= 1) {
            if (ContribID[imax] == minid)
              i = imax;
            if (ContribID[imin] == minid)
              i = imin;
            break;
          }
        }

        if (ContribID[i] == minid) {
          pp = ContribHead[i];
          do {
            if (pp <= Nslab[ThisTask])
              localbuf[nlocal++] = P[pp];
          } while ((pp = Next[pp]));
        }
      }
    }
  }

  nlocal = enzo::mpi::fof::gather_group_particles_nbx(dest, localbuf, nlocal, buf, ThisTask, NTask);

  free(localbuf);

  if (ThisTask == dest && nlocal != len) {
    enzo::print("local= {}  len={}\n", nlocal, len);
    fflush(stdout);
    MPI_Abort(MPI_COMM_WORLD, 7777);
  }

  return len;
}

// Performs one iteration of cross-slab FOF linking across periodic 1D x-slab boundaries.
// Exchanges slab-edge particles within SearchRadius via exchange_slab_halos, sorts received
// shadows by MinID, and merges equal-MinID neighbors with linkit. Returns the MPI_Allreduce
// sum of newly linked pairs across all ranks (0 indicates global convergence).
int link_accross(void) {
  struct particle_data *buftoleft, *buftoright, *buffer;
  int i, j, slab, nl, nr, nbuf;
  int leftTask, rightTask;
  int nlinktot;
  struct id_data *iddat;

  buftoleft = static_cast<struct particle_data *>(
      mymalloc(NtoLeft[ThisTask] * sizeof(struct particle_data)));
  buftoright = static_cast<struct particle_data *>(
      mymalloc(NtoRight[ThisTask] * sizeof(struct particle_data)));
  buffer = static_cast<struct particle_data *>(
      mymalloc(Nshadow[ThisTask] * sizeof(struct particle_data)));

  nl = nr = nbuf = 0;

  for (i = 1; i <= Nslab[ThisTask]; i++) {
    //slab= (P[i].Pos[0]/BoxSize)*NTask;
    slab = P[i].slab;

    if (P[i].Pos[0] < slab * (BoxSize / NTask) + SearchRadius)
      buftoleft[nl++] = P[i];

    if (P[i].Pos[0] > (slab + 1) * (BoxSize / NTask) - SearchRadius)
      buftoright[nr++] = P[i];
  }

  rightTask = ThisTask + 1;
  if (rightTask == NTask)
    rightTask = 0;

  leftTask = ThisTask - 1;
  if (leftTask < 0)
    leftTask = NTask - 1;

  // Exchange periodic boundary halos using dual tags (collision-free at NTask == 2).
  nbuf = static_cast<int>(enzo::mpi::fof::exchange_slab_halos(
      buftoleft, static_cast<std::size_t>(NtoLeft[ThisTask]), buftoright,
      static_cast<std::size_t>(NtoRight[ThisTask]), buffer,
      static_cast<std::size_t>(NtoLeft[rightTask]), static_cast<std::size_t>(NtoRight[leftTask]),
      leftTask, rightTask, NTask));

  // Sort received shadow particles by MinID and link contiguous matching runs.
  iddat = static_cast<struct id_data *>(mymalloc(nbuf * sizeof(struct id_data)));

  for (i = 0; i < nbuf; i++) {
    iddat[i].ID = buffer[i].MinID;
    iddat[i].index = 1 + Nslab[ThisTask] + i;
  }

  qsort(iddat, nbuf, sizeof(struct id_data), comp_func);

  NLinkAccross = 0;

  for (i = 0; i < (nbuf - 1);) {
    j = i + 1;
    while (iddat[i].ID == iddat[j].ID) {
      linkit(iddat[i].index, iddat[j].index);
      j++;
      if (j >= nbuf)
        break;
    }
    i = j;
  }
  free(iddat);
  free(buffer);
  free(buftoright);
  free(buftoleft);

  MPI_Allreduce(&NLinkAccross, &nlinktot, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  if (ThisTask == 0)
    enzo::print("nlinktot= {}\n", nlinktot);

  return nlinktot;
}

// Builds and broadcasts the global catalogue of FOF groups with length >= GroupMinLen.
// Partitions local component heads into owned groups (MinID in this rank's slab range, stored
// in GroupDat) and remote-group contributions (ContribID/ContribHead, sorted for bisection in
// get_particles). Gathers GroupDat onto rank 0, sorts by (Len, MinID) ascending so reverse
// loops visit largest halos first, prints the top 10, and broadcasts GroupDatAll to all ranks.
void compile_group_catalogue(void) {
  int i, n;
  int nbound, Nbound;

  for (n = 1, Ngroups = Ncontrib = nbound = 0; n <= Nlocal; n++) {
    if (Head[n] == n)
      if (P[n].GrLen >= GroupMinLen) {
        if (P[n].MinID >= (1 + Noffset[ThisTask]) &&
            P[n].MinID < (1 + Noffset[ThisTask] + Nslab[ThisTask])) {
          Ngroups++; /* task hosts the global head of the group */
          nbound += P[n].GrLen;
        } else {
          Ncontrib++; /* task hosts a contribution to a group */
        }
      }
  }

  if (NTask == 1) {
    NgroupsAll = Ngroups;
    Nbound = nbound;
  } else {
    MPI_Allreduce(&Ngroups, &NgroupsAll, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&nbound, &Nbound, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }

  if (ThisTask == 0) {
    enzo::print("Number of groups: {}  bound: {}\n", NgroupsAll, Nbound);
  }

  // Populate local owned-group table and remote-contribution lookup arrays sorted by MinID.
  GroupDat = static_cast<struct gr_data *>(mymalloc(Ngroups * sizeof(struct gr_data)));

  ContribID = ivector(0, Ncontrib - 1);
  ContribHead = ivector(0, Ncontrib - 1);

  for (n = 1, Ngroups = Ncontrib = 0; n <= Nlocal; n++) {
    if (Head[n] == n)
      if (P[n].GrLen >= GroupMinLen) {
        if (P[n].MinID >= (1 + Noffset[ThisTask]) &&
            P[n].MinID < (1 + Noffset[ThisTask] + Nslab[ThisTask])) {
          GroupDat[Ngroups].Len = P[n].GrLen;
          GroupDat[Ngroups].Tag = P[n].MinID;
          Ngroups++;
        } else {
          ContribID[Ncontrib] = P[n].MinID;
          ContribHead[Ncontrib] = Head[n];
          Ncontrib++;
        }
      }
  }

  if (Ncontrib > 0)
    sort2_int(Ncontrib, ContribID - 1, ContribHead - 1);

  // Gather per-rank group tables to rank 0, sort ascending by (Len, MinID), and broadcast.
  NgroupsList = static_cast<int *>(mymalloc(sizeof(int) * NTask));

  if (NTask == 1)
    NgroupsList[0] = Ngroups;
  else
    MPI_Allgather(&Ngroups, 1, MPI_INT, NgroupsList, 1, MPI_INT, MPI_COMM_WORLD);

  GroupDatAll = static_cast<struct gr_data *>(mymalloc(NgroupsAll * sizeof(struct gr_data)));
  enzo::mpi::fof::gather_catalogue_root(GroupDat, Ngroups, NgroupsList, GroupDatAll, ThisTask,
                                        NTask);

  if (ThisTask == 0) {
    qsort(GroupDatAll, NgroupsAll, sizeof(struct gr_data), comp_func_gr);
    /* ok sorted by size, with secondary criterion minid */

    enzo::print("\n10 largest groups:\n");
    enzo::print("--------------------------\n");
    for (i = NgroupsAll - 1; i >= 0; i--) {
      enzo::print("GroupNr= {:2d}   Size= {}\n", NgroupsAll - i, GroupDatAll[i].Len);
      if (i <= NgroupsAll - 10)
        break;
    }
    enzo::print("--------------------------\n");
  }

  enzo::mpi::fof::bcast_elems(GroupDatAll, static_cast<std::size_t>(NgroupsAll), 0, MPI_COMM_WORLD);
}

// Computes each local FOF component's slab-owned particle count (GrLen) and minimum global
// particle ID (MinID), then propagates both values to every particle in the linked list.
// Restricting GrLen counts to IDs in [1 + Noffset[ThisTask], 1 + Noffset + Nslab) ensures
// shadow particles are never double-counted when stitch_together sums across slabs.
void find_minids(void) {
  int n, pp, len;

  for (n = 1; n <= Nlocal; n++) {
    if (Head[n] == n) {
      pp = n;
      len = 0;
      do {
        if (P[pp].ID >= (1 + Noffset[ThisTask]) &&
            P[pp].ID < (1 + Noffset[ThisTask] + Nslab[ThisTask]))
          len++;
      } while ((pp = Next[pp]));

      P[n].MinID = P[n].ID;
      P[n].GrLen = len; /* Len[n]; */

      pp = n;
      while ((pp = Next[pp])) {
        if (P[n].MinID > P[pp].ID)
          P[n].MinID = P[pp].ID;
      }

      pp = n;
      while ((pp = Next[pp])) {
        P[pp].MinID = P[n].MinID;
        P[pp].GrLen = P[n].GrLen;
      }
    }
  }
}

// Propagates converged minimum MinID and total GrLen across adjacent slab boundaries once
// link_accross terminates. Exchanges boundary particles, sorts received shadows by minID, and
// for each distinct remote minID merges its slab-local GrLen and lower minID into the local
// component linked list (skipping duplicate shadow entries carrying the same minID).
void stitch_together(void) {
  struct particle_data *buftoleft, *buftoright, *buffer;
  int i, slab, nl, nr, nbuf, len;
  int leftTask, rightTask;
  int pp;
  PINT newid;
  struct idmin_data *iddat;

  buftoleft = static_cast<struct particle_data *>(
      mymalloc(NtoLeft[ThisTask] * sizeof(struct particle_data)));
  buftoright = static_cast<struct particle_data *>(
      mymalloc(NtoRight[ThisTask] * sizeof(struct particle_data)));
  buffer = static_cast<struct particle_data *>(
      mymalloc(Nshadow[ThisTask] * sizeof(struct particle_data)));

  nl = nr = nbuf = 0;

  for (i = 1; i <= Nslab[ThisTask]; i++) {
    //slab= (P[i].Pos[0]/BoxSize)*NTask;
    slab = P[i].slab;

    if (P[i].Pos[0] < slab * (BoxSize / NTask) + SearchRadius)
      buftoleft[nl++] = P[i];

    if (P[i].Pos[0] > (slab + 1) * (BoxSize / NTask) - SearchRadius)
      buftoright[nr++] = P[i];
  }

  rightTask = ThisTask + 1;
  if (rightTask == NTask)
    rightTask = 0;

  leftTask = ThisTask - 1;
  if (leftTask < 0)
    leftTask = NTask - 1;

  // Exchange updated MinID and slab-local GrLen values across left/right slab faces.
  nbuf = static_cast<int>(enzo::mpi::fof::exchange_slab_halos(
      buftoleft, static_cast<std::size_t>(NtoLeft[ThisTask]), buftoright,
      static_cast<std::size_t>(NtoRight[ThisTask]), buffer,
      static_cast<std::size_t>(NtoLeft[rightTask]), static_cast<std::size_t>(NtoRight[leftTask]),
      leftTask, rightTask, NTask));

  iddat = static_cast<struct idmin_data *>(mymalloc(nbuf * sizeof(struct idmin_data)));

  // Pack received shadow minIDs and slab-local GrLen values and sort by minID.
  for (i = 0; i < nbuf; i++) {
    iddat[i].minID = buffer[i].MinID;
    iddat[i].index = 1 + Nslab[ThisTask] + i;
    iddat[i].len = buffer[i].GrLen;
  }

  qsort(iddat, nbuf, sizeof(struct idmin_data), comp_func2);

  // Apply each distinct remote minID once so GrLen accumulates without shadow duplicates.
  for (i = 0; i < nbuf; i++) {
    if (iddat[i].minID != P[iddat[i].index].MinID || iddat[i].len > 0) {
      newid = P[iddat[i].index].MinID;
      if (iddat[i].minID < newid)
        newid = iddat[i].minID;

      len = P[iddat[i].index].GrLen + iddat[i].len;

      pp = Head[iddat[i].index];
      do {
        P[pp].MinID = newid;
        P[pp].GrLen = len;
      } while ((pp = Next[pp]));

      while (i < (nbuf - 1)) {
        if (iddat[i + 1].minID == iddat[i].minID)
          i++;
        else
          break;
      }
    }
  }

  free(iddat);
  free(buffer);
  free(buftoright);
  free(buftoleft);
}

// Performs the initial exchange of x-slab boundary shadow particles within SearchRadius of
// each slab's left and right faces. Verifies exact counts against NtoLeft/NtoRight (aborting
// on mismatch), appends received shadows at P[1 + Nlocal ...], and increments Nlocal.
void exchange_shadow(void) {
  struct particle_data *buftoleft, *buftoright;
  int i, slab, nl, nr;
  int leftTask, rightTask;

  if (ThisTask == 0) {
    enzo::print(stdout, "exchanging shadows ...\n");
    fflush(stdout);
  }

  buftoleft = static_cast<struct particle_data *>(
      mymalloc(NtoLeft[ThisTask] * sizeof(struct particle_data)));
  buftoright = static_cast<struct particle_data *>(
      mymalloc(NtoRight[ThisTask] * sizeof(struct particle_data)));

  nl = nr = 0;

  for (i = 1; i <= Nlocal; i++) {
    //slab= (P[i].Pos[0]/BoxSize)*NTask;
    slab = P[i].slab;

    if (slab != ThisTask)
      MPI_Abort(MPI_COMM_WORLD, 11);

    if (P[i].Pos[0] < slab * (BoxSize / NTask) + SearchRadius)
      buftoleft[nl++] = P[i];

    if (P[i].Pos[0] > (slab + 1) * (BoxSize / NTask) - SearchRadius)
      buftoright[nr++] = P[i];
  }

  if (nl != NtoLeft[ThisTask]) {
    enzo::print(stderr, "[proc {}] error: shadows don't match! nl = {}, NtoLeft[{}] = {}\n",
                ThisTask, nl, ThisTask, NtoLeft[ThisTask]);
    MPI_Abort(MPI_COMM_WORLD, 11);
  }

  if (nr != NtoRight[ThisTask]) {
    enzo::print(stderr, "[proc {}] error: shadows don't match! nr = {}, NtoRight[{}] = {}\n",
                ThisTask, nr, ThisTask, NtoRight[ThisTask]);
    MPI_Abort(MPI_COMM_WORLD, 11);
  }

  rightTask = ThisTask + 1;
  if (rightTask == NTask)
    rightTask = 0;

  leftTask = ThisTask - 1;
  if (leftTask < 0)
    leftTask = NTask - 1;

  Nlocal += static_cast<int>(enzo::mpi::fof::exchange_slab_halos(
      buftoleft, static_cast<std::size_t>(NtoLeft[ThisTask]), buftoright,
      static_cast<std::size_t>(NtoRight[ThisTask]), &P[1 + Nlocal],
      static_cast<std::size_t>(NtoLeft[rightTask]), static_cast<std::size_t>(NtoRight[leftTask]),
      leftTask, rightTask, NTask));

  free(buftoright);
  free(buftoleft);
}

// Links all local and shadow particles by shifting the coarse chaining mesh across the box
// in steps of (Grid - 2) / Grid * GridExtension. Stepping by Grid - 2 cells preserves a
// 1-cell border on each face so find_groups sweeps interior cells without bounds checks.
void link_local_slab(void) {
  int nx, ny, nz;
  int iter;
  int count;

  iter = 1;

  for (GridCorner[0] = 0, nx = 0; nx < Nx;
       GridCorner[0] += (Grid - 2.0) / Grid * GridExtension, nx++)
    for (GridCorner[1] = 0, ny = 0; ny < Ny;
         GridCorner[1] += (Grid - 2.0) / Grid * GridExtension, ny++)
      for (GridCorner[2] = 0, nz = 0; nz < Nz;
           GridCorner[2] += (Grid - 2.0) / Grid * GridExtension, nz++) {
        if (ThisTask == 0)
          enzo::print("Grid placement number: {} out of {}\n", iter++, Nx * Ny * Nz);

        count = course_binning();

        if (count)
          find_groups();
      }

  if (ThisTask == 0) {
    enzo::print("main linking done.\n");
    fflush(stdout);
  }
}

// Sizes the coarse FOF chaining mesh so cell width matches SearchRadius (clamping Grid if
// GridExtension exceeds BoxSize and capping placements per axis at MaxPlacements). Allocates
// 3D grid tensors and initializes 1-based singleton linked lists for all Nlocal entries.
void init_coarse_grid(void) {
  int i;

  GridExtension = Grid * SearchRadius;

  if (GridExtension > BoxSize) {
    Grid = BoxSize / SearchRadius;
    GridExtension = Grid * SearchRadius;
  }

  if (BoxSize / ((Grid - 2.0) / Grid * GridExtension) > MaxPlacements) {
    GridExtension = BoxSize / MaxPlacements * Grid / (Grid - 2.001);
  }

  Nx = (int)(BoxSize / ((Grid - 2.0) / Grid * GridExtension) + 1);
  Ny = (int)(BoxSize / ((Grid - 2.0) / Grid * GridExtension) + 1);
  Nz = (int)(BoxSize / ((Grid - 2.0) / Grid * GridExtension) + 1);

  if (ThisTask == 0)
    enzo::print("\n\nGrid has to be placed ({}|{}|{}) times in each dimension.\n\n", Nx, Ny, Nz);

  GridFirst = i3tensor(0, Grid - 1, 0, Grid - 1, 0, Grid - 1);
  GridLast = i3tensor(0, Grid - 1, 0, Grid - 1, 0, Grid - 1);
  GridFlag = i3tensor(0, Grid - 1, 0, Grid - 1, 0, Grid - 1);

  GridNext = ivector(1, Nlocal);

  Tail = ivector(1, Nlocal);
  Len = ivector(1, Nlocal);
  Head = ivector(1, Nlocal);
  Next = ivector(1, Nlocal);

  if (ThisTask == 0)
    enzo::print("Nlocal= {} Task={}\n", Nlocal, ThisTask);

  for (i = 1; i <= Nlocal; i++) {
    Head[i] = Tail[i] = i;
    Next[i] = 0;
    Len[i] = 1;
  }
}

/*
void marking(void)
{
  int i;

  qsort(&P[1], Nlocal, sizeof(struct particle_data), comp_func_partcoord);
  
  for(i=1; i<=Nlocal; i++)
    P[i].ID   =  Noffset[ThisTask] + i; 
}
*/

void marking(void)
/* New code added to ensure no two particles lie on top of each other. */
{
  int i, k, iter, idone;

  if (ThisTask == 0) {
    enzo::print(stdout, "marking ...\n");
    fflush(stdout);
  }

  iter = 0;
  do {
    qsort(&P[1], Nlocal, sizeof(struct particle_data), comp_func_partcoord);

    for (i = 2, idone = 0; i <= Nlocal; i++)
      if (fabs(P[i - 1].Pos[0] - P[i].Pos[0]) < 1.0e-3 * Epsilon &&
          fabs(P[i - 1].Pos[1] - P[i].Pos[1]) < 1.0e-3 * Epsilon &&
          fabs(P[i - 1].Pos[2] - P[i].Pos[2]) < 1.0e-3 * Epsilon) {
        for (k = 0; k < 3; k++) {
          P[i].Pos[k] += (0.001 * Epsilon) * (2 * drand48() - 1);
        }
        /*
	      printf("Task %2d iter %d: Shifting particle %d (%e|%e|%e) -> (%e|%e|%e)\n",
	      ThisTask,iter,i,
	      posold[0], posold[1], posold[2],
	      P[i].Pos[0],P[i].Pos[1],P[i].Pos[2]);
	    */

        idone++;
      }
    fflush(stdout);
    iter++;
  } while (idone > 0 && iter < 10);

  qsort(&P[1], Nlocal, sizeof(struct particle_data), comp_func_partcoord);

  for (i = 1; i <= Nlocal; i++)
    P[i].ID = Noffset[ThisTask] + i;
}

double periodic(double x) {
  if (x > 0.5 * BoxSize)
    x -= BoxSize;

  if (x < -0.5 * BoxSize)
    x += BoxSize;

  return x;
}

double periodic_wrap(double x) {
  while (x > BoxSize)
    x -= BoxSize;

  while (x < 0)
    x += BoxSize;

  return x;
}

// Bins local and shadow particles falling inside [GridCorner, GridCorner + GridExtension)
// (under periodic wrapping) into the 3D coarse chaining mesh using GridFirst/GridLast/GridNext
// singly linked lists. Returns the number of binned particles (0 allows skipping find_groups).
int course_binning(void) {
  int i, j, k, n, count;
  double fac;
  double pos[3];

  if (ThisTask == 0) {
    enzo::print("course binning...");
    fflush(stdout);
  }

  for (i = 0; i < Grid; i++)
    for (j = 0; j < Grid; j++)
      for (k = 0; k < Grid; k++) {
        GridFirst[i][j][k] = 0;
        GridFlag[i][j][k] = 0;
      }

  for (n = 1; n <= Nlocal; n++)
    GridNext[n] = 0;

  // Map particles periodically into the current mesh patch and append to cell linked lists.
  fac = Grid / GridExtension;

  for (n = 1, count = 0; n <= Nlocal; n++) {
    for (k = 0; k < 3; k++) {
      pos[k] = P[n].Pos[k];
      if (pos[k] < GridCorner[k])
        pos[k] += BoxSize;
      else {
        if (pos[k] >= (GridCorner[k] + GridExtension))
          pos[k] -= BoxSize;
      }
    }

    if (pos[0] >= GridCorner[0])
      if (pos[0] < (GridCorner[0] + GridExtension))
        if (pos[1] >= GridCorner[1])
          if (pos[1] < (GridCorner[1] + GridExtension))
            if (pos[2] >= GridCorner[2])
              if (pos[2] < (GridCorner[2] + GridExtension)) {
                i = (pos[0] - GridCorner[0]) * fac;
                j = (pos[1] - GridCorner[1]) * fac;
                k = (pos[2] - GridCorner[2]) * fac;

                if (GridFirst[i][j][k]) {
                  GridNext[GridLast[i][j][k]] = n;
                  GridLast[i][j][k] = n;
                } else {
                  GridFirst[i][j][k] = GridLast[i][j][k] = n;
                }
                count++;
              }
  }

  if (ThisTask == 0) {
    enzo::print("done.  (count={})\n", count);
    fflush(stdout);
  }

  return count;
}

// Sweeps interior coarse-mesh cells [1, Grid - 2]^3 to link particles within SearchRadius.
// Splits the 13 forward half-shell neighbor offsets into two passes (7 forward faces/edges/
// corner plus self-cell, then 6 diagonal offsets) so every cell pair is checked exactly once.
void find_groups(void) {
  int i, j, k;
  int p;

  if (ThisTask == 0) {
    enzo::print("linking...");
    fflush(stdout);
  }

  for (i = Grid - 2; i >= 1; i--)
    for (j = Grid - 2; j >= 1; j--)
      for (k = Grid - 2; k >= 1; k--) {
        if ((p = GridFirst[i][j][k])) {
          do {
            check_cell(p, i + 1, j, k);
            check_cell(p, i + 1, j + 1, k);
            check_cell(p, i + 1, j, k + 1);
            check_cell(p, i + 1, j + 1, k + 1);
            check_cell(p, i, j + 1, k);
            check_cell(p, i, j + 1, k + 1);
            check_cell(p, i, j, k + 1);

            check_cell(p, i, j, k);
          } while ((p = GridNext[p]));
        }
      }

  // Second half-shell pass covers the remaining 6 signed diagonal neighbor offsets.
  for (i = Grid - 2; i >= 1; i--)
    for (j = Grid - 2; j >= 1; j--)
      for (k = Grid - 2; k >= 1; k--) {
        if ((p = GridFirst[i][j][k])) {
          do {
            check_cell(p, i + 1, j, k - 1);
            check_cell(p, i + 1, j - 1, k);
            check_cell(p, i, j - 1, k + 1);
            check_cell(p, i - 1, j + 1, k + 1);
            check_cell(p, i - 1, j - 1, k + 1);
            check_cell(p, i + 1, j - 1, k + 1);
          } while ((p = GridNext[p]));
        }
      }

  if (ThisTask == 0) {
    enzo::print("done.\n");
    fflush(stdout);
  }
}

// Tests particle p against every particle s in coarse cell (i, j, k), merging FOF components
// whenever the periodic minimum-image squared separation is below SearchRadius^2. Merges
// use union-by-size linked-list concatenation (relabeling Head[] on the shorter chain). Sets
// GridFlag[i][j][k] when all members share one Head so later same-group calls return early.
void check_cell(int p, int i, int j, int k) {
  double r2, s2, dx, dy, dz;
  int pp, ss;
  int s, flag;

  if ((s = GridFirst[i][j][k])) {
    flag = Head[s];
    if (GridFlag[i][j][k]) {
      if (Head[s] == Head[p])
        return;
    }
  } else
    flag = 0;

  s2 = SearchRadius * SearchRadius;

  while (s) {
    if (Head[s] != flag)
      flag = 0;

    if (Head[p] != Head[s]) /* only if not yet linked */
    {
      dx = P[p].Pos[0] - P[s].Pos[0];
      dy = P[p].Pos[1] - P[s].Pos[1];
      dz = P[p].Pos[2] - P[s].Pos[2];

      dx = periodic(dx);
      dy = periodic(dy);
      dz = periodic(dz);

      r2 = dx * dx + dy * dy + dz * dz;

      if (r2 < s2) /* ok, we have a partner */
      {
        if (Len[Head[p]] > Len[Head[s]]) /* p group is longer */
        {
          Next[Tail[Head[p]]] = Head[s];

          Tail[Head[p]] = Tail[Head[s]];

          Len[Head[p]] += Len[Head[s]];

          ss = Head[s];
          do {
            Head[ss] = Head[p];
          } while ((ss = Next[ss]));

          flag = 0;
        } else {
          Next[Tail[Head[s]]] = Head[p];

          Tail[Head[s]] = Tail[Head[p]];

          Len[Head[s]] += Len[Head[p]];

          pp = Head[p];
          do {
            Head[pp] = Head[s];
          } while ((pp = Next[pp]));

          flag = 0;
        }

        if (GridFlag[i][j][k])
          return;
      }
    }

    s = GridNext[s];
  }

  if (flag)
    GridFlag[i][j][k] = 1;
}

// Merges the distinct FOF linked-list components containing 1-based particles p and s by
// appending the shorter list to the longer one and relabeling Head[] along the shorter chain.
// Increments NLinkAccross for each merge to track cross-slab convergence in link_accross.
void linkit(int p, int s) {
  int ss, pp;

  if (Head[p] != Head[s]) /* only if not yet linked */
  {
    NLinkAccross++;

    if (Len[Head[p]] > Len[Head[s]]) /* p group is longer */
    {
      Next[Tail[Head[p]]] = Head[s];

      Tail[Head[p]] = Tail[Head[s]];

      Len[Head[p]] += Len[Head[s]];

      ss = Head[s];
      do {
        Head[ss] = Head[p];
      } while ((ss = Next[ss]));
    } else {
      Next[Tail[Head[s]]] = Head[p];

      Tail[Head[s]] = Tail[Head[p]];

      Len[Head[s]] += Len[Head[p]];

      pp = Head[p];
      do {
        Head[pp] = Head[s];
      } while ((pp = Next[pp]));
    }
  }
}

// Allocates size bytes via malloc, aborting all MPI ranks (code 88) on allocation failure.
void *mymalloc(size_t size) {
  void *p;

  p = malloc(size);

  if (!p) {
    enzo::print("Failed to alloc {} bytes on process {}.\n", (int)size, ThisTask);
    fflush(stdout);
    MPI_Abort(MPI_COMM_WORLD, 88);
  }
  return p;
}

// Caps gas-particle (Type == 0) star formation rates to 0.9 * 0.01 * Mclouds / tdyn (converted
// to Msun/yr) when Sfr > 1.1 * ratetdyn and Rho < 1e-5, using physical dynamical time tdyn
// computed from proper density Rho / Time^3. Currently unused (call site commented in main).
void adjust_sfr() {
  int i;
  double tdyn, ratetdyn;

  for (i = 1; i <= Nlocal; i++) {
    if (P[i].Type == 0) {
      tdyn = 1 / sqrt(4 * PI * G * P[i].Rho / (Time * Time * Time));

      ratetdyn = (1 - 0.1) * 0.01 * P[i].Mclouds / tdyn;

      ratetdyn *= (UnitMass_in_g / SOLAR_MASS) / (UnitTime_in_s / SEC_PER_YEAR);

      if (P[i].Sfr > 1.1 * ratetdyn && P[i].Rho < 1.0e-5)
        P[i].Sfr = ratetdyn;
    }
  }
}

// Converts binary fofprop_fname and catalogue_fname into a rank-0 ASCII halo summary table.
// Scales masses to solar masses and maps halo centers of mass back to global box coordinates
// using leftEdge and rightEdge. Currently unused (call site commented out in main).
void write_ascii_catalog(char *catalogue_fname, char *fofprop_fname, char *cataloguetxt) {
  FILE *in, *out;
  int i, Ngroups, *Npart_g;
  float *CM, *Mass;
  double SolarMass = UnitMass_in_g / enzo::phys::SolarMass;
  float RootBoxSize[3];

  if (ThisTask == 0) {
    for (i = 0; i < 3; i++)
      RootBoxSize[i] = BoxSize / (rightEdge[i] - leftEdge[i]);

    in = fopen(fofprop_fname, "r");
    assert(in != NULL);

    fof_read_exact(&Ngroups, sizeof(int), 1, in);
    CM = static_cast<float *>(malloc(sizeof(float) * 3 * Ngroups));
    Mass = static_cast<float *>(malloc(sizeof(float) * Ngroups));
    fof_read_exact(CM, sizeof(float), 3 * Ngroups, in);
    fof_read_exact(Mass, sizeof(float), Ngroups, in);
    fclose(in);

    in = fopen(catalogue_fname, "r");
    assert(in != NULL);
    fof_read_exact(&Ngroups, sizeof(int), 1, in);
    Npart_g = static_cast<int *>(malloc(sizeof(int) * Ngroups));
    fof_read_exact(Npart_g, sizeof(int), Ngroups, in);
    fclose(in);

    out = fopen(cataloguetxt, "w");
    assert(out != NULL);
    enzo::print(out, "#{:>7s} {:>12s} {:>12s} {:>12s} {:>12s} {:>12s}\n", "Halo", "Npart",
                "Mass [Msun]", "CM(x)", "CM(y)", "CM(z)");
    for (i = 0; i < Ngroups; i++)
      enzo::print(out, "{:8d} {:12d} {:12.6g} {:12.6f} {:12.6f} {:12.6f}\n", i, Npart_g[i],
                  Mass[i] * SolarMass, CM[3 * i + 0] / RootBoxSize[0] + leftEdge[0],
                  CM[3 * i + 1] / RootBoxSize[1] + leftEdge[1],
                  CM[3 * i + 2] / RootBoxSize[2] + leftEdge[2]);
    fclose(out);

    free(Npart_g);
    free(Mass);
    free(CM);

  }  // ENDIF root task
}
