#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "mpi/EnzoMpiFOF.h"
#include "allvars.h"
#include "proto.h"

struct io_header_1 {
  int npart[6];
  double mass[6];
  double time;
  double redshift;
  int flag_sfr;
  int flag_feedback;
  int npartTotal[6];
  int flag_cooling;
  int num_files;
  double BoxSize;
  double Omega0;
  double OmegaLambda;
  double HubbleParam;
  int flag_multiphase;
  int flag_stellarage;
  int flag_sfrhistogram;
  char fill[84]; /* fills to 256 Bytes */
} header1;

#define BUFSIZE 10000

/* Streams Gadget-1 Fortran-unformatted snapshot file(s) (`fname` or `fname.<i>`) and
 * scatters particles via nonblocking MPI slab exchange into P[1..Nlocal].
 *
 * Allocates P via allocate_memory and invokes enzo::mpi::fof::scatter_input_slabs_nbx,
 * which reads snapshot blocks in lockstep streams and routes each particle to the MPI
 * rank owning its x-slab (BoxSize / NTask).
 *
 * Step 1: Allocate P and launch the NBX slab-scatter callback over all snapshot files.
 * Step 2: Open per-field FILE streams and seek past preceding Fortran record blocks.
 * Step 3: Stream particle records for all 6 types, compute slab index, and emit.
 * Step 4: Close all open snapshot streams for the current file.
 *
 * Collective on MPI_COMM_WORLD; only rank 0 reads files inside the scatter callback. */
void loadpositions(char *fname, int files) {
  FILE *fd, *fdvel, *fdPID, *fdmass, *fdu, *fdrho, *fdmfs = NULL, *fdsfr = NULL, *fdclouds = NULL;
  char buf[200];
  int i, j, k;
  int n, particleid;
  float pos[3], vel[3], mass, intenergy, rho;
  float mfs, sfr, mclouds;

  // Step 1: Allocate P and launch the NBX slab-scatter callback over all snapshot files.
  allocate_memory();
  struct particle_data *local_p0 =
      (P != NULL && (Nslab[ThisTask] + Nshadow[ThisTask]) > 0) ? &P[1] : NULL;
  Nlocal = enzo::mpi::fof::scatter_input_slabs_nbx<struct particle_data>(
      local_p0, Nslab[ThisTask], BoxSize, ThisTask, NTask, BUFSIZE, [&](auto &emit) {
        for (i = 0; i < files; i++) {
          if (files > 1)
            enzo::format_to_buf(buf, "{}.{}", fname, i);
          else
            enzo::format_to_buf(buf, "{}", fname);

          if (!(fd = fopen(buf, "r"))) {
            enzo::print("can't open file `{}`\n", buf);
            MPI_Abort(MPI_COMM_WORLD, 1);
            exit(1);
          }

          enzo::print("reading `{}' ...\n", buf);
          fflush(stdout);

          // Step 2: Open per-field FILE streams and seek past preceding Fortran record blocks.
          fdvel = fopen(buf, "r");
          fof_skip_marker(fdvel);
          fof_read_exact(&header1, sizeof(header1), 1, fdvel);
          fof_skip_marker(fdvel);
          fof_skip_marker(fdvel);
          for (k = 0; k < 6; k++) /* skip pos data */
            fseek(fdvel, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdvel);
          fof_skip_marker(fdvel);

          fdPID = fopen(buf, "r");
          fof_skip_marker(fdPID);
          fof_read_exact(&header1, sizeof(header1), 1, fdPID);
          fof_skip_marker(fdPID);
          fof_skip_marker(fdPID);
          for (k = 0; k < 6; k++) /* skip pos data */
            fseek(fdPID, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdPID);
          fof_skip_marker(fdPID);
          for (k = 0; k < 6; k++) /* skip vel data */
            fseek(fdPID, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdPID);
          fof_skip_marker(fdPID);

          fdmass = fopen(buf, "r");
          fof_skip_marker(fdmass);
          fof_read_exact(&header1, sizeof(header1), 1, fdmass);
          fof_skip_marker(fdmass);
          fof_skip_marker(fdmass);
          for (k = 0; k < 6; k++) /* skip pos data */
            fseek(fdmass, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdmass);
          fof_skip_marker(fdmass);
          for (k = 0; k < 6; k++) /* skip vel data */
            fseek(fdmass, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdmass);
          fof_skip_marker(fdmass);
          for (k = 0; k < 6; k++) /* skip id data */
            fseek(fdmass, header1.npart[k] * sizeof(int), SEEK_CUR);
          fof_skip_marker(fdmass);
          fof_skip_marker(fdmass);

          fdu = fopen(buf, "r");
          fof_skip_marker(fdu);
          fof_read_exact(&header1, sizeof(header1), 1, fdu);
          fof_skip_marker(fdu);
          fof_skip_marker(fdu);
          for (k = 0; k < 6; k++) /* skip pos data */
            fseek(fdu, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdu);
          fof_skip_marker(fdu);
          for (k = 0; k < 6; k++) /* skip vel data */
            fseek(fdu, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdu);
          fof_skip_marker(fdu);
          for (k = 0; k < 6; k++) /* skip id data */
            fseek(fdu, header1.npart[k] * sizeof(int), SEEK_CUR);
          fof_skip_marker(fdu);
          fof_skip_marker(fdu);
          for (k = 0; k < 6; k++) /* skip masses */
            if (header1.mass[k] == 0)
              fseek(fdu, header1.npart[k] * sizeof(float), SEEK_CUR);
          fof_skip_marker(fdu);
          fof_skip_marker(fdu);

          fdrho = fopen(buf, "r");
          fof_skip_marker(fdrho);
          fof_read_exact(&header1, sizeof(header1), 1, fdrho);
          fof_skip_marker(fdrho);
          fof_skip_marker(fdrho);
          for (k = 0; k < 6; k++) /* skip pos data */
            fseek(fdrho, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdrho);
          fof_skip_marker(fdrho);
          for (k = 0; k < 6; k++) /* skip vel data */
            fseek(fdrho, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
          fof_skip_marker(fdrho);
          fof_skip_marker(fdrho);
          for (k = 0; k < 6; k++) /* skip id data */
            fseek(fdrho, header1.npart[k] * sizeof(int), SEEK_CUR);
          fof_skip_marker(fdrho);
          fof_skip_marker(fdrho);
          for (k = 0; k < 6; k++) /* skip masses */
            if (header1.mass[k] == 0)
              fseek(fdrho, header1.npart[k] * sizeof(float), SEEK_CUR);
          fof_skip_marker(fdrho);
          fof_skip_marker(fdrho); /* skip u */
          fseek(fdrho, header1.npart[0] * sizeof(float), SEEK_CUR);
          fof_skip_marker(fdrho);
          fof_skip_marker(fdrho);

          if (header1.flag_sfr) {
            fdmfs = fopen(buf, "r");
            fof_skip_marker(fdmfs);
            fof_read_exact(&header1, sizeof(header1), 1, fdmfs);
            fof_skip_marker(fdmfs);
            fof_skip_marker(fdmfs);
            for (k = 0; k < 6; k++) /* skip pos data */
              fseek(fdmfs, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
            fof_skip_marker(fdmfs);
            fof_skip_marker(fdmfs);
            for (k = 0; k < 6; k++) /* skip vel data */
              fseek(fdmfs, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
            fof_skip_marker(fdmfs);
            fof_skip_marker(fdmfs);
            for (k = 0; k < 6; k++) /* skip id data */
              fseek(fdmfs, header1.npart[k] * sizeof(int), SEEK_CUR);
            fof_skip_marker(fdmfs);

            fof_skip_marker(fdmfs);
            for (k = 0; k < 6; k++) /* skip masses */
              if (header1.mass[k] == 0)
                fseek(fdmfs, header1.npart[k] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdmfs);

            fof_skip_marker(fdmfs); /* skip u */
            fseek(fdmfs, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdmfs);

            fof_skip_marker(fdmfs); /* skip rho */
            fseek(fdmfs, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdmfs);

            fof_skip_marker(fdmfs); /* skip ne */
            fseek(fdmfs, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdmfs);

            fof_skip_marker(fdmfs); /* skip nh */
            fseek(fdmfs, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdmfs);

            fof_skip_marker(fdmfs);
          }

          if (header1.flag_sfr) {
            fdsfr = fopen(buf, "r");
            fof_skip_marker(fdsfr);
            fof_read_exact(&header1, sizeof(header1), 1, fdsfr);
            fof_skip_marker(fdsfr);
            fof_skip_marker(fdsfr);
            for (k = 0; k < 6; k++) /* skip pos data */
              fseek(fdsfr, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
            fof_skip_marker(fdsfr);
            fof_skip_marker(fdsfr);
            for (k = 0; k < 6; k++) /* skip vel data */
              fseek(fdsfr, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
            fof_skip_marker(fdsfr);
            fof_skip_marker(fdsfr);
            for (k = 0; k < 6; k++) /* skip id data */
              fseek(fdsfr, header1.npart[k] * sizeof(int), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr);
            for (k = 0; k < 6; k++) /* skip masses */
              if (header1.mass[k] == 0)
                fseek(fdsfr, header1.npart[k] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr); /* skip u */
            fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr); /* skip rho */
            fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr); /* skip ne */
            fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr); /* skip nh */
            fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr); /* skip mfs */
            fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            if (header1.flag_multiphase > 0) {
              fof_skip_marker(fdsfr); /* skip cold cloud mass */
              fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
              fof_skip_marker(fdsfr);
            }

            fof_skip_marker(fdsfr); /* skip hsml */
            fseek(fdsfr, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdsfr);

            fof_skip_marker(fdsfr);
          }

          if (header1.flag_sfr && header1.flag_multiphase) {
            fdclouds = fopen(buf, "r");
            fof_skip_marker(fdclouds);
            fof_read_exact(&header1, sizeof(header1), 1, fdclouds);
            fof_skip_marker(fdclouds);
            fof_skip_marker(fdclouds);
            for (k = 0; k < 6; k++) /* skip pos data */
              fseek(fdclouds, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
            fof_skip_marker(fdclouds);
            fof_skip_marker(fdclouds);
            for (k = 0; k < 6; k++) /* skip vel data */
              fseek(fdclouds, header1.npart[k] * sizeof(float) * 3, SEEK_CUR);
            fof_skip_marker(fdclouds);
            fof_skip_marker(fdclouds);
            for (k = 0; k < 6; k++) /* skip id data */
              fseek(fdclouds, header1.npart[k] * sizeof(int), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds);
            for (k = 0; k < 6; k++) /* skip masses */
              if (header1.mass[k] == 0)
                fseek(fdclouds, header1.npart[k] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds); /* skip u */
            fseek(fdclouds, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds); /* skip rho */
            fseek(fdclouds, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds); /* skip ne */
            fseek(fdclouds, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds); /* skip nh */
            fseek(fdclouds, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds); /* skip mfs */
            fseek(fdclouds, header1.npart[0] * sizeof(float), SEEK_CUR);
            fof_skip_marker(fdclouds);

            fof_skip_marker(fdclouds);
          }

          // Step 3: Stream particle records for all 6 types, compute slab index, and emit.
          fof_skip_marker(fd);
          fof_read_exact(&header1, sizeof(header1), 1, fd);
          fof_skip_marker(fd);

          fof_skip_marker(fd);
          for (k = 0; k < 6; k++) {
            for (n = 0; n < header1.npart[k]; n++) {
              fof_read_exact(&pos[0], sizeof(float), 3, fd);
              fof_read_exact(&vel[0], sizeof(float), 3, fdvel);
              fof_read_exact(&particleid, sizeof(int), 1, fdPID);

              if (k == 0) {
                fof_read_exact(&intenergy, sizeof(float), 1, fdu);
                fof_read_exact(&rho, sizeof(float), 1, fdrho);
              } else
                intenergy = rho = 0;

              // Read per-particle mass when header1.mass[k] == 0 and optional SFR fields.
              if (header1.mass[k] > 0)
                mass = header1.mass[k];
              else
                fof_read_exact(&mass, sizeof(float), 1, fdmass);

              if (header1.flag_sfr && k == 0) {
                fof_read_exact(&mfs, sizeof(float), 1, fdmfs);
                fof_read_exact(&sfr, sizeof(float), 1, fdsfr);
                if (header1.flag_multiphase)
                  fof_read_exact(&mclouds, sizeof(float), 1, fdclouds);
                else
                  mclouds = 0;
              } else
                mfs = sfr = mclouds = 0;

              // Pack particle_data record, assign x-slab index, and emit to NBX scatter.
              struct particle_data part{};
              for (j = 0; j < 3; j++) {
                part.Pos[j] = static_cast<double>(pos[j]);
                part.Vel[j] = vel[j];
              }
              part.PartID = particleid;
              part.Mass = mass;
              part.Type = k;
              part.Mfs = mfs;
              part.Sfr = sfr;
              part.Energy = intenergy;
              part.Rho = rho;
              part.Mclouds = mclouds;
              part.slab = enzo::mpi::fof::compute_slab_index(part.Pos[0], BoxSize, NTask);

              emit(part);
            }
          }
          fof_skip_marker(fd);

          // Step 4: Close all open snapshot streams for the current file.
          fclose(fd);
          fclose(fdvel);
          fclose(fdPID);
          fclose(fdmass);
          fclose(fdu);
          fclose(fdrho);
          if (header1.flag_sfr) {
            fclose(fdmfs);
            fclose(fdsfr);
            if (header1.flag_multiphase)
              fclose(fdclouds);
          }
        }
      });
}

/* Probes Gadget-1 snapshot `fname.0` (multi-file) or `fname` (single-file) to read
 * header1, populate global NumPart, BoxSize, Omega, OmegaLambda, and Time, and
 * return the snapshot file count. Exits if neither snapshot path can be opened. */
int find_files(char *fname) {
  FILE *fd;
  char buf[200], buf1[200];
  int j;

  enzo::format_to_buf(buf, "{}.{}", fname, 0);
  enzo::format_to_buf(buf1, "{}", fname);

  if ((fd = fopen(buf, "r"))) {
    fof_skip_marker(fd);
    fof_read_exact(&header1, sizeof(header1), 1, fd);
    fof_skip_marker(fd);
    fclose(fd);

    for (j = 0, NumPart = 0; j < 5; j++)
      NumPart += header1.npartTotal[j];

    BoxSize = header1.BoxSize;
    Omega = header1.Omega0;
    OmegaLambda = header1.OmegaLambda;
    Time = header1.time;

    if (ThisTask == 0) {
      enzo::print("BoxSize={:g}  Omega0={:g}  OmegaLambda={:g}  Time={:g}\n", BoxSize, Omega,
                  OmegaLambda, Time);
      enzo::print("NumPart= {}\n", NumPart);
    }

    return header1.num_files;
  }

  // Fallback to single-file snapshot path when fname.0 is absent.
  if ((fd = fopen(buf1, "r"))) {
    fof_skip_marker(fd);
    fof_read_exact(&header1, sizeof(header1), 1, fd);
    fof_skip_marker(fd);
    fclose(fd);

    for (j = 0, NumPart = 0; j < 5; j++)
      NumPart += header1.npart[j];

    BoxSize = header1.BoxSize;
    Omega = header1.Omega0;
    OmegaLambda = header1.OmegaLambda;
    Time = header1.time;

    if (ThisTask == 0) {
      enzo::print("BoxSize= {:g}  Omega0={:g}  OmegaLambda={:g}  Time={:g}\n", BoxSize, Omega,
                  OmegaLambda, Time);
      enzo::print("NumPart= {}\n", NumPart);
    }

    return 1;
  }

  enzo::print("Error. Can't find snapshot!\nneither as `{}'\nnor as `{}'\n\n", buf, buf1);

  exit(1);
  return 0;
}

/* Counts per-slab (Nslab) and boundary-buffer (NtoLeft, NtoRight) particles across
 * all Gadget-1 snapshot files on rank 0, broadcasts counts via MPI_Bcast, and computes
 * periodic shadow-zone counts (Nshadow) and global particle offsets (Noffset). */
void count_local_particles(char *fname, int files) {
  FILE *fd;
  char buf[200];
  int i, j, k;
  int n, slab;
  float pos[3];

  Nslab = static_cast<int *>(malloc(sizeof(int) * NTask));
  Nshadow = static_cast<int *>(malloc(sizeof(int) * NTask));
  Noffset = static_cast<int *>(malloc(sizeof(int) * NTask));
  NtoLeft = static_cast<int *>(malloc(sizeof(int) * NTask));
  NtoRight = static_cast<int *>(malloc(sizeof(int) * NTask));

  for (i = 0; i < NTask; i++)
    Nslab[i] = Nshadow[i] = Noffset[i] = NtoLeft[i] = NtoRight[i] = 0;

  // Rank 0 scans particle positions across all snapshot files to bin x-slabs.
  if (ThisTask == 0) {
    for (i = 0; i < files; i++) {
      if (files > 1)
        enzo::format_to_buf(buf, "{}.{}", fname, i);
      else
        enzo::format_to_buf(buf, "{}", fname);

      if (!(fd = fopen(buf, "r"))) {
        enzo::print("can't open file `{}`\n", buf);
        MPI_Abort(MPI_COMM_WORLD, 1);
        exit(1);
      }

      enzo::print("reading `{}' ...\n", buf);
      fflush(stdout);

      fof_skip_marker(fd);
      fof_read_exact(&header1, sizeof(header1), 1, fd);
      fof_skip_marker(fd);

      // Classify each particle into slab [0, NTask) and check SearchRadius slab borders.
      fof_skip_marker(fd);
      for (k = 0; k < 6; k++) {
        for (n = 0; n < header1.npart[k]; n++) {
          fof_read_exact(&pos[0], sizeof(float), 3, fd);

          slab = enzo::mpi::fof::compute_slab_index(static_cast<double>(pos[0]), BoxSize, NTask);

          Nslab[slab]++;

          if (pos[0] < slab * (BoxSize / NTask) + SearchRadius) {
            NtoLeft[slab]++;
          }

          if (pos[0] > (slab + 1) * (BoxSize / NTask) - SearchRadius) {
            NtoRight[slab]++;
          }
        }
      }
      fof_skip_marker(fd);
      fclose(fd);
    }
  }

  // Broadcast slab/boundary counts and accumulate periodic left/right shadow counts.
  MPI_Bcast(Nslab, NTask, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(NtoLeft, NTask, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(NtoRight, NTask, MPI_INT, 0, MPI_COMM_WORLD);

  for (i = 0; i < NTask; i++) {
    if (i < NTask - 1)
      Nshadow[i] += NtoLeft[i + 1];
    else
      Nshadow[i] += NtoLeft[0];

    if (i > 0)
      Nshadow[i] += NtoRight[i - 1];
    else
      Nshadow[i] += NtoRight[NTask - 1];
  }

  for (i = 0; i < NTask; i++)
    for (j = 0, Noffset[i] = 0; j < i; j++)
      Noffset[i] += Nslab[j];
}
