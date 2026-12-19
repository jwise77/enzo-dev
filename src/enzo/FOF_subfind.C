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

#include "FOF_allvars.h"
#include "FOF_proto.h"

/************************************************************************/

void subfind(FOFData &D, Eint CycleNumber, FLOAT EnzoTime) {
  FILE *fd = NULL;
  hid_t file_id = -1, dset_id, dspace_id, group_id;
  hsize_t hdims[2];

  Eint i, k, Index, dim, gr, task, head = 0, len = 0, nsubs = 0;
  Eint start = 0;
  Eint parent;
  Real cm[3], cmv[3], AM[3], mtot, mstars, redshift, spin, vrms;
  Real mvir, rvir;
  Real corner[3];
  FOF_particle_data *Pbuf = NULL;
  Eint *sublen = NULL, *suboffset = NULL;
  Eint *fsuboffset = NULL;

  const char *FOF_dirname = "FOF";
  char catalogue_fname[200];
  char particle_fname[200];
  char halo_name[200];

  PINT *TempPINT = NULL;
  double *temp = NULL;
  Real *msub = NULL;

#ifdef USE_MPI
  MPI_Status status;
  FOF_particle_data *partbuf = NULL;
  Eint *bufsublen = NULL, *bufsuboffset = NULL, *fbufsuboffset = NULL;
  Real *bufmsub = NULL;
#endif

  D.NSubGroupsAll = 0;

  enzo::format_to_buf(catalogue_fname, "{}/subgroups_{:05d}.dat", FOF_dirname, CycleNumber);
  enzo::format_to_buf(particle_fname, "{}/subparticles_{:05d}.h5", FOF_dirname, CycleNumber);

  int open_ok = 1;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (debug)
      enzo::print(stdout, "FOF: Saving subhalo list to {}\n", catalogue_fname);

    if ((fd = fopen(catalogue_fname, "w")) == NULL) {
      open_ok = 0;
    } else {
      // Write header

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
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Eint>(), "Number of groups",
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

#ifdef USE_MPI
  FOFScopedMpiType mpi_fof_part(static_cast<int>(sizeof(FOF_particle_data)));
#endif

  for (gr = D.NgroupsAll - 1; gr >= 0;) {
    for (task = 0; task < NumberOfProcessors && (gr - task) >= 0; task++) {
      if (MyProcessorNumber == task) {
        head = D.GroupDatAll[gr - task].Tag;
        len = D.GroupDatAll[gr - task].Len;

        sublen = new Eint[len / D.DesLinkNgb];
        suboffset = new Eint[len / D.DesLinkNgb];
        fsuboffset = new Eint[len / D.DesLinkNgb];
        msub = new Real[len / D.DesLinkNgb];
        Pbuf = new FOF_particle_data[len];
      }  // ENDIF this task

      get_particles(task, head, len, Pbuf, D);

    }  // ENDFOR task

    /* ok, this process got a group */

    if (gr - MyProcessorNumber >= 0) {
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

    }  // ENDIF got a group

    for (task = 0; task < NumberOfProcessors && gr - task >= 0; task++) {
      parent = D.NgroupsAll - (gr - task) - 1;

      if (MyProcessorNumber == ROOT_PROCESSOR) {
        if (task == 0) {
          for (i = 0; i < nsubs; i++) {
            get_properties(D, Pbuf + suboffset[i], sublen[i], true, cm, cmv, &mtot, &mstars, &mvir,
                           &rvir, AM, &vrms, &spin);
            msub[i] = mtot;

            enzo::print(fd,
                        "{:12} {:12} {:12} {:12d} {:12d} {:12d} {:12d} {:12} {:12} {:12} {:12} "
                        "{:12} {:12} {:12} {:12} {:12} {:12}\n",
                        enzo::full_prec(cm[0]), enzo::full_prec(cm[1]), enzo::full_prec(cm[2]), i,
                        parent, suboffset[i], sublen[i], enzo::full_prec(mtot),
                        enzo::full_prec(mstars), enzo::full_prec(cmv[0]), enzo::full_prec(cmv[1]),
                        enzo::full_prec(cmv[2]), enzo::full_prec(vrms), enzo::full_prec(AM[0]),
                        enzo::full_prec(AM[1]), enzo::full_prec(AM[2]), enzo::full_prec(spin));

          }  // ENDFOR subgroups

          for (i = 0; i < nsubs; i++) {
            fsuboffset[i] = suboffset[i];
            suboffset[i] += start;
          }
          start += D.GroupDatAll[gr - task].Len;

          if (HaloFinderOutputParticleList) {
            len = D.GroupDatAll[gr - task].Len;
            ;

            temp = new double[3 * len];
            TempPINT = new PINT[len];
            Index = 0;
            for (dim = 0; dim < 3; dim++)
              for (i = 0; i < len; i++, Index++)
                temp[Index] = Pbuf[i].Pos[dim] / D.BoxSize;
            for (i = 0; i < len; i++)
              TempPINT[i] = Pbuf[i].PartID;

            get_properties(D, Pbuf, len, true, cm, cmv, &mtot, &mstars, &mvir, &rvir, AM, &vrms,
                           &spin);

            enzo::format_to_buf(halo_name, "Halo{:08d}", parent);
            group_id = H5Gcreate(file_id, halo_name, 0);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Eint>(), "NumberOfSubhalos", &nsubs);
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

            if (nsubs > 0) {
              hdims[0] = (hsize_t)nsubs;
              hdims[1] = 1;
              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Mass", enzo::hdf5_mem_type<Real>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)msub);
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Size", enzo::hdf5_mem_type<Eint>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)sublen);
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Offset", enzo::hdf5_mem_type<Eint>(),
                                  dspace_id, H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)fsuboffset);
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

            }  // ENDIF nsubs>0

            hdims[0] = 3;
            hdims[1] = (hsize_t)len;
            dspace_id = H5Screate_simple(2, hdims, NULL);
            dset_id =
                H5Dcreate(group_id, "Particle Position", H5T_NATIVE_DOUBLE, dspace_id, H5P_DEFAULT);
            H5Dwrite(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
            H5Sclose(dspace_id);
            H5Dclose(dset_id);

            hdims[0] = (hsize_t)len;
            hdims[1] = 1;
            dspace_id = H5Screate_simple(1, hdims, NULL);
            dset_id = H5Dcreate(group_id, "Particle ID", enzo::hdf5_mem_type<PINT>(), dspace_id,
                                H5P_DEFAULT);
            H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     (void *)TempPINT);
            H5Sclose(dspace_id);
            H5Dclose(dset_id);

            H5Gclose(group_id);

            delete[] temp;
            delete[] TempPINT;

          }  // ENDIF output particle list

          D.NSubGroupsAll += nsubs;
        }  // ENDIF task == 0

        // task != 0
        else {
#ifdef USE_MPI
          MPI_Recv(&nsubs, 1, enzo::mpi_type<Eint>(), task, task, MPI_COMM_WORLD, &status);
          if (nsubs > 0) {
            bufmsub = new Real[nsubs];
            bufsublen = new Eint[nsubs];
            bufsuboffset = new Eint[nsubs];
            fbufsuboffset = new Eint[nsubs];

            MPI_Recv(bufsublen, nsubs, enzo::mpi_type<Eint>(), task, task, MPI_COMM_WORLD, &status);
            MPI_Recv(bufsuboffset, nsubs, enzo::mpi_type<Eint>(), task, task, MPI_COMM_WORLD,
                     &status);

            for (i = 0; i < nsubs; i++) {
              fbufsuboffset[i] = bufsuboffset[i];
              bufsuboffset[i] += start;
            }

          }  // ENDIF subgroups

          parent = D.NgroupsAll - (gr - task) - 1;

          len = D.GroupDatAll[gr - task].Len;
          partbuf = new FOF_particle_data[len];

          MPI_Recv(partbuf, enzo::mpi_count(len), mpi_fof_part.type, task, task, MPI_COMM_WORLD,
                   &status);

          for (i = 0; i < nsubs; i++) {
            get_properties(D, partbuf + bufsuboffset[i] - start, bufsublen[i], true, cm, cmv, &mtot,
                           &mstars, &mvir, &rvir, AM, &vrms, &spin);
            bufmsub[i] = mtot;

            enzo::print(fd,
                        "{:12} {:12} {:12} {:12d} {:12d} {:12d} {:12d} {:12} {:12} {:12} {:12} "
                        "{:12} {:12} {:12} {:12} {:12} {:12}\n",
                        enzo::full_prec(cm[0]), enzo::full_prec(cm[1]), enzo::full_prec(cm[2]), i,
                        parent, bufsuboffset[i], bufsublen[i], enzo::full_prec(mtot),
                        enzo::full_prec(mstars), enzo::full_prec(cmv[0]), enzo::full_prec(cmv[1]),
                        enzo::full_prec(cmv[2]), enzo::full_prec(vrms), enzo::full_prec(AM[0]),
                        enzo::full_prec(AM[1]), enzo::full_prec(AM[2]), enzo::full_prec(spin));
          }  // ENDFOR subgroups

          if (HaloFinderOutputParticleList) {
            temp = new double[3 * len];
            TempPINT = new PINT[len];
            Index = 0;
            for (dim = 0; dim < 3; dim++)
              for (i = 0; i < len; i++, Index++)
                temp[Index] = partbuf[i].Pos[dim] / D.BoxSize;
            for (i = 0; i < len; i++)
              TempPINT[i] = partbuf[i].PartID;

            get_properties(D, partbuf, len, true, cm, cmv, &mtot, &mstars, &mvir, &rvir, AM, &vrms,
                           &spin);

            enzo::format_to_buf(halo_name, "Halo{:08d}", parent);
            group_id = H5Gcreate(file_id, halo_name, 0);
            writeScalarAttribute(group_id, enzo::hdf5_mem_type<Eint>(), "NumberOfSubhalos", &nsubs);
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

            if (nsubs > 0) {
              hdims[0] = (hsize_t)nsubs;
              hdims[1] = 1;
              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Mass", enzo::hdf5_mem_type<Real>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)bufmsub);
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Size", enzo::hdf5_mem_type<Eint>(), dspace_id,
                                  H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)bufsublen);
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

              hdims[0] = (hsize_t)nsubs;
              hdims[1] = 1;
              dspace_id = H5Screate_simple(1, hdims, NULL);
              dset_id = H5Dcreate(group_id, "Subhalo Offset", enzo::hdf5_mem_type<Eint>(),
                                  dspace_id, H5P_DEFAULT);
              H5Dwrite(dset_id, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)fbufsuboffset);
              H5Sclose(dspace_id);
              H5Dclose(dset_id);

            }  // ENDIF nsubs>0

            hdims[0] = 3;
            hdims[1] = (hsize_t)len;
            dspace_id = H5Screate_simple(2, hdims, NULL);
            dset_id =
                H5Dcreate(group_id, "Particle Position", H5T_NATIVE_DOUBLE, dspace_id, H5P_DEFAULT);
            H5Dwrite(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
            H5Sclose(dspace_id);
            H5Dclose(dset_id);

            hdims[0] = (hsize_t)len;
            hdims[1] = 1;
            dspace_id = H5Screate_simple(1, hdims, NULL);
            dset_id = H5Dcreate(group_id, "Particle ID", enzo::hdf5_mem_type<PINT>(), dspace_id,
                                H5P_DEFAULT);
            H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     (void *)TempPINT);
            H5Sclose(dspace_id);
            H5Dclose(dset_id);

            H5Gclose(group_id);

            delete[] temp;
            delete[] TempPINT;

          }  // ENDIF output particle list

          start += D.GroupDatAll[gr - task].Len;

          if (nsubs > 0) {
            delete[] fbufsuboffset;
            delete[] bufsuboffset;
            delete[] bufsublen;
            delete[] bufmsub;
          }

          delete[] partbuf;

          D.NSubGroupsAll += nsubs;

#endif /* USE_MPI */

        }  // ENDELSE (task == 0)
      }  // ENDIF ROOT_PROCESSOR

      // other processors
      else {
#ifdef USE_MPI
        if (MyProcessorNumber == task) {
          MPI_Ssend(&nsubs, 1, enzo::mpi_type<Eint>(), 0, MyProcessorNumber, MPI_COMM_WORLD);
          if (nsubs) {
            MPI_Ssend(sublen, nsubs, enzo::mpi_type<Eint>(), 0, MyProcessorNumber, MPI_COMM_WORLD);
            MPI_Ssend(suboffset, nsubs, enzo::mpi_type<Eint>(), 0, MyProcessorNumber,
                      MPI_COMM_WORLD);
          }
          MPI_Ssend(Pbuf, enzo::mpi_count(D.GroupDatAll[gr - task].Len), mpi_fof_part.type, 0,
                    MyProcessorNumber, MPI_COMM_WORLD);
        }  // ENDIF proc == task

#endif /* USE_MPI */

      }  // ENDIF other processors
    }  // ENDFOR tasks

    for (task = 0; task < NumberOfProcessors && (gr - task) >= 0; task++)
      if (MyProcessorNumber == task) {
        delete[] Pbuf;
        delete[] fsuboffset;
        delete[] suboffset;
        delete[] sublen;
        delete[] msub;
      }

    gr -= task;

  }  // ENDFOR groups

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    fclose(fd);
    if (HaloFinderOutputParticleList)
      H5Fclose(file_id);

  }  // ENDIF ROOT_PROCESSOR

  if (debug)
    enzo::print(stdout, "FOF: Found {} subgroups.\n", D.NSubGroupsAll - D.NgroupsAll);
}

Eint do_subfind_in_group(FOFData &D, FOF_particle_data *pbuf, Eint grlen, Eint *sublen,
                         Eint *suboffset) {
  Eint *Len_bak, *Head_bak, *Tail_bak, *Next_bak;
  FOF_particle_data *P_bak;
  Eint i, j, oldhead, gr;
  Eint saved;
  PINT offset, count, id;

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

  if (D.NumInGroup >= 2 * D.DesLinkNgb && D.NumInGroup > D.DesDensityNgb) {
    ngb_treeallocate(D, D.NumInGroup, 2 * D.NumInGroup + 200);
    ngb_treebuild(D, D.NumInGroup);

    density(D); /* compute local densities */

    find_subgroups(D);

    ngb_treefree();
  }  // ENDIF
  else
    D.AnzNodes = 0;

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
    /* determine sizes and tags of subgroups */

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
