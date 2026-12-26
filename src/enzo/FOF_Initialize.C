/***********************************************************************
/
/  INLINE HALO FINDER HELPER FUNCTION :: INITIALIZATION
/
/  written by: John Wise
/  date:       June, 2009
/
/  PURPOSE:    Moves particle data from enzo's memory to the halo 
/              finder's memory.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

#include "FOF_allvars.h"
#include "FOF_nrutil.h"
#include "FOF_proto.h"

/************************************************************************/

int SysMkdir(const char *startDir, const char *directory);

/************************************************************************/

// Prepares inline P-GroupFinder (Friends-of-Friends) halo-finder state and redistributes
// Enzo particles into processor-local X-slabs in FOFData &D.
//
// Governing Units & Decomposition:
//   Converts box size to kpc (comoving 1e3 * ComovingBoxSize / HubbleConstantNow when
//   ComovingCoordinates is set, or LengthUnits / kpc_cm), expansion time to a / (1 + z0),
//   critical density D.RhoCritical0 to Msun / kpc^3, and MassUnits in double precision to
//   prevent float overflow. Linking length D.SearchRadius and softening D.Epsilon scale
//   by RefineBy^(-FinestStaticLevel); when SmoothData is true, shadow widths per particle
//   adapt to enclosing static refinement regions. Output array D.P is 1-indexed (D.P + 1).
//
// Algorithm Steps:
//   Step 1: Create FOF output directory on root and convert Enzo/cosmology units.
//   Step 2: Count global particles, set linking length/softening, and static cell widths.
//   Step 3: Move local particles across all AMR levels into Plocal (zeroing grid counts).
//   Step 4: Count slab and periodic shadow populations, sort Plocal by slab, alloc D.P.
//   Step 5: Exchange slab counts and redistribute particles via MPI_Alltoallv.
//
// Residency & Invariants:
//   Collective across MPI_COMM_WORLD; in serial, Plocal is copied directly to D.P + 1
//   with zero shadows. MoveParticlesFOF(..., COPY_OUT) temporarily clears grid counts.
void FOF_Initialize(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FOFData &D,
                    bool SmoothData) {
  // Step 1: Create FOF output directory on root and convert Enzo/cosmology units.

  char FOF_dir[MAX_LINE_LENGTH];

  if (MyProcessorNumber == ROOT_PROCESSOR && !SmoothData) {
    enzo::copy_str(FOF_dir, MetaData->GlobalDir);
    enzo::append_str(FOF_dir, "/FOF");
    if (access(FOF_dir, F_OK) == -1)
      SysMkdir("", FOF_dir);
  }

  /* Get enzo units */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;
  double MassUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           MetaData->Time);

  // Time = a = 1/(1+z).  In enzo, the scale factor is in units of (1+z0).
  FLOAT a = 1, dadt;
  if (ComovingCoordinates) {
    // Mpc/h -> kpc
    D.BoxSize = 1e3 * ComovingBoxSize / HubbleConstantNow;

    CosmologyComputeExpansionFactor(MetaData->Time, &a, &dadt);
    D.Time = a / (1 + InitialRedshift);
  } else {
    D.BoxSize = LengthUnits / kpc_cm;
    D.Time = 1.0;
  }

  // Critical density in units of Msun / kpc^3
  D.RhoCritical0 = 1.4775867e31 * ((3.0 * enzo::pow(100 * HubbleConstantNow / 3.086e19, 2)) /
                                   (8.0 * pi * GRAVITY));
  //D.RhoCritical /= pow(D.Time, 3);

  // Sometimes MassUnits is infinite (in cgs) when using single
  // precision, so calculate it in double precision.

  const std::int64_t TopGridDims3 = static_cast<std::int64_t>(MetaData->TopGridDims[0]) *
                                    static_cast<std::int64_t>(MetaData->TopGridDims[1]) *
                                    static_cast<std::int64_t>(MetaData->TopGridDims[2]);

  MassUnits = (double)DensityUnits * pow(LengthUnits, 3.0) / TopGridDims3;

  // Copy other cosmology parameters
  D.Omega = OmegaMatterNow;
  D.OmegaLambda = OmegaLambdaNow;

  // Step 2: Count global particles, set linking length/softening, and static cell widths.
  // Be careful to account for nested static refinement regions.

  Real StaticRegionCellWidth[MAX_STATIC_REGIONS + 1];
  int i, level, FinestStaticLevel = 0;
  LevelHierarchyEntry *Temp;

  D.NumPart = 0;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      D.NumPart += Temp->GridData->ReturnNumberOfParticles();

  // Search for the finest nested static grid
  for (i = 0; i < MAX_STATIC_REGIONS; i++)
    FinestStaticLevel = enzo::max(StaticRefineRegionLevel[i] + 1, FinestStaticLevel);

  D.SearchRadius =
      D.LinkLength * D.BoxSize / pow(TopGridDims3, 1.0 / 3) / pow(RefineBy, FinestStaticLevel);

  // softening length for potential computation
  D.Epsilon = 0.05 * D.BoxSize / pow(TopGridDims3, 1.0 / 3) / pow(RefineBy, FinestStaticLevel);

  // Pre-compute cell widths for each static region (for adaptive smoothing)
  StaticRegionCellWidth[0] = D.BoxSize / MetaData->TopGridDims[0];
  for (i = 0; i < MAX_STATIC_REGIONS; i++) {
    if (StaticRefineRegionRightEdge[i][0] > 0)
      StaticRegionCellWidth[i + 1] =
          D.BoxSize / MetaData->TopGridDims[0] / pow(RefineBy, StaticRefineRegionLevel[i] + 1);
    else
      StaticRegionCellWidth[i + 1] = 0;
  }

  if (debug && !SmoothData) {
    enzo::print(stdout, "Inline halo finder starting...\n");
    enzo::print(stdout, "FOF: Comoving linking length: {:g} kpc\n", D.SearchRadius);
  }

  // Step 3: Move local particles across all AMR levels into Plocal (zeroing grid counts).

  bool inside;
  int dim, j, proc, slab, region;
  int Index, NumberOfLocalParticles, ptype_size;
  double sr;
  FOF_particle_data *Plocal;
  PINT *Nslab_local, *NtoLeft_local, *NtoRight_local;
  int *MPI_Nslab_local, *MPI_Nslab_recv, *MPI_disp_local, *MPI_disp_recv;

  ptype_size = sizeof(FOF_particle_data);

  // Count local particles
  NumberOfLocalParticles = 0;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
        NumberOfLocalParticles += Temp->GridData->ReturnNumberOfParticles();

  // Allocate memory
  Plocal = new FOF_particle_data[NumberOfLocalParticles];

  // Move particles
  Index = 0;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->MoveParticlesFOF(level, Plocal, Index, D, VelocityUnits, MassUnits, COPY_OUT);
      Temp->GridData->SetNumberOfParticles(0);
    }

  // Step 4: Count slab and periodic shadow populations, sort Plocal by slab, alloc D.P.

  D.Nslab = new PINT[NumberOfProcessors];
  D.NtoLeft = new PINT[NumberOfProcessors];
  D.NtoRight = new PINT[NumberOfProcessors];
  D.Nshadow = new PINT[NumberOfProcessors];
  D.Noffset = new PINT[NumberOfProcessors];

  if (NumberOfProcessors == 1) {
    D.Nlocal = NumberOfLocalParticles;
    D.Nslab[0] = NumberOfLocalParticles;
    D.NtoLeft[0] = 0;
    D.NtoRight[0] = 0;
    D.Nshadow[0] = 0;
    D.Noffset[0] = 0;

    allocate_memory(D);
    memcpy(D.P + 1, Plocal, sizeof(FOF_particle_data) * NumberOfLocalParticles);
    delete[] Plocal;

  }  // ENDIF serial

  else {
    Nslab_local = new PINT[NumberOfProcessors];
    NtoLeft_local = new PINT[NumberOfProcessors];
    NtoRight_local = new PINT[NumberOfProcessors];

    for (proc = 0; proc < NumberOfProcessors; proc++) {
      Nslab_local[proc] = 0;
      NtoLeft_local[proc] = 0;
      NtoRight_local[proc] = 0;
      D.Nslab[proc] = 0;
      D.NtoLeft[proc] = 0;
      D.NtoRight[proc] = 0;
      D.Nshadow[proc] = 0;
      D.Noffset[proc] = 0;
    }

    for (i = 0; i < NumberOfLocalParticles; i++) {
      slab = enzo::min(enzo::max(Plocal[i].slab, int(0)), NumberOfProcessors - 1);
      Plocal[i].slab = slab;
      Nslab_local[slab]++;

      /* If we're smoothing the data, have a varying search radius,
	 depending on which static grid the particle is in. */

      if (SmoothData) {
        sr = D.LinkLength * StaticRegionCellWidth[0];
        for (region = MAX_STATIC_REGIONS - 1; region >= 0; region--) {
          if (StaticRefineRegionLevel[region] < 0)
            continue;
          inside = true;
          for (dim = 0; dim < 3; dim++) {
            inside &= Plocal[i].Pos[dim] >= StaticRefineRegionLeftEdge[region][dim] &&
                      Plocal[i].Pos[dim] <= StaticRefineRegionRightEdge[region][dim];
            if (!inside)
              break;
          }  // ENDFOR dim

          if (inside) {
            sr = D.LinkLength * StaticRegionCellWidth[region + 1];
            break;
          }

        }  // ENDFOR region

      }  // ENDIF SmoothData
      else
        sr = D.SearchRadius;

      // Left and right "shadows"
      if (Plocal[i].Pos[0] < (slab * (D.BoxSize / NumberOfProcessors) + sr))
        NtoLeft_local[slab]++;

      if (Plocal[i].Pos[0] > ((slab + 1) * (D.BoxSize / NumberOfProcessors) - sr))
        NtoRight_local[slab]++;

    }  // ENDFOR particles

#ifdef USE_MPI
    // Get counts over all processors
    MPI_Allreduce(Nslab_local, D.Nslab, NumberOfProcessors, enzo::mpi_type<PINT>(), MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(NtoLeft_local, D.NtoLeft, NumberOfProcessors, enzo::mpi_type<PINT>(), MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(NtoRight_local, D.NtoRight, NumberOfProcessors, enzo::mpi_type<PINT>(), MPI_SUM,
                  MPI_COMM_WORLD);
#endif

    for (proc = 0; proc < NumberOfProcessors; proc++) {
      if (proc < NumberOfProcessors - 1)
        D.Nshadow[proc] += D.NtoLeft[proc + 1];
      else
        D.Nshadow[proc] += D.NtoLeft[0];

      if (proc > 0)
        D.Nshadow[proc] += D.NtoRight[proc - 1];
      else
        D.Nshadow[proc] += D.NtoRight[NumberOfProcessors - 1];

    }  // ENDFOR processors

    for (proc = 0; proc < NumberOfProcessors; proc++)
      for (j = 0, D.Noffset[proc] = 0; j < proc; j++)
        D.Noffset[proc] += D.Nslab[j];

    /* Now we need to sort the local particles by slab, so we can send
       them to their correct processor (==slab) */

    qsort(Plocal, NumberOfLocalParticles, ptype_size, compare_slab);

    // Step 5: Exchange slab counts and redistribute particles via MPI_Alltoallv.

    int TotalLocal, TotalRecv;
    PINT *disp_local, *disp_recv, *Nslab_recv;

    disp_local = new PINT[NumberOfProcessors];
    disp_recv = new PINT[NumberOfProcessors];
    Nslab_recv = new PINT[NumberOfProcessors];

    MPI_disp_local = new int[NumberOfProcessors];
    MPI_disp_recv = new int[NumberOfProcessors];
    MPI_Nslab_local = new int[NumberOfProcessors];
    MPI_Nslab_recv = new int[NumberOfProcessors];

    allocate_memory(D);
    TotalLocal = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++) {
      disp_local[proc] = TotalLocal;
      TotalLocal += Nslab_local[proc];
    }

    // First gather the number of local particles on each processor
#ifdef USE_MPI
    MPI_Alltoall(Nslab_local, 1, enzo::mpi_type<PINT>(), Nslab_recv, 1, enzo::mpi_type<PINT>(),
                 MPI_COMM_WORLD);
#endif

    TotalRecv = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++) {
      disp_recv[proc] = TotalRecv;
      TotalRecv += Nslab_recv[proc];
    }
    D.Nlocal = TotalRecv;

#ifdef USE_MPI
    for (proc = 0; proc < NumberOfProcessors; proc++) {
      MPI_Nslab_local[proc] = enzo::mpi_count(Nslab_local[proc]);
      MPI_Nslab_recv[proc] = enzo::mpi_count(Nslab_recv[proc]);
      MPI_disp_local[proc] = enzo::mpi_count(disp_local[proc]);
      MPI_disp_recv[proc] = enzo::mpi_count(disp_recv[proc]);
    }

    // Now we can do the big collective call
    {
      FOFScopedMpiType mpi_fof_part(static_cast<int>(ptype_size));
      MPI_Alltoallv(Plocal, MPI_Nslab_local, MPI_disp_local, mpi_fof_part.type, D.P + 1,
                    MPI_Nslab_recv, MPI_disp_recv, mpi_fof_part.type, MPI_COMM_WORLD);
    }
#endif

    delete[] Plocal;
    delete[] Nslab_local;
    delete[] NtoLeft_local;
    delete[] NtoRight_local;
    delete[] Nslab_recv;
    delete[] disp_local;
    delete[] disp_recv;
    delete[] MPI_disp_local;
    delete[] MPI_disp_recv;
    delete[] MPI_Nslab_local;
    delete[] MPI_Nslab_recv;

  }  // ENDELSE multi-processor
}
