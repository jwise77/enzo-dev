/***********************************************************************
/
/  COMMUNICATION ROUTINE: MERGE STAR PARTICLE ON THE MAXIMUM LEVEL
/
/  written by: Peng Wang
/  date:       Januaray, 2009
/  modified1:
/
/  PURPOSE:
/    This routine merges star particles on the maximum level within the merging
/    radius.
/
/  DESCRIPTION:
/    All the particles are communicated to every processors. Every processor
/    do the same merger calculation and then delete and merge particle locally.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdio.h>
#include <map>
#include <string>
#include <math.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);
void ParticleMergeSmallToBig(ParticleEntry *List, const Eint &Size, const Real &MergeMass,
                             const FLOAT &MergeDistance, Eint *Flag, Eint &GroupSize);
void ParticleMergeSmallGroup(ParticleEntry *List, const Eint &Size, const Real &MergeMass,
                             const FLOAT &MergeDistance, Eint *Flag, Eint &GroupSize);
void MergeToNewList(ParticleEntry *List, const Eint &Size, Eint *Flag, const Eint &NewSize,
                    ParticleEntry *NewList);
Eint CheckMergeFlagList(ParticleEntry *List, const Eint &Size, Eint *Flag, const Eint &GroupSize,
                        const double &MassUnits);
Eint CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids);
Real ReturnCPUTime();
double ReturnWallTime();

#ifdef USE_MPI
static MPI_Datatype MPI_ParticleEntry;
#endif

Eint CommunicationMergeStarParticle(HierarchyEntry *Grids[], Eint NumberOfGrids) {
  //printf("CommunicationMergeStarParticle running......................\n");
#ifdef USE_MPI

  /* count particles on this processor */

  Eint i, dim, grid;
  std::int32_t ParticlesToSend = 0;

  for (grid = 0; grid < NumberOfGrids; grid++) {
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber)
      ParticlesToSend += Grids[grid]->GridData->ReturnNumberOfParticles();
  }

  /* collect particle information on this processor */

  ParticleEntry *SendList = NULL;

  if (ParticlesToSend > 0) {
    SendList = new ParticleEntry[ParticlesToSend];

    Eint c = 0;
    for (grid = 0; grid < NumberOfGrids; grid++) {
      if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        Eint np = Grids[grid]->GridData->ReturnParticleEntry(&SendList[c]);
        c += np;
      }
    }
  }

  //for (i = 0; i < count; i++)
  //printf("P(%" ISYM"): %" ISYM" %" GSYM" %" GSYM" %" GSYM" %" GSYM" \n", MyProcessorNumber,
  //     ParticlePartialList[i].Number,
  //     ParticlePartialList[i].Mass, ParticlePartialList[i].Position[0],
  //     ParticlePartialList[i].Velocity[0], ParticlePartialList[i].Attribute[0]);

  static Eint FirstTimeCalled = TRUE;

  /* define a MPI type for ParticleEntry */

  if (FirstTimeCalled) {
    MPI_Type_contiguous(sizeof(ParticleEntry), MPI_BYTE, &MPI_ParticleEntry);
    MPI_Type_commit(&MPI_ParticleEntry);
    FirstTimeCalled = FALSE;
  }

  /* communicate to get particle counts on every processory */

  std::int32_t *SendListCount = new std::int32_t[NumberOfProcessors];

  MPI_Allgather(&ParticlesToSend, 1, MPI_INT, SendListCount, 1, MPI_INT, MPI_COMM_WORLD);

  Eint NumberOfSharedParticles = 0;
  for (i = 0; i < NumberOfProcessors; i++)
    NumberOfSharedParticles += SendListCount[i];

  if (NumberOfSharedParticles == 0) {
    delete[] SendListCount;
    return SUCCESS;
  }

  /* calculate memory displacement */

  std::int32_t *SendListDisplacements = new std::int32_t[NumberOfProcessors];
  SendListDisplacements[0] = 0;
  for (i = 1; i < NumberOfProcessors; i++)
    SendListDisplacements[i] = SendListDisplacements[i - 1] + SendListCount[i - 1];

  /* gather all particles to every processors */

  ParticleEntry *SharedList = new ParticleEntry[NumberOfSharedParticles];

  MPI_Allgatherv(SendList, ParticlesToSend, MPI_ParticleEntry, SharedList, SendListCount,
                 SendListDisplacements, MPI_ParticleEntry, MPI_COMM_WORLD);

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
           1.0);

  if (UsePhysicalUnit)
    MassUnits = DensityUnits * pow(LengthUnits, 3) / SolarMass;

  /*
  if (debug) {
    for (i = 0; i < NumberOfSharedParticles; i++) {
      int found = 0;
      for (grid = 0; grid < NumberOfGrids; grid++)
	found += Grids[grid]->GridData->CheckGridBoundaries(SharedList[i].Position);
      if (!found) {
	float v = sqrt(pow(SharedList[i].Velocity[0],2) + pow(SharedList[i].Velocity[1],2) +
		       pow(SharedList[i].Velocity[2],2))*VelocityUnits/1e5;
	printf("Particle %" ISYM" is not in any grid!\n", SharedList[i].Number);
	printf("m=%" GSYM", v=%" GSYM", tc=%" GSYM", dm=%" GSYM"\n", SharedList[i].Mass*MassUnits,
	       v, SharedList[i].Attribute[0], SharedList[i].Attribute[2]);
	return FAIL;
      }
    }
  }
  */
  //  printf("\n CMSP: SinkMergeDistance = %" GSYM", SinkMergeMass = %" GSYM", MassUnits = %" GSYM"\n \n",
  //	 SinkMergeDistance, SinkMergeMass, MassUnits);

  Eint *MergeFlagList = new Eint[NumberOfSharedParticles];  // group ID of every merged particle
  for (i = 0; i < NumberOfSharedParticles; i++)
    MergeFlagList[i] = -1;  // default is not merged
  Eint NumberOfGroups = 0;

  /* first, merge small particles to big ones */
  //printf("Merge small particles to big ones \n");
  ParticleMergeSmallToBig(SharedList, NumberOfSharedParticles, SinkMergeMass / MassUnits,
                          SinkMergeDistance, MergeFlagList, NumberOfGroups);

  /* second, group small particles using FOF and merge */
  //printf("Merge small particles together \n");
  ParticleMergeSmallGroup(SharedList, NumberOfSharedParticles, SinkMergeMass / MassUnits,
                          SinkMergeDistance, MergeFlagList, NumberOfGroups);

  /* delete merged old particles */
  //printf("Delete old particles \n");
  for (grid = 0; grid < NumberOfGrids; grid++) {
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Grids[grid]->GridData->RemoveMergedParticles(SharedList, NumberOfSharedParticles,
                                                   MergeFlagList);
      Grids[grid]->GridData->CleanUpMovedParticles();
    }
  }

  /* create a list of merged new particles */

  ParticleEntry *NewList = new ParticleEntry[NumberOfGroups];
  MergeToNewList(SharedList, NumberOfSharedParticles, MergeFlagList, NumberOfGroups, NewList);

  /* add new merged particles to the grids */

  Eint *PartialAdded = new Eint[NumberOfGroups];  // flag whether a group is merged
  Eint *TotalAdded = new Eint[NumberOfGroups];
  for (i = 0; i < NumberOfGroups; i++)
    PartialAdded[i] = 0;

  /* Adjust for periodic boundary conditions */

  Real DomainWidth[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
  for (i = 0; i < NumberOfGroups; i++)
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      if (NewList[i].Position[dim] < DomainLeftEdge[dim])
        NewList[i].Position[dim] += DomainWidth[dim];
      else if (NewList[i].Position[dim] > DomainRightEdge[dim])
        NewList[i].Position[dim] -= DomainWidth[dim];
    }

  for (grid = 0; grid < NumberOfGrids; grid++)
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber)
      Grids[grid]->GridData->AddParticlesFromList(NewList, NumberOfGroups, PartialAdded);

  /* communicate to check whether all the particles are added */

  MPI_Allreduce(PartialAdded, TotalAdded, NumberOfGroups, enzo::mpi_type<Eint>(), MPI_SUM,
                MPI_COMM_WORLD);

  Eint total = 0;
  for (i = 0; i < NumberOfGroups; i++)
    total += TotalAdded[i];

  Eint Rank, closest, Dims[MAX_DIMENSION];
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];
  bool found;
  Real r2, r2min, dx[MAX_DIMENSION];
  if (total != NumberOfGroups) {
    if (debug)
      enzo::print("CommunicationMergeParticle: total {} != NumberOfGroups {}\n", total,
                  NumberOfGroups);
    for (i = 0; i < NumberOfGroups; i++) {
      if (!TotalAdded[i]) {
        Real v = sqrt(pow(NewList[i].Velocity[0], 2) + pow(NewList[i].Velocity[1], 2) +
                      pow(NewList[i].Velocity[2], 2));
        if (debug) {
          enzo::print("Group {} failed to be added.\n", NewList[i].Number);
          enzo::print("m={:g}, x=({}, {}, {}), v={:g}\n", NewList[i].Mass * MassUnits,
                      enzo::full_prec(NewList[i].Position[0]),
                      enzo::full_prec(NewList[i].Position[1]),
                      enzo::full_prec(NewList[i].Position[2]), v * VelocityUnits / 1e5);
        }
        found = false;
        for (grid = 0; grid < NumberOfGrids; grid++)
          found |= Grids[grid]->GridData->CheckGridBoundaries(NewList[i].Position);
        if (!found) {
          if (debug)
            enzo::print(
                "Inserting merged particle into nearest grid.  RebuildHierarchy will place "
                "it\ninto the correct grid in the next call.\n");
          closest = 0;
          r2min = huge_number;
          for (grid = 0; grid < NumberOfGrids; grid++) {
            Grids[grid]->GridData->ReturnGridInfo(&Rank, Dims, Left, Right);
            r2 = 0;
            for (dim = 0; dim < MAX_DIMENSION; dim++) {
              dx[dim] = 0.5 * (Left[dim] + Right[dim]) - NewList[i].Position[dim];
              r2 += dx[dim] * dx[dim];
            }
            if (r2 < r2min) {
              r2min = r2;
              closest = grid;
            }
          }  // ENDFOR grids
          if (debug) {
            Grids[closest]->GridData->ReturnGridInfo(&Rank, Dims, Left, Right);
            enzo::print(
                "Adding particle to grid {}\nleft edge  = {} {} {}\nright edge = {} {} {}\n",
                closest, enzo::full_prec(Left[0]), enzo::full_prec(Left[1]),
                enzo::full_prec(Left[2]), enzo::full_prec(Right[0]), enzo::full_prec(Right[1]),
                enzo::full_prec(Right[2]));
          }
          Grids[closest]->GridData->AddOneParticleFromList(NewList, i);
        }  // ENDIF !found

        /* if this is a small problem, ignore it */
        //	  if (NewList[i].Mass*MassUnits > 0.1) {
        //	    CheckMergeFlagList(SharedList, NumberOfSharedParticles, MergeFlagList, NumberOfGroups, MassUnits);
        //	    return FAIL;
        //	  }
      }  // ENDIF !TotalAdded

      //CheckMergeFlagList(SharedList, NumberOfSharedParticles, MergeFlagList, NumberOfGroups, MassUnits);
    }
  }

  CommunicationSyncNumberOfParticles(Grids, NumberOfGrids);

  delete[] PartialAdded;
  delete[] TotalAdded;
  delete[] SendList;
  delete[] SendListCount;
  delete[] SendListDisplacements;
  delete[] SharedList;
  delete[] MergeFlagList;
  delete[] NewList;

  //  PerformanceTimers[34] += ReturnWallTime() - time1;
#endif /* MPI */

  return SUCCESS;
}

Eint CheckMergeFlagList(ParticleEntry *List, const Eint &Size, Eint *Flag, const Eint &GroupSize,
                        const double &MassUnits) {
  Eint i, group;
  for (group = 0; group < GroupSize; group++) {
    enzo::print("group {} ", group);
    for (i = 0; i < Size; i++) {
      if (Flag[i] == group)
        enzo::print("{:g} ", List[i].Mass * MassUnits);
    }
    enzo::print("\n");
  }

  return 1;
}
