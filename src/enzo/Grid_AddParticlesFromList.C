/***********************************************************************
/
/  GRID CLASS (ADD PARTICLES BELONGING TO THIS GRID FROM A LIST)
/
/  written by: Peng Wang
/  date:       January, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::AddParticlesFromList(ParticleEntry *List, const Eint &Size,
                                Eint *AddedNewParticleNumber) {
  /* Return if this doesn't involve us. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  //AddedNewParticleNumber = 0;
  if (Size < 1)
    return SUCCESS;

  /* Count the number of unmoved particles. */

  Eint *NewIndex = new Eint[Size];
  //printf("Grid: x: %g %g y: %g %g z: %g %g\n", GridLeftEdge[0], GridRightEdge[0],
  // GridLeftEdge[1],GridRightEdge[1],
  // GridLeftEdge[2],GridRightEdge[2]);
  Eint Count = 0;
  for (Eint i = 0; i < Size; i++) {
    //printf("%" ISYM ": %g %g %g\n", List[i].Number, List[i].Position[0], List[i].Position[1], List[i].Position[2]);
    if (List[i].Position[0] > GridLeftEdge[0] && List[i].Position[0] < GridRightEdge[0] &&
        List[i].Position[1] > GridLeftEdge[1] && List[i].Position[1] < GridRightEdge[1] &&
        List[i].Position[2] > GridLeftEdge[2] && List[i].Position[2] < GridRightEdge[2]) {
      NewIndex[Count++] = i;
      AddedNewParticleNumber[i] = 1;
    }
  }

  if (!Count) {
    delete[] NewIndex;
    return SUCCESS;
  }

  if (NumberOfParticles > 0) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }

  NumberOfParticles += Count;

  /* Copy the old and new ones to a new list and
     get rid of the old one. */

  PINT *Number;
  Eint *Type;
  FLOAT *Position[MAX_DIMENSION];
  Real *Velocity[MAX_DIMENSION];
  Real *Mass;
  Real *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  Number = new PINT[NumberOfParticles];
  Type = new Eint[NumberOfParticles];
  Mass = new Real[NumberOfParticles];
  for (Eint dim = 0; dim < GridRank; dim++) {
    Position[dim] = new FLOAT[NumberOfParticles];
    Velocity[dim] = new Real[NumberOfParticles];
  }
  for (Eint i = 0; i < NumberOfParticleAttributes; i++)
    Attribute[i] = new Real[NumberOfParticles];

  /* copy old particles to their new home. */

  for (Eint i = 0; i < NumberOfParticles - Count; i++) {
    Mass[i] = ParticleMass[i];
    Number[i] = ParticleNumber[i];
    Type[i] = ParticleType[i];
    for (Eint dim = 0; dim < GridRank; dim++) {
      Position[dim][i] = ParticlePosition[dim][i];
      Velocity[dim][i] = ParticleVelocity[dim][i];
    }
    for (Eint n = 0; n < NumberOfParticleAttributes; n++)
      Attribute[n][i] = ParticleAttribute[n][i];
  }

  /* append new particles */

  for (Eint i = NumberOfParticles - Count, j = 0; i < NumberOfParticles; i++, j++) {
    Mass[i] = List[NewIndex[j]].Mass / pow(CellWidth[0][0], 3);
    Number[i] = List[NewIndex[j]].Number;
    Type[i] = List[NewIndex[j]].Type;
    for (Eint dim = 0; dim < GridRank; dim++) {
      Position[dim][i] = List[NewIndex[j]].Position[dim];
      Velocity[dim][i] = List[NewIndex[j]].Velocity[dim];
    }
    for (Eint n = 0; n < NumberOfParticleAttributes; n++)
      Attribute[n][i] = List[NewIndex[j]].Attribute[n];
  }

  /* Delete FromGrid's particles (now copied). */

  this->DeleteParticles();

  /* Copy new pointers into their correct position. */

  this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);

  delete[] NewIndex;

  return SUCCESS;
}

/************************************************************************/

Eint grid::CheckGridBoundaries(FLOAT *Position) {
  //printf("x: %g %g y: %g %g z: %g %g\n", GridLeftEdge[0], GridRightEdge[0],
  // GridLeftEdge[1],GridRightEdge[1],
  // GridLeftEdge[2],GridRightEdge[2]);

  if (Position[0] >= GridLeftEdge[0] && Position[0] <= GridRightEdge[0] &&
      Position[1] >= GridLeftEdge[1] && Position[1] <= GridRightEdge[1] &&
      Position[2] >= GridLeftEdge[2] && Position[2] <= GridRightEdge[2])
    return 1;

  return 0;
}
