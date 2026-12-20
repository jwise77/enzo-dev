#ifndef INITS_PARAMETERS_H_
#define INITS_PARAMETERS_H_

/***********************************************************************
/
/  STRUCTURE FOR PARAMETERS
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

struct parmstruct {
  /* Size parameters */

  Eint Rank;
  Eint GridDims[3];
  Eint ParticleDims[3];
  Eint MaxDims[3];
  Eint NewCenter[3];
  Eint StartIndex[3];
  Eint GridRefinement;
  Eint ParticleRefinement;

  /* Temporary parameters (used to set other parameters, in
     ReadParameterFile and then not used after). */

  FLOAT NewCenterFloat[3];
  Eint StartIndexInNewCenterTopGridSystem[3];
  Eint EndIndexInNewCenterTopGridSystem[3];
  Eint TopGridStart[3];
  Eint TopGridEnd[3];
  Eint RootGridDims[3];

  /* Parameters used to automatically generate hierarchy. */

  FLOAT RefineRegionLeftEdge[3];
  FLOAT RefineRegionRightEdge[3];
  Eint RefineBy;
  Eint MaximumInitialRefinementLevel;
  Eint AutomaticSubgridBuffer;

  /* Boolean flags. */

  Eint InitializeParticles;
  Eint InitializeGrids;
  Eint RandomNumberGenerator;

  /* Names. */

  char *ParticlePositionName;
  char *ParticleVelocityName;
  char *ParticleMassName;
  char *ParticleTypeName;
  char *GridDensityName;
  char *GridVelocityName;

  /* Power spectrum. */

  Eint WaveNumberCutoff;
};

#endif  // INITS_PARAMETERS_H_
