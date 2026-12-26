/***********************************************************************
/
/  ADD H2 DISSOCIATION EMISSION FROM STAR PARTICLES FROM A TREE
/
/  written by: John Wise
/  date:       March, 2011
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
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
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "phys_constants.h"

#define MIN_OPENING_ANGLE 0.2  // 0.2 = arctan(11.3 deg)

Real CalculateLWFromTree(const FLOAT pos[], const Real angle, const SuperSourceEntry *Leaf,
                         const Real min_radius, Real result0);
int FindSuperSourceByPosition(FLOAT *pos, SuperSourceEntry **result, int DEBUG);

// Overwrites kdissH2I [TimeUnits^-1] on active cells by traversing SourceClusteringTree via
// CalculateLWFromTree with a 10 pc softening radius in code length, sigmaH2I_LW scaled by
// TimeUnits / LengthUnits^2, and opening angle MIN_OPENING_ANGLE *
// RadiativeTransferPhotonMergeRadius. Units are evaluated at PhotonTime. Host-only method
// requiring kBaryons kReadWrite on the owning processor; no-op when tree is null.
int grid::AddH2DissociationFromTree(void) {
  int i, j, k, index;
  FLOAT pos[MAX_DIMENSION];
  double H2Luminosity, H2ISigma = sigmaH2I_LW;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* Exit if there are no sources */

  if (SourceClusteringTree == NULL)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  this->DebugCheck((char *)"Grid_AddH2Dissociation");

  /* Get photo-ionization fields */

  int kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  int gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* If using cosmology, get units. */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  // Absorb the unit conversions into the cross-section
  H2ISigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);

  // Dilution factor (prevent breaking in the rate solver near the star)
  Real dilutionRadius = 10.0 * pc_cm / (double)LengthUnits;
  Real dilRadius2 = dilutionRadius * dilutionRadius;

  // Convert from #/s to RT units
  const double len_u = static_cast<double>(LengthUnits);
  double LConv = static_cast<double>(TimeUnits) / (len_u * len_u * len_u);
  double LConv_inv = 1.0 / LConv;

  /* Find sources in the tree that contribute to the cells */

  SuperSourceEntry *Leaf;
  Real factor = LConv_inv * H2ISigma / (4.0 * pi);
  Real angle;

  Leaf = SourceClusteringTree;

  // We want to use the source separation instead of the merging
  // radius.  The leaves store the merging radius (ClusteringRadius),
  // so we multiply the angle by merge radius.
  angle = MIN_OPENING_ANGLE * RadiativeTransferPhotonMergeRadius;

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    pos[2] = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      pos[1] = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        pos[0] = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

        /* Find the leaves that have an opening angle smaller than
     the specified minimum and only include those in the
     calculation */

        H2Luminosity = CalculateLWFromTree(pos, angle, Leaf, dilRadius2, 0);
        BaryonField[kdissH2INum][index] = H2Luminosity * factor;

      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k

  return SUCCESS;
}
