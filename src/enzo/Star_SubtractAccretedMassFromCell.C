/***********************************************************************
/
/  SUBTRACT ACCRETED MASS FROM CELLS
/
/  written by: Ji-hoon Kim
/  date:       September, 2009
/  modified1: 
/
/  PURPOSE: This routine subtracts the accreted gas mass out of the grid
/           for Star particle type BlackHole..
/           Note that accretion_rate is calculted in Star_CalculateMassAccretion.C
/           but DeltaMass is calculated in Star_Accrete.C.
/           At the moment, this method is used only for BlackHole;
/           for MBH, the job is done in Grid_SubtractAccretedMassFromSphere.C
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
#include "Star.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"
#include "EnzoEOS.h"

Eint Star::SubtractAccretedMassFromCell(void) {
  /* Check if the star type is correct */

  if ((this->type != BlackHole) || (this->CurrentGrid == NULL))
    return SUCCESS;

  CurrentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  Eint dim, igrid[MAX_DIMENSION], index;
  FLOAT time = CurrentGrid->Time;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time);

  /* Find fields: density, total energy, velocity1-3, and MHD fields. */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  Eint B1Num = -1, B2Num = -1, B3Num = -1;
  if (CurrentGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                              B1Num, B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Find Multi-species fields. */

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (MultiSpecies)
    if (CurrentGrid->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum,
                                           H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  /* Find Metallicity or SNColour field and set flag. */

  Eint SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
      MetalIINum;

  if (CurrentGrid->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                        Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  /* Now let's start working! */

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    igrid[dim] = (Eint)((pos[dim] - CurrentGrid->GridLeftEdge[dim]) / CurrentGrid->CellWidth[0][0]);
  }

  index = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] + igrid[1] +
           CurrentGrid->GridStartIndex[1]) *
              CurrentGrid->GridDimension[0] +
          igrid[0] + CurrentGrid->GridStartIndex[0];

  Real MassConversion = (Real)(pow(LengthUnits * CurrentGrid->CellWidth[0][0], 3.0) *
                               double(DensityUnits) / enzo::phys::SolarMass);
  Real ugrid, vgrid, wgrid, denssink, usink, vsink, wsink, drho;
  double OldDensity, NewDensity, factor;

  /* Subtract accreted mass from the grids, and calculate new densities */

  OldDensity = CurrentGrid->BaryonField[DensNum][index];
  NewDensity = OldDensity - this->DeltaMass / MassConversion;
  factor = NewDensity / OldDensity;

  denssink = (Real(this->Mass) - this->DeltaMass) / MassConversion;  //check below
  usink = this->vel[0];
  vsink = this->vel[1];
  wsink = this->vel[2];
  ugrid = CurrentGrid->BaryonField[Vel1Num][index];
  vgrid = CurrentGrid->BaryonField[Vel2Num][index];
  wgrid = CurrentGrid->BaryonField[Vel3Num][index];
  drho = this->DeltaMass / MassConversion;

  /* Modify density and velocity fields, for both the particle and the grid */

  //this->Mass += this->DeltaMass; //this is already done in Star_Accrete.C
  this->vel[0] = (denssink * usink + drho * ugrid) / (denssink + drho);
  this->vel[1] = (denssink * vsink + drho * vgrid) / (denssink + drho);
  this->vel[2] = (denssink * wsink + drho * wgrid) / (denssink + drho);

  CurrentGrid->BaryonField[DensNum][index] *= factor;
  //CurrentGrid->BaryonField[Vel1Num][index] = (densgrid*ugrid - drho*ugrid) / (densgrid - drho);
  //                                         = ugrid;  //velocity of the grids will be unchanged!
  if (enzo::eos::is_mhd_active() && !enzo::eos::is_zeus_hydro() && B1Num >= 0 && B2Num >= 0 &&
      B3Num >= 0 && TENum >= 0) {
    const Real bx = CurrentGrid->BaryonField[B1Num][index];
    const Real by = CurrentGrid->BaryonField[B2Num][index];
    const Real bz = CurrentGrid->BaryonField[B3Num][index];
    const Real ge_val =
        (DualEnergyFormalism && GENum >= 0) ? CurrentGrid->BaryonField[GENum][index] : Real(0);
    const Real eint = enzo::eos::extract_internal_energy(
        CurrentGrid->BaryonField[TENum][index], ge_val, static_cast<Real>(OldDensity), ugrid, vgrid,
        wgrid, bx, by, bz, DualEnergyFormalism != 0, true, false);
    CurrentGrid->BaryonField[TENum][index] =
        enzo::eos::compose_total_energy(eint, CurrentGrid->BaryonField[DensNum][index], ugrid,
                                        vgrid, wgrid, bx, by, bz, true, false);
  }

  //  fprintf(stdout, "star::SubtractAccretedMass[%" ISYM "]:  DeltaMass = %e, OldDensity =%e, NewDensity =%e, factor =%e\n",
  //	  this->Identifier, this->DeltaMass, OldDensity, NewDensity, factor);
  //  fprintf(stdout, "star::SubtractAccretedMass[%" ISYM "]:  vel_p[1] = %g -> %g\n",
  //	  this->Identifier, vsink, vel[1]);

  /* Update species and colour fields */

  if (MultiSpecies) {
    CurrentGrid->BaryonField[DeNum][index] *= factor;
    CurrentGrid->BaryonField[HINum][index] *= factor;
    CurrentGrid->BaryonField[HIINum][index] *= factor;
    CurrentGrid->BaryonField[HeINum][index] *= factor;
    CurrentGrid->BaryonField[HeIINum][index] *= factor;
    CurrentGrid->BaryonField[HeIIINum][index] *= factor;
  }
  if (MultiSpecies > 1) {
    CurrentGrid->BaryonField[HMNum][index] *= factor;
    CurrentGrid->BaryonField[H2INum][index] *= factor;
    CurrentGrid->BaryonField[H2IINum][index] *= factor;
  }
  if (MultiSpecies > 2) {
    CurrentGrid->BaryonField[DINum][index] *= factor;
    CurrentGrid->BaryonField[DIINum][index] *= factor;
    CurrentGrid->BaryonField[HDINum][index] *= factor;
  }

  if (MetalNum >= 0)
    CurrentGrid->BaryonField[MetalNum][index] *= factor;
  if (MetalIaNum >= 0)
    CurrentGrid->BaryonField[MetalIaNum][index] *= factor;
  if (SNColourNum >= 0)
    CurrentGrid->BaryonField[SNColourNum][index] *= factor;
  if (MBHColourNum >= 0)
    CurrentGrid->BaryonField[MBHColourNum][index] *= factor;

  return SUCCESS;
}
