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

/* Purpose: Subtract accreted gas mass (this->DeltaMass, in Msun, computed in Star::Accrete) from
   the host grid cell containing a BlackHole star particle. MBH particles use multi-cell sphere
   subtraction in Grid_SubtractAccretedMassFromSphere.C instead.

   Physics & Conservation: Converts DeltaMass to code density via MassConversion =
   LengthUnits^3 * CellVolume * DensityUnits / SolarMass and floors post-accretion density at
   tiny_number. Particle velocity is updated to conserve total linear momentum while keeping cell
   velocity fixed. Under non-ZEUS MHD, internal energy is extracted and recomposed at constant
   magnetic field (bx, by, bz) so 0.5*B^2 is not scaled down with density.

   Algorithm Steps:
   - Step 1: Validate BlackHole type and grid ownership, sync host baryons, and look up fields.
   - Step 2: Locate the host cell index and compute MassConversion (Msun per code density unit).
   - Step 3: Clamp drained density, update particle velocity, and rescale density and MHD TENum.
   - Step 4: Rescale multispecies and metal/colour fields by factor = NewDensity / OldDensity.

   Residency & Invariants: Host-only; runs solely on the rank owning CurrentGrid and acquires
   read-write host access to baryon fields via RequireOnHost. */
int Star::SubtractAccretedMassFromCell(void) {
  // Step 1: Verify BlackHole particle on local grid and bring baryon fields to host.

  if ((this->type != BlackHole) || (this->CurrentGrid == NULL) ||
      (MyProcessorNumber != CurrentGrid->ReturnProcessorNumber()))
    return SUCCESS;

  CurrentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  int dim, igrid[MAX_DIMENSION], index;
  FLOAT time = CurrentGrid->Time;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time);

  /* Find fields: density, total energy, velocity1-3, and MHD fields. */

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  int B1Num = -1, B2Num = -1, B3Num = -1;
  if (CurrentGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                              B1Num, B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Find Multi-species fields. */

  int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (MultiSpecies)
    if (CurrentGrid->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum,
                                           H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  /* Find Metallicity or SNColour field and set flag. */

  int SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
      MetalIINum;

  if (CurrentGrid->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                        Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  // Step 2: Map particle position to clamped active cell index and compute MassConversion.

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    if (dim < CurrentGrid->GridRank) {
      igrid[dim] =
          (int)((pos[dim] - CurrentGrid->GridLeftEdge[dim]) / CurrentGrid->CellWidth[dim][0]);
      const int max_act = CurrentGrid->GridEndIndex[dim] - CurrentGrid->GridStartIndex[dim];
      igrid[dim] = enzo::max(int(0), enzo::min(max_act, igrid[dim]));
    } else {
      igrid[dim] = 0;
    }
  }

  index = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] + igrid[1] +
           CurrentGrid->GridStartIndex[1]) *
              CurrentGrid->GridDimension[0] +
          igrid[0] + CurrentGrid->GridStartIndex[0];

  Real CellVolume = Real(1.0);
  for (dim = 0; dim < CurrentGrid->GridRank; dim++) {
    CellVolume *= CurrentGrid->CellWidth[dim][0];
  }
  Real MassConversion = (Real)(pow(double(LengthUnits), 3.0) * double(CellVolume) *
                               double(DensityUnits) / enzo::phys::SolarMass);
  Real ugrid, vgrid, wgrid, denssink, usink, vsink, wsink, drho;
  double OldDensity, NewDensity, factor;

  // Step 3: Drain cell density (floored at tiny_number) and conserve momentum and B-field energy.

  OldDensity = CurrentGrid->BaryonField[DensNum][index];
  if (OldDensity <= tiny_number) {
    return SUCCESS;
  }
  const double requested_drho = this->DeltaMass / MassConversion;
  NewDensity = enzo::max(OldDensity - requested_drho, static_cast<double>(tiny_number));
  const double actual_drho = enzo::max(0.0, OldDensity - NewDensity);
  factor = NewDensity / OldDensity;

  denssink = enzo::max((Real(this->Mass) - this->DeltaMass) / MassConversion, tiny_number);
  usink = this->vel[0];
  vsink = this->vel[1];
  wsink = this->vel[2];
  ugrid = CurrentGrid->BaryonField[Vel1Num][index];
  vgrid = (CurrentGrid->GridRank > 1) ? CurrentGrid->BaryonField[Vel2Num][index] : Real(0.0);
  wgrid = (CurrentGrid->GridRank > 2) ? CurrentGrid->BaryonField[Vel3Num][index] : Real(0.0);
  drho = static_cast<Real>(actual_drho);

  /* Modify density and velocity fields, for both the particle and the grid */

  //this->Mass += this->DeltaMass; //this is already done in Star_Accrete.C
  if (denssink + drho > Real(0.0)) {
    this->vel[0] = (denssink * usink + drho * ugrid) / (denssink + drho);
    this->vel[1] = (denssink * vsink + drho * vgrid) / (denssink + drho);
    this->vel[2] = (denssink * wsink + drho * wgrid) / (denssink + drho);
  }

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

  // Step 4: Scale passive species and colour densities by the same factor as total gas density.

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
