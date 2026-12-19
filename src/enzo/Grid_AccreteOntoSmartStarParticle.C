/***********************************************************************
/
/  (Calculate the accretion rate and subtract accreted mass from the
/   grid.)
/
/  written by: Nathan Goldbaum
/  date:       April 2012
/
/  note:       Equation numbers refer to Krumholz McKee & Klein (2004)
************************************************************************/

#include "preincludes.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "Fluxes.h"
#include "GridList.h"
#include "phys_constants.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"
#include "EnzoSubgridKernels.h"
#define UPDATE_SS_VELOCITY 1
#define NO_DEBUG_AP
#define ACCRETE_DEBUG 0
#define NO_ACCRETION 0

Eint grid::AccreteOntoSmartStarParticle(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                        Real *AccretionRate) {
  /* Return if this doesn't involve us */
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  ActiveParticleType_SmartStar *SS;
  SS = static_cast<ActiveParticleType_SmartStar *>(ThisParticle);
  /* Check whether the cube that circumscribes the accretion zone intersects
   * with this grid */
  FLOAT xsink = ThisParticle->ReturnPosition()[0];
  FLOAT ysink = ThisParticle->ReturnPosition()[1];
  FLOAT zsink = ThisParticle->ReturnPosition()[2];
  FLOAT dx = CellWidth[0][0];
  if ((GridLeftEdge[0] > xsink + AccretionRadius) || (GridLeftEdge[1] > ysink + AccretionRadius) ||
      (GridLeftEdge[2] > zsink + AccretionRadius) || (GridRightEdge[0] < xsink - AccretionRadius) ||
      (GridRightEdge[1] < ysink - AccretionRadius) || (GridRightEdge[2] < zsink - AccretionRadius))
    return SUCCESS;

  /* Delcare and initialize local variables */

  Real delta_vpart[3] = {0.0, 0.0, 0.0};
  Real AccretedMass = 0;

  /* Set the units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  Real CellVolume = enzo::subgrid::ComputeGridCellVolume(GridRank, CellWidth);
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  Real mparticle = SS->ReturnMass() * CellVolume;                  //code mass
  Real MassConversion = (Real)(dx * dx * dx * double(MassUnits));  //convert to g
  FLOAT KernelRadius = 0.0, KernelNormalization = 0.0; /* Weighting cells for accretion */
  *AccretionRate = CalculateSmartStarAccretionRate(ThisParticle, AccretionRadius, &KernelRadius,
                                                   &KernelNormalization);

#if NO_ACCRETION
  *AccretionRate = 0.0;
#endif
  /*
   * 1. Calculate the accretion rate
   * 2a. Calculate how much goes into the black hole: Mdot_BH = AccRate*(1 - eta_disk) ~ 0.9*AccRate
   * 2b. Calculate how much goes into the Jet: Mdot_Jet = Mdot_BH*beta_jet ~ 90*AccRate (for Beta_Jet = 100)
   * 3. Remove the MDot_BH from the grid and also take opportunity to calculate total mass available
   *    within the accretion sphere. 
   * 4. The Thermal energy (or radiation) is composed of eta_disk*AccRate ~ 0.1*AccRate  
   */

  Real MaxAccretionRate = huge_number;
  bool jet_super_edd = false;
  Real eta_jet = Real(0.0);
  Real drain_mult = Real(1.0);
  if (BH == SS->ParticleClass && SmartStarBHFeedback) {
    /*
     * Partition accretion rate and apply subgrid timestep clamping (epsilon_deltat)
     * BEFORE RemoveMassFromGrid so only final accreted + jet-entrained mass is drained.
     */
    const Real mdot_disk = (*AccretionRate) * (Real(1.0) - SS->eta_disk);  // CodeMass / CodeTime
    *AccretionRate = mdot_disk;
    if (SmartStarEddingtonCap) {
      const Real mdot_edd = static_cast<Real>(
          enzo::subgrid::ComputeEddingtonAccretionRateCGS(mparticle * MassUnits, SS->eta_disk));
      const Real accrate_cgs = (*AccretionRate * MassUnits / TimeUnits);
      if (accrate_cgs > mdot_edd)
        MaxAccretionRate = mdot_edd * TimeUnits / MassUnits;
      else
        MaxAccretionRate = *AccretionRate;
    }
    if (SmartStarBHJetFeedback && mdot_disk > Real(0.0)) {
      const Real BHMass = SS->ReturnMass() * MassConversion / SolarMass;  // In solar masses
      const Real eddrate = static_cast<Real>(enzo::subgrid::ComputeEddingtonAccretionRateCGS(
                               BHMass * SolarMass, SS->eta_disk)) *
                           yr_s / SolarMass;  // Msolar/yr
      const Real accrate_msolar =
          mdot_disk * yr_s * MassUnits / (SolarMass * TimeUnits);  // Msolar/yr
      eta_jet = Real(1.3) * enzo::pow(SmartStarSpin, Real(2.0));
      SS->beta_jet = (Real(1.0) / SmartStarJetVelocity) * (Real(1.0) / SmartStarJetVelocity) *
                     Real(2.0) * eta_jet;
      const Real mdot_total = (SS->mass_in_accretion_sphere * CellVolume) / this->dtFixed;
      const Real accretion_ratio = mdot_total / mdot_disk;
      SS->epsilon_deltat =
          enzo::min(Real(1.0), accretion_ratio * (Real(1.0) / (Real(1.0) - SS->eta_disk)) *
                                   (Real(1.0) / (Real(1.0) + SS->beta_jet)));
      SS->MassToBeEjected = Real(0.0);
#if ACCRETE_DEBUG
      enzo::print("{}: Eddrate = {:e} Msolar/yr AccRate = {:e} Msolar/yr\t Ratio = {:f}\n",
                  __FUNCTION__, eddrate, accrate_msolar, accrate_msolar / eddrate);
#endif
      if (accrate_msolar > eddrate) {
        jet_super_edd = true;
        drain_mult = (Real(1.0) - eta_jet) + SS->beta_jet;
        *AccretionRate = mdot_disk * SS->epsilon_deltat * drain_mult;
        if (SmartStarEddingtonCap) {
          MaxAccretionRate *= SS->epsilon_deltat * drain_mult;
        }
      }
    }
  }
  /*
   * Remove mass from the grid in a sensible way using a kernel weighting.
   */

  RemoveMassFromGrid(ThisParticle, AccretionRadius, *AccretionRate, &AccretedMass, delta_vpart,
                     KernelRadius, KernelNormalization, MaxAccretionRate);
#if ACCRETE_DEBUG
  enzo::print("{}: DeltaV = {:e} {:e} {:e}\n", __FUNCTION__, delta_vpart[0], delta_vpart[1],
              delta_vpart[2]);
  enzo::print("{}: AccretedMass = {:e}\n", __FUNCTION__, AccretedMass);
#endif
  Real *Vel = SS->vel;
  /* RemoveMassFromGrid already computes the exact momentum-conserving velocity
     kick averaged across the accretion sphere. */
  Real NewVelocity[3] = {Vel[0] + delta_vpart[0], Vel[1] + delta_vpart[1], Vel[2] + delta_vpart[2]};

  SS->SetVelocity(NewVelocity);
  /*
   * Partition the actual drained mass rate (CodeDensity / CodeTime) consistently
   * between BH growth and jet ejecta with no un-drained gas loss.
   */
  const Real drained_rate = AccretedMass / this->dtFixed;
  if (jet_super_edd && drain_mult > Real(0.0)) {
    const Real disk_rate = drained_rate / drain_mult;
    SS->MassToBeEjected = SS->beta_jet * disk_rate * this->dtFixed * dx * dx * dx;  // Code Mass
    *AccretionRate = disk_rate * (Real(1.0) - eta_jet);
#if ACCRETE_DEBUG
    enzo::print("{}: eta_disk = {:f}\n", __FUNCTION__, SS->eta_disk);
    enzo::print("{}: eta_jet = {:f}\t beta_jet = {:f}\t ParticleClass = {}\n", __FUNCTION__,
                eta_jet, SS->beta_jet, SS->ParticleClass);
    enzo::print("{}: Mass in surrounding sphere = {:e} Msolar\n", __FUNCTION__,
                SS->mass_in_accretion_sphere * MassConversion / SolarMass);
    enzo::print("{}: Macc = {:e} Msolar\t Mjet = {:e} Msolar\n", __FUNCTION__,
                (*AccretionRate) * this->dtFixed * MassConversion / SolarMass,
                SS->MassToBeEjected * MassUnits / SolarMass);
    enzo::print("{}: epsilon_deltat = {:e}\n", __FUNCTION__, SS->epsilon_deltat);
    enzo::print("{}: Mass to be ejected = {:f} Msolar ({:e} code)\n", __FUNCTION__,
                SS->MassToBeEjected * MassUnits / SolarMass, SS->MassToBeEjected);
    enzo::print("{}: Updated Accretion rate = {:e} Msolar/yr\n", __FUNCTION__,
                (*AccretionRate) * yr_s * MassConversion / (SolarMass * TimeUnits));
#endif
  } else {
    *AccretionRate = drained_rate;
  }

  AccretedMass = (*AccretionRate) * this->dtFixed;
  SS->AddMass(AccretedMass);
#if ACCRETE_DEBUG
  enzo::print("{}: AccretedMass = {:e} Msolar\n", __FUNCTION__,
              AccretedMass * MassConversion / SolarMass);
  enzo::print("{}: PrevMass = {:e} Msolar\t NewMass = {:e} Msolar\n", __FUNCTION__,
              (SS->ReturnMass() - AccretedMass) * MassConversion / SolarMass,
              SS->ReturnMass() * MassConversion / SolarMass);
#endif
  return SUCCESS;
}
