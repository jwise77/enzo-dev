/***********************************************************************
/
/  Algorithm for applying spherical thermal/supernova feedback to the
/  temporary grid of an active particle
/
/  written by: John Regan
/  date:       December, 2020
/
/  note: Based on methods originally implemented by Stephen Skory
/
************************************************************************/
#include "preincludes.h"

#include <cmath>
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
#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"

#define MAX_TEMPERATURE 1e8

/*
 * Purpose:
 *   Deposits spherical thermal energy, ejecta mass, and metal enrichment from a SmartStar
 *   active particle onto the host grid's baryon fields (all grid inputs in code units).
 *
 * Physics & Discretization:
 *   Applies a smooth radial profile SphericalTanhRamp(r / radius) out to 1.2 * radius,
 *   diluted by kFeedbackSphereDilution. Handles three feedback modes: supernova ejecta
 *   (EjectaDensity > 0, specific thermal energy), pure stellar thermal injection
 *   (|EjectaDensity| < tiny_number, optional HII override when EjectaThermalEnergy < 0),
 *   and BH accretion thermal injection (EjectaDensity < 0, total energy per cell).
 *   Caps specific internal energy at MAX_TEMPERATURE (1e8 K, mu = 0.6) and updates
 *   TotalEnergy/GasEnergy at fixed magnetic field via EnzoEOS.
 *
 * Algorithm Steps:
 *   Step 1: Evaluate code-to-CGS units and resolve hydro, MHD, species, and colour indices.
 *   Step 2: Clamp feedback radius to non-periodic domain boundaries and precompute constants.
 *   Step 3: Loop over active cells within 1.2 * radius and update density and thermal energy.
 *   Step 4: Scale MultiSpecies for gas dilution and deposit ejecta metals and MBH colour.
 *
 * Residency & Conservation Invariants:
 *   Returns early on non-owning ranks; calls RequireOnHost(kBaryons, kReadWrite) on host.
 *   Preserves magnetic energy 0.5*B^2 under mass injection and scales MultiSpecies cleanly
 *   by (NewDensity / OldDensity - added_metal / OldDensity).
 */
int grid::ApplySphericalFeedbackToGrid(ActiveParticleType **ThisParticle, Real EjectaDensity,
                                       Real EjectaThermalEnergy, Real EjectaMetalDensity,
                                       FLOAT FeedbackRadius) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  // Step 1: Evaluate code-to-CGS units and resolve hydro, MHD, species, and colour indices.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               this->ReturnTime()) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  enzo::subgrid::SpeciesIndices sp;
  if (MultiSpecies) {
    if (this->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm, sp.h2i,
                                    sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }
  }

  int SNColourNum = -1, Metal2Num = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
      Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
  if (this->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");
  }

  ActiveParticleType_SmartStar *SS = static_cast<ActiveParticleType_SmartStar *>(*ThisParticle);
  const int metal_star_type = (SS->ParticleClass == POPIII) ? PopIII : NormalStar;
  const int MetalNum =
      enzo::subgrid::ResolveStarMetalField(Metal2Num, SNColourNum, metal_star_type);
  const bool MetallicityField = (MetalNum >= 0);
  FLOAT DistanceToBoundary = huge_number;
  FLOAT *pos = SS->ReturnPosition();
  const Real average_density = SS->mass_in_accretion_sphere;  // mass stored as density
  // Step 2: Clamp feedback radius to non-periodic domain boundaries and precompute constants.
  const bool periodic_axis[3] = {
      IsDomainPeriodicAxis(0),
      GridRank > 1 && IsDomainPeriodicAxis(1),
      GridRank > 2 && IsDomainPeriodicAxis(2),
  };
  FLOAT DomainWidth[MAX_DIMENSION] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  for (int dim = 0; dim < GridRank; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    if (periodic_axis[dim]) {
      continue;
    }
    DistanceToBoundary = enzo::min(DistanceToBoundary, enzo::min(DomainRightEdge[dim] - pos[dim],
                                                                 pos[dim] - DomainLeftEdge[dim]));
  }

  const Real dx = static_cast<Real>(this->CellWidth[0][0]);
  FLOAT radius =
      (FeedbackRadius > FLOAT(0.0)) ? FeedbackRadius : static_cast<FLOAT>(SS->InfluenceRadius);
  if (radius <= FLOAT(0.0)) {
    radius = SS->AccretionRadius;
  }
  if (DistanceToBoundary != huge_number) {
    radius = enzo::min(DistanceToBoundary, radius);
  }
  if (radius <= FLOAT(0.0)) {
    return SUCCESS;
  }

  const FLOAT outerRadius2 = enzo::pow(FLOAT(1.2) * radius, 2.0);
  const Real maxGE = static_cast<Real>(MAX_TEMPERATURE) / (TemperatureUnits * (Gamma - 1.0) * 0.6);
  const Real factor = static_cast<Real>(enzo::subgrid::kFeedbackSphereDilution);
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool use_dual = (GENum >= 0 && DualEnergyFormalism != 0);
  const int offset[3] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  // Step 3: Loop over active cells within 1.2 * radius and update density and thermal energy.
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    FLOAT dz = std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - pos[2]);
    if (periodic_axis[2]) {
      dz = enzo::min(dz, DomainWidth[2] - dz);
    }
    const FLOAT dz2 = dz * dz;
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      FLOAT dy = std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - pos[1]);
      if (periodic_axis[1]) {
        dy = enzo::min(dy, DomainWidth[1] - dy);
      }
      const FLOAT dy2 = dy * dy;
      int index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        FLOAT dxi = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - pos[0]);
        if (periodic_axis[0]) {
          dxi = enzo::min(dxi, DomainWidth[0] - dxi);
        }
        const FLOAT radius2 = dxi * dxi + dy2 + dz2;
        if (radius2 < outerRadius2) {
          const Real r1 = static_cast<Real>(std::sqrt(radius2) / radius);
          const Real ramp = enzo::subgrid::SphericalTanhRamp(r1);

          // Extract cell-centered velocity, magnetic field, and specific internal energy.
          const Real OldDensity = this->BaryonField[DensNum][index];
          Real vgas[3] = {0, 0, 0};
          if (!enzo::subgrid::ExtractCellCenteredGasVelocity(
                  HydroMethod, this->BaryonField, Vel1Num, Vel2Num, Vel3Num, index, offset, vgas)) {
            vgas[0] = this->BaryonField[Vel1Num][index];
            vgas[1] = this->BaryonField[Vel2Num][index];
            vgas[2] = this->BaryonField[Vel3Num][index];
          }
          const Real bx = is_mhd ? this->BaryonField[B1Num][index] : Real(0);
          const Real by = is_mhd ? this->BaryonField[B2Num][index] : Real(0);
          const Real bz = is_mhd ? this->BaryonField[B3Num][index] : Real(0);
          const Real ge_field = use_dual ? this->BaryonField[GENum][index] : Real(0);
          const Real old_ge = enzo::eos::extract_internal_energy(
              this->BaryonField[TENum][index], ge_field, OldDensity, vgas[0], vgas[1], vgas[2], bx,
              by, bz, use_dual, is_mhd, is_zeus);

          if (EjectaDensity > Real(0.0)) {
            this->BaryonField[DensNum][index] += factor * EjectaDensity;
          }
          const Real NewDensity = this->BaryonField[DensNum][index];

          Real newGE = old_ge;
          if (EjectaDensity > Real(0.0)) {
            /* Supernova ejecta: EjectaThermalEnergy is specific energy of ejecta. */
            newGE = (OldDensity * old_ge + ramp * factor * EjectaThermalEnergy * EjectaDensity) /
                    NewDensity;
          } else if (std::fabs(EjectaDensity) < tiny_number) {
            /* Stellar thermal energy injection with no mass ejecta.
               Negative EjectaThermalEnergy replaces internal energy (HII region fallback). */
            if (EjectaThermalEnergy < Real(0.0)) {
              newGE = -EjectaThermalEnergy;
            } else {
              const Real rho_scaling =
                  (average_density > tiny_number) ? (NewDensity / average_density) : Real(1.0);
              newGE = (NewDensity * old_ge + ramp * factor * rho_scaling * EjectaThermalEnergy) /
                      NewDensity;
            }
          } else {
            /* Black hole accretion thermal feedback (EjectaDensity < 0):
               EjectaThermalEnergy is total energy per cell. */
            const Real cellmass = NewDensity * dx * dx * dx;
            if (cellmass > tiny_number) {
              newGE = old_ge + ramp * factor * EjectaThermalEnergy / cellmass;
            }
          }

          newGE = enzo::min(newGE, maxGE);
          Real *ge_ptr = use_dual ? &this->BaryonField[GENum][index] : nullptr;
          enzo::eos::update_mass_and_thermal_at_fixed_B(
              NewDensity, vgas[0], vgas[1], vgas[2], bx, by, bz, newGE,
              this->BaryonField[TENum][index], ge_ptr, use_dual, is_mhd, is_zeus);

          /* Step 4: Scale MultiSpecies for gas dilution and deposit metal and MBH fields. */
          const Real added_metal = (MetallicityField && EjectaMetalDensity > Real(0.0))
                                       ? (factor * EjectaMetalDensity)
                                       : Real(0.0);
          const Real delta_fz = (added_metal > Real(0.0) && OldDensity > tiny_number)
                                    ? (added_metal / OldDensity)
                                    : Real(0.0);
          const double increase =
              (OldDensity > tiny_number)
                  ? enzo::max(static_cast<double>(NewDensity / OldDensity - delta_fz), 0.0)
                  : 1.0;

          if (MultiSpecies) {
            enzo::subgrid::ScaleMultiSpeciesAtCell(this->BaryonField, index, MultiSpecies, sp,
                                                   increase);
          }

          if (added_metal > Real(0.0)) {
            this->BaryonField[MetalNum][index] += added_metal;
          }

          if (MBHColourNum >= 0 && EjectaDensity > Real(0.0)) {
            this->BaryonField[MBHColourNum][index] += factor * EjectaDensity;
          }
        }
      }
    }
  }

  return SUCCESS;
}
