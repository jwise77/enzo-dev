#define MYPROC MyProcessorNumber == ProcessorNumber
#define DEBUG 0

#define JEANS_LENGTH 1
#define SHIELD 1
/***********************************************************************
/
/  ADD H2 DISSOCIATION EMISSION FROM SHINING PARTICLES
/
/  written by: John Wise
/  date:       March, 2006
/  modified1: John Regan - added support for IR radiation and active particles
/  date:      May 2018
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "phys_constants.h"

#define THRESHOLD_DENSITY_DB36 1e14
#define THRESHOLD_DENSITY_DB37 5e14
#define sigma_unit 2.08854e-4  //convert Msolar pc^-2 -> cm^-2
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
static double CalculateH2IICrossSection(Real Energy);
static double CalculateIRCrossSection(Real Energy);
static double JeansLength(Real T, Real dens, Real density_units);
Eint grid::AddH2DissociationFromSources(Star *AllStars) {
  Star *cstar;
  FLOAT DomainWidth[MAX_DIMENSION];
  FLOAT *ddr2[MAX_DIMENSION];
  double Luminosity[MAX_ENERGY_BINS];
  Real energies[MAX_ENERGY_BINS], kdiss_r2;
  Eint dim, i, j, k, index, nbins;
  Eint ActiveDims[MAX_DIMENSION];
  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;

  double l_char = 0.0, N_H2 = 0.0;
  double H2ISigma = 3.71e-18;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  this->DebugCheck((char *)"Grid_AddH2Dissociation");

  /* Find fields: density, total energy, velocity1-3. */

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Find Multi-species fields. */

  if (this->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                  H2IINum, DINum, DIINum, HDINum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
  }

  /* Get photo-ionization fields */

  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  Eint gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* For now, initialize H2 photo-dissociation field. */

  for (dim = 0; dim < GridRank; dim++)

    // Now done in Grid_InitializeRadiativeTransferFields.C
    //  for (i = 0; i < size; i++)
    //    BaryonField[kdissH2INum][i] = 0;

    if (AllStars == NULL && ProblemType != 50 && EnabledActiveParticlesCount == 0)
      return SUCCESS;

  /* If using cosmology, get units. */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  // Absorb the unit conversions into the cross-section
  H2ISigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);

  for (dim = 0; dim < GridRank; dim++) {
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    ActiveDims[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    ddr2[dim] = new FLOAT[ActiveDims[dim]];
  }

  // Dilution factor (prevent breaking in the rate solver near the
  // star).  The value of 1 AU was chosen to be within the radius
  // where the gas is fully molecular.  If the solver still breaks,
  // then this parameter can be safely increased to ~100 AU or turning
  // on H2 self-shielding with RadiationShield = 2.
  Real dilutionRadius = 4.848e-6 * pc_cm / (double)LengthUnits;  // 1 AU
  Real dilRadius2 = dilutionRadius * dilutionRadius;

  // Convert from #/s to RT units
  double LConv = (double)TimeUnits / pow(LengthUnits, 3);

  /* Loop over radiation sources or star particles in the grid */

  if (ProblemType == 50) {
    RadiationSourceEntry *RS;
    for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
      if (PhotonTime < RS->CreationTime && PhotonTime > RS->CreationTime + RS->LifeTime)
        continue;
      for (Eint ebin = 0; ebin < RS->EnergyBins; ebin++) {
        Real IRSED = 0.0, LWSED = 0.0;
        double LWLuminosity = 0.0, IRLuminosity = 0.0, H2IILuminosity = 0.0;
        double HMSigma = 0.0, H2IISigma = 0.0;
        if (RS->Energy[ebin] < 11.2) {
          IRSED = RS->SED[ebin];
        } else if (RS->Energy[ebin] < 13.6) {
          LWSED = RS->SED[ebin];
        }
        HMSigma = CalculateIRCrossSection(RS->Energy[ebin]);
        H2IISigma = CalculateH2IICrossSection(RS->Energy[ebin]);
        // Absorb the unit conversions into the cross-section
        H2IISigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);
        HMSigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);
        IRLuminosity = IRSED * RS->Luminosity / LConv;
        LWLuminosity = LWSED * RS->Luminosity / LConv;
        H2IILuminosity = IRLuminosity + LWLuminosity;
        if (DEBUG) {
          enzo::print("{}: E = {:f} eV\t IRSED = {:f}\t IRLuminosity = {:g}\n", __FUNCTION__,
                      RS->Energy[ebin], IRSED, IRLuminosity);
          enzo::print("{}: E = {:f} eV\t LWSED = {:f}\t LWLuminosity = {:g}\n", __FUNCTION__,
                      RS->Energy[ebin], LWSED, LWLuminosity);
        }
        /* Pre-calculate distances from cells to source */

        for (dim = 0; dim < GridRank; dim++)
          for (i = 0, index = GridStartIndex[dim]; i < ActiveDims[dim]; i++, index++) {
            // Calculate dr_i first, then square it
            ddr2[dim][i] =
                fabs(CellLeftEdge[dim][index] + 0.5 * CellWidth[dim][0] - RS->Position[dim]);
            ddr2[dim][i] = enzo::min(ddr2[dim][i], DomainWidth[dim] - ddr2[dim][i]);
            ddr2[dim][i] = ddr2[dim][i] * ddr2[dim][i];
          }

        /* Loop over cells */

        double radius2, radius2_yz;
        double shield = 1.0, b = 0.0, b5 = 0.0, XN = 0.0;
        double H2mass = mh * 2.0, alpha = 1.1;
        double kph_hm = 0.0, kdiss_H2II = 0.0;
        Eint TemperatureField = 0;
        /* Pre-compute some quantities to speed things up */
        TemperatureField = this->GetTemperatureFieldNumberForH2Shield();
        kdiss_r2 = (Real)(LWLuminosity * H2ISigma / (4.0 * pi));
        kph_hm = (Real)(IRLuminosity * HMSigma / (4.0 * pi));
        kdiss_H2II = (Real)(H2IILuminosity * H2IISigma / (4.0 * pi));
        for (k = 0; k < ActiveDims[2]; k++) {
          for (j = 0; j < ActiveDims[1]; j++) {
            radius2_yz = ddr2[1][j] + ddr2[2][k];
            index = GRIDINDEX(0, j, k);
            for (i = 0; i < ActiveDims[0]; i++, index++) {
              radius2 = radius2_yz + ddr2[0][i];
              //if (radius2 < outerFront2 && radius2 > innerFront2) {
              //radius2 = max(radius2, dilRadius2);
              if (radius2 < dilRadius2) {
                BaryonField[kdissH2INum][index] += kdiss_r2 / dilRadius2;
                BaryonField[kdissH2IINum][index] += kdiss_H2II / dilRadius2;
                BaryonField[kphHMNum][index] += kph_hm / dilRadius2;
              } else {
                BaryonField[kdissH2IINum][index] += kdiss_H2II / radius2;
                BaryonField[kphHMNum][index] += kph_hm / radius2;
                BaryonField[kdissH2INum][index] += kdiss_r2 / radius2;
              }
              /* Include Shielding */

#if JEANS_LENGTH
              l_char = JeansLength(BaryonField[TemperatureField][index],
                                   BaryonField[DensNum][index], DensityUnits) *
                       RadiativeTransferOpticallyThinH2CharLength;  //cm
#else
              l_char = CellWidth[0][0] * LengthUnits / 2.0;  //cm
#endif
              N_H2 = BaryonField[H2INum][index] * l_char * DensityUnits / mh;
#if DEBUG
              if (l_char / (CellWidth[0][0] * LengthUnits) != 1.0) {
                enzo::print("l_char/cellwidth = {:g}\n", l_char / (CellWidth[0][0] * LengthUnits));
                enzo::print("N_H2 = {:g} (cm^-2)\n", N_H2);
                enzo::print("H2I Density[{}] = {:g} (code)\n", index, BaryonField[H2INum][index]);
                enzo::print(
                    "Local H2I Density = {:g} (cgs)\n",
                    BaryonField[H2INum][index] * DensityUnits * CellWidth[0][0] * LengthUnits / mh);
                enzo::print("Temp = {:f}\n", BaryonField[TemperatureField][index]);
              }
#endif
              shield = 1.0;
              if (N_H2 >= THRESHOLD_DENSITY_DB37) {
                b = sqrt(2.0 * kboltz * BaryonField[TemperatureField][index] / H2mass);
                b5 = b / 1e5;
                XN = N_H2 / THRESHOLD_DENSITY_DB37;
                shield = 0.965 / pow(1 + XN / b5, alpha) +
                         (0.035 / sqrt(1 + XN)) * exp(-8.5e-4 * sqrt(1 + XN));
#if DEBUG
                enzo::print("{}: shield = {:g}\t kdiss = {:g}\t kdiss*shield = {:g}\n",
                            __FUNCTION__, shield, BaryonField[kdissH2INum][index],
                            BaryonField[kdissH2INum][index] * shield);
#endif
              }
              BaryonField[kdissH2INum][index] *= shield;

            }  // END: i-direction
          }  // END: j-direction
        }  // END: k-direction
      }
    }  // ENDFOR sources

  }  // ENDIF ProblemType == 50

  else if (AllStars != NULL) {
    struct LivingLWStar {
      FLOAT pos[MAX_DIMENSION];
      Real kdiss_r2;
    };
    std::vector<LivingLWStar> lw_stars;
    for (cstar = AllStars; cstar; cstar = cstar->NextStar) {
      // Skip if not 'living'
      if (!(cstar->FeedbackFlag == NO_FEEDBACK || cstar->FeedbackFlag == CONT_SUPERNOVA))
        continue;

      /* Determine H2 emission rate */

      if (cstar->ComputePhotonRates(TimeUnits, nbins, energies, Luminosity) == FAIL) {
        ENZO_FAIL("Error in ComputePhotonRates.\n");
      }
      const Real kdr2 = static_cast<Real>(Luminosity[3] * H2ISigma / (4.0 * pi));
      if (kdr2 > Real(0.0)) {
        LivingLWStar st;
        for (dim = 0; dim < GridRank; dim++)
          st.pos[dim] = cstar->pos[dim];
        st.kdiss_r2 = kdr2;
        lw_stars.push_back(st);
      }
    }

    const int lw_inner_nt = enzo_omp::inner_threads();
    const Eint active_cells = ActiveDims[0] * ActiveDims[1] * ActiveDims[2];
    [[maybe_unused]] const bool par_k =
        (lw_inner_nt > 1 && active_cells >= 16384 && ActiveDims[2] >= lw_inner_nt);
    Real *kdiss_field = BaryonField[kdissH2INum];
    const double dil_r2_d = static_cast<double>(dilRadius2);
    const Eint nx_act = ActiveDims[0];
    const Eint ny_act = ActiveDims[1];
    const Eint nz_act = ActiveDims[2];
    const Eint gdim0 = GridDimension[0];
    const Eint gdim1 = GridDimension[1];
    const Eint gs0 = GridStartIndex[0];
    const Eint gs1 = GridStartIndex[1];
    const Eint gs2 = GridStartIndex[2];

    const bool can_overwrite_first =
        (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
         EnabledActiveParticlesCount == 0 && kdissH2IDirty == FALSE);
    if (lw_stars.empty()) {
      if (can_overwrite_first && kdissH2IActiveNonZero == TRUE) {
#ifdef _OPENMP
#pragma omp parallel for if (par_k) schedule(static)
#endif
        for (Eint kk = 0; kk < nz_act; kk++) {
          for (Eint jj = 0; jj < ny_act; jj++) {
            const Eint base = ((kk + gs2) * gdim1 + (jj + gs1)) * gdim0 + gs0;
            for (Eint ii = 0; ii < nx_act; ii++)
              kdiss_field[base + ii] = Real(0.0);
          }
        }
        kdissH2IActiveNonZero = FALSE;
      }
    } else {
      for (std::size_t si = 0; si < lw_stars.size(); si++) {
        const LivingLWStar &st = lw_stars[si];
        for (dim = 0; dim < GridRank; dim++)
          for (i = 0, index = GridStartIndex[dim]; i < ActiveDims[dim]; i++, index++) {
            FLOAT dr = fabs(CellLeftEdge[dim][index] + 0.5 * CellWidth[dim][0] - st.pos[dim]);
            dr = enzo::min(dr, DomainWidth[dim] - dr);
            ddr2[dim][i] = dr * dr;
          }

        const double kdr2_d = static_cast<double>(st.kdiss_r2);
        const FLOAT *ddr2_x = ddr2[0];
        const FLOAT *ddr2_y = ddr2[1];
        const FLOAT *ddr2_z = ddr2[2];
        const bool overwrite_pass = (can_overwrite_first && si == 0);

        if (overwrite_pass) {
#ifdef _OPENMP
#pragma omp parallel for if (par_k) schedule(static)
#endif
          for (Eint kk = 0; kk < nz_act; kk++) {
            const double z2 = static_cast<double>(ddr2_z[kk]);
            for (Eint jj = 0; jj < ny_act; jj++) {
              const double r2_yz = static_cast<double>(ddr2_y[jj]) + z2;
              const Eint base = ((kk + gs2) * gdim1 + (jj + gs1)) * gdim0 + gs0;
#ifdef _OPENMP
#pragma omp simd
#endif
              for (Eint ii = 0; ii < nx_act; ii++) {
                const double r2 = r2_yz + static_cast<double>(ddr2_x[ii]);
                const double r2_clamped = (r2 < dil_r2_d) ? dil_r2_d : r2;
                kdiss_field[base + ii] = static_cast<Real>(kdr2_d / r2_clamped);
              }
            }
          }
        } else {
#ifdef _OPENMP
#pragma omp parallel for if (par_k) schedule(static)
#endif
          for (Eint kk = 0; kk < nz_act; kk++) {
            const double z2 = static_cast<double>(ddr2_z[kk]);
            for (Eint jj = 0; jj < ny_act; jj++) {
              const double r2_yz = static_cast<double>(ddr2_y[jj]) + z2;
              const Eint base = ((kk + gs2) * gdim1 + (jj + gs1)) * gdim0 + gs0;
#ifdef _OPENMP
#pragma omp simd
#endif
              for (Eint ii = 0; ii < nx_act; ii++) {
                const double r2 = r2_yz + static_cast<double>(ddr2_x[ii]);
                const double r2_clamped = (r2 < dil_r2_d) ? dil_r2_d : r2;
                kdiss_field[base + ii] += static_cast<Real>(kdr2_d / r2_clamped);
              }
            }
          }
        }
      }
      kdissH2IActiveNonZero = TRUE;
    }
  }  // ENDELSE AllStars
  /* The APs should be hooked into the Global Radiation Sources. */
  else if (EnabledActiveParticlesCount > 0) {
    RadiationSourceEntry *RS;
    for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
      if (PhotonTime < RS->CreationTime && PhotonTime > RS->CreationTime + RS->LifeTime)
        continue;
      for (Eint ebin = 0; ebin < RS->EnergyBins; ebin++) {
        Real IRSED = 0.0, LWSED = 0.0;
        double LWLuminosity = 0.0, IRLuminosity = 0.0, H2IILuminosity = 0.0;
        double HMSigma = 0.0, H2IISigma = 0.0;
        if (RS->Energy[ebin] < 11.2) {
          IRSED = RS->SED[ebin];
        } else if (RS->Energy[ebin] < 13.6) {
          LWSED = RS->SED[ebin];
        }
        HMSigma = CalculateIRCrossSection(RS->Energy[ebin]);
        H2IISigma = CalculateH2IICrossSection(RS->Energy[ebin]);
        // Absorb the unit conversions into the cross-section
        H2IISigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);
        HMSigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);
        IRLuminosity = IRSED * RS->Luminosity / LConv;
        LWLuminosity = LWSED * RS->Luminosity / LConv;
        H2IILuminosity = IRLuminosity + LWLuminosity;
#if (DEBUG)
        enzo::print("MyProcessorNumber {}: IRSED = {:f}\t IRLuminosity = {:g}\n", MyProcessorNumber,
                    IRSED, IRLuminosity);
        enzo::print("MyProcessorNumber {}: LWSED = {:f}\t LWLuminosity = {:g}\n", MyProcessorNumber,
                    LWSED, LWLuminosity);
#endif
        /* Pre-calculate distances from cells to source */

        for (dim = 0; dim < GridRank; dim++)
          for (i = 0, index = GridStartIndex[dim]; i < ActiveDims[dim]; i++, index++) {
            // Calculate dr_i first, then square it
            ddr2[dim][i] =
                fabs(CellLeftEdge[dim][index] + 0.5 * CellWidth[dim][0] - RS->Position[dim]);
            ddr2[dim][i] = enzo::min(ddr2[dim][i], DomainWidth[dim] - ddr2[dim][i]);
            ddr2[dim][i] = ddr2[dim][i] * ddr2[dim][i];
          }

        double radius2, radius2_yz;
        double shield = 1.0, b = 0.0, b5 = 0.0, XN = 0.0;
        double H2mass = mh * 2.0, alpha = 1.1;
        double kph_hm = 0.0, kdiss_H2II = 0.0;
        Eint TemperatureField = 0;
        /* Pre-compute some quantities to speed things up */
        TemperatureField = this->GetTemperatureFieldNumberForH2Shield();
        kdiss_r2 = (Real)(LWLuminosity * H2ISigma / (4.0 * pi));
        kph_hm = (Real)(IRLuminosity * HMSigma / (4.0 * pi));
        kdiss_H2II = (Real)(H2IILuminosity * H2IISigma / (4.0 * pi));
        for (k = 0; k < ActiveDims[2]; k++) {
          for (j = 0; j < ActiveDims[1]; j++) {
            radius2_yz = ddr2[1][j] + ddr2[2][k];
            index = GRIDINDEX(0, j, k);
            for (i = 0; i < ActiveDims[0]; i++, index++) {
              radius2 = radius2_yz + ddr2[0][i];
              //if (radius2 < outerFront2 && radius2 > innerFront2) {
              //radius2 = max(radius2, dilRadius2);
              if (radius2 < dilRadius2) {
                BaryonField[kdissH2INum][index] += kdiss_r2 / dilRadius2;
                BaryonField[kdissH2IINum][index] += kdiss_H2II / dilRadius2;
                BaryonField[kphHMNum][index] += kph_hm / dilRadius2;
              } else {
                BaryonField[kdissH2INum][index] += kdiss_r2 / radius2;
                BaryonField[kdissH2IINum][index] += kdiss_H2II / radius2;
                BaryonField[kphHMNum][index] += kph_hm / radius2;
              }
              /* Include Shielding */
              //printf("%s: kdissH2I = %e for Grid %p\n", __FUNCTION__, BaryonField[kdissH2INum][index], this);
#if SHIELD
#if (JEANS_LENGTH)
              l_char = JeansLength(BaryonField[TemperatureField][index],
                                   BaryonField[DensNum][index], DensityUnits) *
                       RadiativeTransferOpticallyThinH2CharLength;  //cm
#else
              l_char = CellWidth[0][0] * LengthUnits / 2.0;  //cm
#endif
              N_H2 = BaryonField[H2INum][index] * l_char * DensityUnits / mh;
#if (DEBUG)
              enzo::print("l_char = {:g}\n", l_char);
              enzo::print("CellWidth = {:g}\n", CellWidth[0][0] * LengthUnits);
              enzo::print("l_char/cellwidth = {:g}\n", l_char / (CellWidth[0][0] * LengthUnits));
              enzo::print("N_H2 = {:g} (cm^-2)\n", N_H2);
              enzo::print("H2I Density[{}] = {:g} (code)\n", index, BaryonField[H2INum][index]);
              enzo::print(
                  "Local H2I Density = {:g} (cgs)\n",
                  BaryonField[H2INum][index] * DensityUnits * CellWidth[0][0] * LengthUnits / mh);
              enzo::print("Temp = {:f}\n", BaryonField[TemperatureField][index]);
#endif
              shield = 1.0;
              if (N_H2 >= THRESHOLD_DENSITY_DB37) {
                b = sqrt(2.0 * kboltz * BaryonField[TemperatureField][index] / H2mass);
                b5 = b / 1e5;
                XN = N_H2 / THRESHOLD_DENSITY_DB37;
                shield = 0.965 / pow(1 + XN / b5, alpha) +
                         (0.035 / sqrt(1 + XN)) * exp(-8.5e-4 * sqrt(1 + XN));
              }
              BaryonField[kdissH2INum][index] *= shield;
#endif
            }  //end i loop
          }  //end j loop
        }  //end k loop
      }
    }  //end loop over sources
  }  //end loop over APs

  for (dim = 0; dim < GridRank; dim++)
    delete[] ddr2[dim];

  return SUCCESS;
}

static double CalculateH2IICrossSection(Real Energy) {
  Real X = 0.0;
  Real a = 3.35485518, b = 0.93891875, c = -0.01176537;
  /* Fit created from Stancil et al. 1994 */
  X = log(Energy / 8.0);
  return a * pow(10.0, -b * X * X) * exp(-c * X) * 1e-18;
}
static double CalculateIRCrossSection(Real Energy) {
  Real X = 0.0;
  Real A = 3.486e-16;
  /* Fit taken from Tegmark et al. (1997) */
  X = Energy / 0.74;
  return (A * pow((X - 1), 1.5) / pow(X, 3.11));
}

/*
 * Calculate the Jeans Length of a gas cell and return in cgs 
*/

static double JeansLength(Real T, Real dens, Real density_units) {
  Real jeans_length = 0.0;

  jeans_length = 15 * kboltz * T / (4.0 * pi * GravConst * mh * dens * density_units);
  return sqrt(jeans_length);
}
