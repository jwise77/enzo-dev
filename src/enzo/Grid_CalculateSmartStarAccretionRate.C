/***********************************************************************
/
/  GRID CLASS (COMPUTE THE BONDI-HOYLE ACCRETION RATE)
/
/  written by: John Regan
/  date:       July 2016
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "ActiveParticle.h"
#include "phys_constants.h"
#include "ActiveParticle_SmartStar.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"

#define USEBOUNDEDNESS 0
#define TINY_NUMBER 1e-20
#define SMALL_NUMBER 1e-6
#define ACCRETION_LIMIT 1e-1
#define C_VISC 2.1e6

/*
 * Purpose:
 *   Computes the subgrid mass accretion rate (code mass/time) onto a SmartStar active
 *   particle and returns the smoothing *KernelRadius (code length) and mass-weighted
 *   *KernelNormalization (1 / code mass) used for cell-wise accretion feedback.
 *
 * Physics & Prescriptions:
 *   Evaluates the Bondi-Hoyle radius r_BH = G M / (c_inf^2 + v_inf^2) and dispatches
 *   across SmartStarAccretion models: spherical Bondi-Hoyle (Krumholz et al. 2004, with
 *   optional vorticity suppression), viscous angular momentum transport (DeBuhr et al.
 *   2010), alpha-disk model (Cen 2012), angular-momentum-limited Bondi (Rosas-Guevara et
 *   al. 2013), and converging mass flux (surface or Gauss divergence, capped at
 *   0.5 * M_sphere / dtFixed).
 *
 * Algorithm Steps:
 *   Step 1: Extract particle state, compute scratch temperature, resolve fields and units.
 *   Step 2: Evaluate Bondi-Hoyle radius, kernel radius, and Gaussian-weighted sphere stats.
 *   Step 3: Dispatch SmartStarAccretion prescription to compute AccretionRate in code units.
 *
 * Residency & Invariants:
 *   Returns 0 on non-owning ranks; calls RequireOnHost(kBaryons, kReadOnly) on the owning
 *   rank. Updates SS->mass_in_accretion_sphere (stored as TotalGasMass / CellVolume).
 */
Real grid::CalculateSmartStarAccretionRate(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                           FLOAT *KernelRadius, FLOAT *KernelNormalization) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return Real(0.0);
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  /* Step 1: Extract particle state, compute scratch temperature, resolve fields and units. */
  FLOAT xparticle[3] = {ThisParticle->ReturnPosition()[0], ThisParticle->ReturnPosition()[1],
                        ThisParticle->ReturnPosition()[2]};
  Real vparticle[3] = {ThisParticle->ReturnVelocity()[0], ThisParticle->ReturnVelocity()[1],
                       ThisParticle->ReturnVelocity()[2]};
  const int cindex0 = (GridEndIndex[0] - GridStartIndex[0]) / 2 + GridStartIndex[0];
  const int cindex1 = (GridEndIndex[1] - GridStartIndex[1]) / 2 + GridStartIndex[1];
  const int cindex2 = (GridEndIndex[2] - GridStartIndex[2]) / 2 + GridStartIndex[2];
  const int cgindex = GRIDINDEX_NOGHOST(cindex0, cindex1, cindex2);
  Real CellVolume = enzo::subgrid::ComputeGridCellVolume(GridRank, CellWidth);
  Real mparticle = ThisParticle->ReturnMass() * CellVolume;
  ActiveParticleType_SmartStar *SS;
  SS = static_cast<ActiveParticleType_SmartStar *>(ThisParticle);
  SS->mass_in_accretion_sphere = 0.0;
  Real AverageDensity = 0, RhoInfinity = 0.0;
  Real AverageT = 0, TotalGasMass = 0;
  /* Find the Bondi-Hoyle radius */
  int size = this->GetGridSize();
  enzo::ScratchScope scratch;
  Real *Temperature = scratch.alloc_zeroed<Real>(size);

  this->ComputeTemperatureField(Temperature);
  /* Get indices in BaryonField for density, internal energy, thermal energy,
   * velocity */
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Set the units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1,
       VelUnits = 0;
#ifdef DEBUG_AP
  double MassUnits = 1;
#endif
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  VelUnits = LengthUnits / (TimeUnits * 1e5);  //convert to km/s
#ifdef DEBUG_AP
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
#endif
  /* Step 2: Estimate relative velocity, Bondi-Hoyle radius, and sphere averages. */
  Real vInfinity = sqrt(pow(vparticle[0] - BaryonField[Vel1Num][cgindex], 2) +
                        pow(vparticle[1] - BaryonField[Vel2Num][cgindex], 2) +
                        pow(vparticle[2] - BaryonField[Vel3Num][cgindex], 2));

  Real CellTemperature = FindAverageTemperatureinRegion(Temperature, xparticle, AccretionRadius);
  if (JeansRefinementColdTemperature > 0)
    CellTemperature = JeansRefinementColdTemperature;
  Real Gcode = GravConst * DensityUnits * TimeUnits * TimeUnits;
  Real cInfinity = sqrt(Gamma * kboltz * CellTemperature / (Mu * mh)) / LengthUnits * TimeUnits;
  FLOAT BondiHoyleRadius = CalculateBondiHoyleRadius(mparticle, vparticle, CellTemperature);

#ifdef DEBUG_AP
  enzo::print("{}:  BondiHoyleRadius = {:e} pc\n", __FUNCTION__,
              BondiHoyleRadius * LengthUnits / pc_cm);
  enzo::print("{}:  AccretionRadius = {:e} pc\n", __FUNCTION__,
              AccretionRadius * LengthUnits / pc_cm);
#endif
  /* Impose a kernel radius that regulates the weighting cells get as a function of radius */
  if (BondiHoyleRadius < CellWidth[0][0] * 4.0) { /* For BHs whose Bondi radius is not resolved */
    *KernelRadius = CellWidth[0][0];
  } else { /* Accrete out to the BH radius */
    *KernelRadius = enzo::max(BondiHoyleRadius, AccretionRadius);
  }

  const enzo::subgrid::GaussianAccretionSphereStats sphere_stats =
      enzo::subgrid::AccumulateGaussianAccretionSphere(
          GridStartIndex, GridEndIndex, GridDimension, CellLeftEdge, CellWidth,
          BaryonField[DensNum], Temperature, xparticle, AccretionRadius, *KernelRadius, CellVolume);
  const FLOAT SumOfWeights = sphere_stats.weight_sum;
  TotalGasMass = sphere_stats.total_gas_mass;
  const Real cg_temp = Temperature[cgindex];
  if (SumOfWeights > FLOAT(0.0)) {
    AverageDensity = static_cast<Real>(sphere_stats.weighted_density_sum / SumOfWeights);
    AverageT = static_cast<Real>(sphere_stats.weighted_temp_sum / SumOfWeights);
  } else {
    AverageDensity = BaryonField[DensNum][cgindex];
    AverageT = cg_temp;
  }
  if (!(AverageT > Real(0.0)))
    AverageT = cg_temp;
  /* Mass-weighted kernel normalization: w_i = (m_i * exp(-r_i^2/r_k^2)) * KernelNormalization
     sums to 1 over all cells in the accretion sphere so sum(dm_i) = mdot * dt. */
  *KernelNormalization =
      (sphere_stats.weighted_density_sum > Real(0.0))
          ? (FLOAT(1.0) / (static_cast<FLOAT>(sphere_stats.weighted_density_sum) *
                           static_cast<FLOAT>(CellVolume)))
          : FLOAT(0.0);
#ifdef DEBUG_AP
  enzo::print("AverageDensity = {:g}\n", AverageDensity);
  enzo::print("AverageTemp    = {:g}\n", AverageT);
#endif
  /* Step 3: Dispatch SmartStarAccretion prescription to compute AccretionRate (code units). */
  Real AccretionRate = 0.0;
  SS->mass_in_accretion_sphere = TotalGasMass / CellVolume;  //convert to density for consistency

  /* 
   * Traditional Bondi-Hoyle Prescription using the formalism
   * presented in Krumholtz et al. (2004)
   * The particle accretes according to the Bondi-Hoyle formula
   * with a density given by the average density within the 
   * accretion radius.
   */
  if (SmartStarAccretion == SPHERICAL_BONDI_HOYLE_FORMALISM ||
      SmartStarAccretion == SPHERICAL_BONDI_HOYLE_FORMALISM_WITH_VORTICITY) {
#ifdef DEBUG_AP
    enzo::print("Doing SPHERICAL_BONDI_HOYLE_FORMALISM, SmartStarAccretion = {}\n",
                SmartStarAccretion);
#endif
    /* Bondi Hoyle */
    AccretionRate = enzo::subgrid::ComputeBondiHoyleAccretionRate(
        AverageDensity, CellWidth[0][0], BondiHoyleRadius, cInfinity, vInfinity);
    /* Include Vorticity component if specified */
    if (SPHERICAL_BONDI_HOYLE_FORMALISM_WITH_VORTICITY == SmartStarAccretion) {
      RhoInfinity = AverageDensity / bondi_alpha(1.2 * CellWidth[0][0] / BondiHoyleRadius);
#ifdef DEBUG_AP
      enzo::print(
          "Doing SPHERICAL_BONDI_HOYLE_FORMALISM_WIDTH_VORTICITY, SmartStarAccretion = {}\n",
          SmartStarAccretion);
#endif
      /* Include Vorticity Component */
      FLOAT vorticity[3] = {0.0, 0.0, 0.0};
      GetVorticityComponent(xparticle, vorticity);
      FLOAT vorticity_krumholz = sqrt(vorticity[0] * vorticity[0] + vorticity[1] * vorticity[1] +
                                      vorticity[2] * vorticity[2]) *
                                 BondiHoyleRadius / cInfinity;
      FLOAT fw = 1.0 / (1 + enzo::pow(vorticity_krumholz, 0.9));
      FLOAT AccretionRate_Vorticity =
          4.0 * M_PI * RhoInfinity * BondiHoyleRadius * BondiHoyleRadius * cInfinity * 0.34 * fw;
      //float AccretionRate_Vorticity =
      //	GetVorticityComponent(BondiHoyleRadius, xparticle, cInfinity, RhoInfinity);
      //printf("AccretionRate_Vorticity = %g\n", AccretionRate_Vorticity);
      AccretionRate = enzo::pow(
          enzo::pow(AccretionRate, -2.0) + enzo::pow(AccretionRate_Vorticity, -2.0), -0.5);
    }
  }

  /* 
   * Viscous Angular momentum prescription from DeBuhr et al. (2010) 
   * The accretion rate onto the Black Hole is calculated by taking into 
   * account the angular momentum transport of gas on scales below the grid scale. 
   */
  if (SmartStarAccretion == VISCOUS_ANGULAR_MOMENTUM_TRANSPORT) {
#ifdef DEBUG_AP
    enzo::print("Doing VISCOUS_ANGULAR_MOMENTUM_TRANSPORT, SmartStarAccretion = {}\n",
                SmartStarAccretion);
#endif
    Real alpha = 0.1;
    Real c_s = sqrt(Gamma * kboltz * AverageT / (Mu * mh)) / LengthUnits * TimeUnits;
    AccretionRate = 3.0 * M_PI * alpha * (c_s * c_s) * (AverageDensity * AccretionRadius) /
                    sqrt(Gcode * AverageDensity * 8.0 +
                         Gcode * (TotalGasMass) / enzo::pow(CellWidth[0][0], 3.0));
  }

  /* 
   * Cen et al. (2011) 
   * A modified accretion rate based on the alpha-disk model of Shakura & Sunyaev (1973)
   * This model is designed to give reduced, physically motivated, accretion rates
   * explaining why BH feedback can not overwhelm a galaxy. 
   */
  if (SmartStarAccretion == ALPHA_DISK_CEN_2012) {
#ifdef DEBUG_AP
    enzo::print("Doing ALPHA_DISK_CEN_2012, SmartStarAccretion = {}\n", SmartStarAccretion);
#endif
    AccretionRate =
        CenAccretionRate(AverageDensity, AccretionRadius, xparticle, vparticle, mparticle);
  }

  /* 
   * Calculate the impact of angular momentum on the accretion flow (Rosas-Guevara (2013) 
   * The accretion rate is reduced when high angular momentum gas is located around the 
   * bondi-hoyle radius. 
   */
  if (SmartStarAccretion == ANGULAR_MOMENTUM_LIMITED_ACCRETION) {
#ifdef DEBUG_AP
    enzo::print("Doing ANGULAR_MOMENTUM_LIMITED_ACCRETION, SmartStarAccretion = {}\n",
                SmartStarAccretion);
#endif
    Real c_s = sqrt(Gamma * kboltz * AverageT / (Mu * mh)) * TimeUnits / LengthUnits;
    Real V_phi = CalculateCirculisationSpeed(Vel1Num, AccretionRadius, xparticle, vparticle);
    /* Bondi Hoyle */
    AccretionRate = enzo::subgrid::ComputeBondiHoyleAccretionRate(
        AverageDensity, CellWidth[0][0], BondiHoyleRadius, cInfinity, vInfinity);
    //printf("AccretionRate = %g\n", AccretionRate);
    //printf("C_VISC = %g C_VISC^{1/3} = %g\t V_phi = %g\t c_s = %g km/s\n",
    //	   C_VISC, POW(C_VISC, 1.0/3.0), V_phi*VelUnits, c_s*VelUnits);
    Real Vphi_CGS = V_phi * VelUnits;
    Real soundspeed = c_s * VelUnits;
    if (enzo::pow(C_VISC, 1.0 / 3.0) * Vphi_CGS > soundspeed) {
      AccretionRate *=
          (enzo::pow(soundspeed / Vphi_CGS, 3.0) / C_VISC);  //Rosas-Guevara et al (2013) Eq. 10
    }
  }

  /*
   * Take the mass flux across the accretion radius 
   * Find the radial velocity of the gas at the accretion radius and 
   * calculate the mass inflow rate. 
   *
   */
  if (SmartStarAccretion == CONVERGING_MASS_FLOW ||
      SmartStarAccretion == CONVERGING_MASS_FLOW_GAUSS) {
#ifdef DEBUG_AP
    enzo::print("Doing CONVERGING_MASS_FLOW, SmartStarAccretion = {}\n", SmartStarAccretion);
#endif
    if (SmartStarAccretion == CONVERGING_MASS_FLOW) {
      AccretionRate = ConvergentMassFlowSurface(DensNum, Vel1Num, AccretionRadius, xparticle,
                                                vparticle, mparticle, Gcode, GENum);
    } else if (SmartStarAccretion == CONVERGING_MASS_FLOW_GAUSS) {
      AccretionRate = ConvergentMassFlowGauss(DensNum, Vel1Num, AccretionRadius, xparticle,
                                              vparticle, mparticle, Gcode, GENum);
    }
    /* Cap to half of available gas in accretion sphere and enforce non-negative rate. */
    if (dtFixed > Real(0.0)) {
      AccretionRate = enzo::max(
          enzo::min(AccretionRate, Real(0.5) * SS->mass_in_accretion_sphere * CellVolume / dtFixed),
          Real(0.0));
    } else {
      AccretionRate = enzo::max(AccretionRate, Real(0.0));
    }
#ifdef DEBUG_AP
    enzo::print("{}: Calculated (mass flux) accretion rate is {:e} Msolar/yr\n", __FUNCTION__,
                AccretionRate * yr_s * MassUnits / (SolarMass * TimeUnits));
#endif
  }

  return AccretionRate;
}

// Compute 3D gas vorticity curl(v) (code inverse-time units) by centered finite
// differences at the cell containing pos (clamped to active grid bounds). Requires
// GridRank == 3 and host-resident BaryonField velocities with >= 1 ghost cell.
int grid::GetVorticityComponent(FLOAT *pos, FLOAT *vorticity) {
  if (GridRank != 3)
    ENZO_FAIL("Devised only for three dimension.");
  int igrid[MAX_DIMENSION], index;
  Real curl_x, curl_y, curl_z;
  int index_yp1, index_ym1, index_zp1, index_zm1;

  FLOAT dx = CellWidth[0][0], dy = CellWidth[1][0], dz = CellWidth[2][0];
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    igrid[dim] = (int)((pos[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
    igrid[dim] = enzo::max(static_cast<int>(0),
                           enzo::min(GridEndIndex[dim] - GridStartIndex[dim], igrid[dim]));
  }
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  /* Find fields: density, total energy, velocity1-3. */

  if (IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  index = ((igrid[2] + GridStartIndex[2]) * GridDimension[1] + igrid[1] + GridStartIndex[1]) *
              GridDimension[0] +
          igrid[0] + GridStartIndex[0];
  index_yp1 =
      ((igrid[2] + GridStartIndex[2]) * GridDimension[1] + igrid[1] + 1 + GridStartIndex[1]) *
          GridDimension[0] +
      igrid[0] + GridStartIndex[0];
  index_ym1 =
      ((igrid[2] + GridStartIndex[2]) * GridDimension[1] + igrid[1] - 1 + GridStartIndex[1]) *
          GridDimension[0] +
      igrid[0] + GridStartIndex[0];
  index_zp1 =
      ((igrid[2] + 1 + GridStartIndex[2]) * GridDimension[1] + igrid[1] + GridStartIndex[1]) *
          GridDimension[0] +
      igrid[0] + GridStartIndex[0];
  index_zm1 =
      ((igrid[2] - 1 + GridStartIndex[2]) * GridDimension[1] + igrid[1] + GridStartIndex[1]) *
          GridDimension[0] +
      igrid[0] + GridStartIndex[0];
  curl_x = Real((0.5 * (BaryonField[Vel3Num][index_yp1] - BaryonField[Vel3Num][index_ym1]) / dy -
                 0.5 * (BaryonField[Vel2Num][index_zp1] - BaryonField[Vel2Num][index_zm1]) / dz));
  curl_y = Real((0.5 * (BaryonField[Vel1Num][index_zp1] - BaryonField[Vel1Num][index_zm1]) / dz -
                 0.5 * (BaryonField[Vel3Num][index + 1] - BaryonField[Vel3Num][index - 1]) / dx));
  curl_z = Real((0.5 * (BaryonField[Vel2Num][index + 1] - BaryonField[Vel2Num][index - 1]) / dx -
                 0.5 * (BaryonField[Vel1Num][index_yp1] - BaryonField[Vel1Num][index_ym1]) / dy));

  vorticity[0] = curl_x;
  vorticity[1] = curl_y;
  vorticity[2] = curl_z;
  return SUCCESS;
}

/*
 * Calculate the black hole accretion rate as per Cen (2012)
 */
Real grid::CenAccretionRate(Real density, FLOAT AccretionRadius, FLOAT *pos, Real *vel,
                            Real mparticle) {
  int index_L = 0;
  int igrid[MAX_DIMENSION], dim = 0;
  double alpha = 0.1, kappa = 0.4, lambda;
  double gas_angmom[] = {0.0, 0.0, 0.0}, total_gas_mass = 0.0, gas_mass = 0.0;
  Real mdot = 0.0;
  FLOAT CellVolume = 1;
  FLOAT delx, dely, delz, velx, vely, velz;

  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    igrid[dim] = (int)((pos[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
    igrid[dim] = enzo::max(static_cast<int>(0),
                           enzo::min(GridEndIndex[dim] - GridStartIndex[dim], igrid[dim]));
  }
  /* Set the units. */
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  /* Find fields: density, total energy, velocity1-3. */

  if (IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  Real Gcode = GravConst * DensityUnits * TimeUnits * TimeUnits;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    CellVolume *= CellWidth[dim][0];  // in code units
  /* Find angular momentum in 27 cells */
  int numcells = 0;
  Real relvel = 0.0, sq_relvel = 0.0;
  for (int kk = -1; kk <= 1; kk++) {
    // relative position
    delz = (CellLeftEdge[2][igrid[2] + kk + GridStartIndex[2]] + 0.5 * CellWidth[2][0] -
            pos[2]);  // in code units

    for (int jj = -1; jj <= 1; jj++) {
      dely = (CellLeftEdge[1][igrid[1] + jj + GridStartIndex[1]] + 0.5 * CellWidth[1][0] -
              pos[1]);  // in code units

      for (int ii = -1; ii <= 1; ii++) {
        delx = (CellLeftEdge[0][igrid[0] + ii + GridStartIndex[0]] + 0.5 * CellWidth[0][0] -
                pos[0]);  // in code units

        index_L = ((igrid[2] + kk + GridStartIndex[2]) * GridDimension[1] + igrid[1] + jj +
                   GridStartIndex[1]) *
                      GridDimension[0] +
                  igrid[0] + ii + GridStartIndex[0];

        gas_mass = BaryonField[DensNum][index_L] * CellVolume;  // in code mass

        // relative velocity
        velx = (BaryonField[Vel1Num][index_L] - vel[0]);  // in code velocity
        vely = (BaryonField[Vel2Num][index_L] - vel[1]);
        velz = (BaryonField[Vel3Num][index_L] - vel[2]);

        // store gas angular momentum in: M * L * L / T
        gas_angmom[0] += gas_mass * (vely * delz - velz * dely);
        gas_angmom[1] += gas_mass * (-velx * delz + velz * delx);
        gas_angmom[2] += gas_mass * (velx * dely - vely * delx);
        total_gas_mass += gas_mass;
        relvel += sqrt(velx * velx + vely * vely + velz * velz);
        sq_relvel += velx * velx + vely * vely + velz * velz;
        numcells++;
      }
    }
  }
  Real mean = relvel / numcells;
  Real variance = enzo::max(Real(0.0), sq_relvel / numcells - mean * mean);
  Real sigmavel = sqrt(variance);
  // specific gas angular momentum in: L * L / T
  if (total_gas_mass <= 0.0 || sigmavel <= TINY_NUMBER || mparticle <= Real(0.0)) {
    return Real(0.0);
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    gas_angmom[dim] /= total_gas_mass;

  // the specific angular momentum in Keplerian orbit in:
  //

  double Keplerian_angmom = Gcode * mparticle / sigmavel;

  // now lambda = the ratio of specific angular momentum (the real vs. the Keplerian orbit)
  lambda = enzo::max(fabs(gas_angmom[2]) / Keplerian_angmom, 1.0e-4);

  enzo::print(stdout,
              "Star::CalculateMassAccretion: method=7: lambda = {:g}, gas_angmom[2] = {:g}, "
              "Keplerian_angmom = {:g}\n",
              lambda, gas_angmom[2], Keplerian_angmom);

  // Calculate accretion rate in Msun/s
  // mdot = 3pi*alpha * c_s^2 * Sigma / Omega
  //      = 3^(4/3)/4^(1/3) * pi * (3*k_b/m_h)^(4/3) * (3*kappa/(16*sigma_SB*G))^(1/3) * alpha^(4/3) *
  //        M^(-1/3) * Sigma^(5/3) * R * lambda^(-4/3)
  /* This needs to be cgs now */
  mdot = pow(3.0, 4.0 / 3.0) / pow(4.0, 1.0 / 3.0) * enzo::phys::pi *
         pow(3.0 * kboltz / mh, 4.0 / 3.0) *
         pow(3.0 * kappa / 16.0 / enzo::phys::sigma_sb / GravConst, 1.0 / 3.0) *
         pow(alpha, 4.0 / 3.0) * pow(mparticle * MassUnits, -1.0 / 3.0) *
         pow(density * DensityUnits * CellWidth[0][0] * LengthUnits, 5.0 / 3.0) * AccretionRadius *
         LengthUnits * pow(lambda, -4.0 / 3.0);

  //    if (mdot > 0.0) {
  // 	fprintf(stdout, "BH Accretion[%" ISYM"]: time = %" FSYM", mdot = %" GSYM" Msun/yr, "
  // 		"M_BH = %lf Msun, rho = %" GSYM" g/cm3, c_s = %" GSYM" cm/s, T = %" GSYM" K\n",
  // 		Identifier, time, mdot*yr, Mass, density*DensityUnits, c_s, temperature[index]);
  //	this->PrintInfo();
  //    }
  return mdot * TimeUnits / MassUnits;  //units = code units
}

/* 
 * If requested, adandon Bondi-Hoyle formalism and
 * just use the actual converging mass into the cell to calculate mdot 
 * We just calculate the mass flux through the accretion radius of the black hole
 * This follows prescriptions used by other authors e.g. Bleuer et al. 2015
 */
Real grid::ConvergentMassFlowSurface(int DensNum, int Vel1Num, FLOAT AccretionRadius, FLOAT *pos,
                                     Real *vel, Real SSmass, Real Gcode, int GENum) {
  int numincells = 0, numoutcells = 0;
  Real mdot = 0.0;
  const Real epsilon = AccretionRadius * 0.1;
  const FLOAT rinner = AccretionRadius - epsilon;
  const FLOAT router = AccretionRadius;
  int DensNumLocal = 0, GENumLocal = 0, TENumLocal = 0;
  int Vel1Local = 0, Vel2Local = 0, Vel3Local = 0;
  if (this->IdentifyPhysicalQuantities(DensNumLocal, GENumLocal, Vel1Local, Vel2Local, Vel3Local,
                                       TENumLocal) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  Real *density = BaryonField[DensNum];
  Real *gasvelx = BaryonField[Vel1Local];
  Real *gasvely = BaryonField[Vel2Local];
  Real *gasvelz = BaryonField[Vel3Local];
  // Accumulate inward radial mass flux (v_rel . r_hat < 0) across cells in [rinner, router].
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      int index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        FLOAT relx = pos[0] - (CellLeftEdge[0][i] + 0.5 * CellWidth[0][i]);
        FLOAT rely = pos[1] - (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]);
        FLOAT relz = pos[2] - (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]);
        FLOAT radius2 = enzo::pow(relx, 2) + enzo::pow(rely, 2) + enzo::pow(relz, 2);
        if ((router * router) > radius2 && (rinner * rinner) < radius2) {
          FLOAT relposmag = sqrt(radius2);
          FLOAT relpos[3] = {relx / relposmag, rely / relposmag, relz / relposmag};
          FLOAT vrel[3] = {vel[0] - gasvelx[index], vel[1] - gasvely[index],
                           vel[2] - gasvelz[index]};
          FLOAT radialvelocity = (vrel[0] * relpos[0] + vrel[1] * relpos[1] + vrel[2] * relpos[2]);
          Real accrate = 0.0;
          if (radialvelocity < 0) {
#if USEBOUNDEDNESS
            if (SSmass > Real(0.0)) {
              Real ke =
                  pow(gasvelx[index], 2.0) + pow(gasvely[index], 2.0) + pow(gasvelz[index], 2.0);
              Real te = BaryonField[GENum][index];
              FLOAT dist = sqrt(radius2);
              Real ge = Gcode * SSmass / dist;
              if (ke + te - ge < 0) { /* Only add if we are bound */
                continue;
              }
            }
#endif
            numincells++;
            accrate = density[index] * relposmag * relposmag * radialvelocity;
          } else {
            numoutcells++;
          }
          mdot += accrate;
        }
      }
    }
  }
  const int total_shell_cells = numincells + numoutcells;
  if (total_shell_cells > 0) {
    mdot = fabs(4.0 * M_PI * mdot) / static_cast<Real>(total_shell_cells);
  } else {
    mdot = Real(0.0);
  }
#ifdef DEBUG_AP
  enzo::print("{}: Num InFlow cells = {}\t Num OutflowCells = {}\t mdot = {:e}\n", __FUNCTION__,
              numincells, numoutcells, mdot);
#endif
  return mdot;
}

/*
 * Similar to ConvergentMassFlowSurface, compute the inward mass flux using
 * Gauss's divergence theorem: Mdot = -integral div(rho * (v_gas - v_star)) dV.
 */
Real grid::ConvergentMassFlowGauss(int DensNum, int Vel1Num, FLOAT AccretionRadius, FLOAT *pos,
                                   Real *vel, Real /*SSmass*/, Real /*Gcode*/, int /*GENum*/) {
#ifdef DEBUG_AP
  int numincells = 0, numoutcells = 0;
#endif
  Real mdot = 0.0;
  Real dx_inv[MAX_DIMENSION] = {Real(0.0), Real(0.0), Real(0.0)};
  Real twodx_inv[MAX_DIMENSION] = {Real(0.0), Real(0.0), Real(0.0)};
  for (int dim = 0; dim < GridRank; dim++) {
    dx_inv[dim] = Real(1.0) / static_cast<Real>(CellWidth[dim][0]);
    twodx_inv[dim] = Real(0.5) * dx_inv[dim];
  }
  const Real CellVolume = enzo::subgrid::ComputeGridCellVolume(GridRank, CellWidth);
  const FLOAT raccr2 = AccretionRadius * AccretionRadius;
  int DensNumLocal = 0, GENumLocal = 0, TENumLocal = 0;
  int Vel1Local = 0, Vel2Local = 0, Vel3Local = 0;
  if (this->IdentifyPhysicalQuantities(DensNumLocal, GENumLocal, Vel1Local, Vel2Local, Vel3Local,
                                       TENumLocal) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  const int vel_fields[MAX_DIMENSION] = {Vel1Local, Vel2Local, Vel3Local};
  Real *density = BaryonField[DensNum];
  const int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};
  const bool is_zeus = (HydroMethod == Zeus_Hydro);

  // Integrate -div(rho * (v_gas - v_star)) over active cells inside AccretionRadius.
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    const FLOAT relz = pos[2] - (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]);
    const FLOAT relz2 = relz * relz;
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      const FLOAT rely = pos[1] - (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]);
      const FLOAT relyz2 = rely * rely + relz2;
      int index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        const FLOAT relx = pos[0] - (CellLeftEdge[0][i] + 0.5 * CellWidth[0][i]);
        const FLOAT radius2 = relx * relx + relyz2;
        if (radius2 < raccr2) {
          Real divrhov = 0.0;
          // Use face-centered mass fluxes for staggered Zeus_Hydro, else centered differences.
          for (int dim = 0; dim < GridRank; dim++) {
            const Real *vfield = BaryonField[vel_fields[dim]];
            if (is_zeus) {
              const Real rho_m = Real(0.5) * (density[index - offset[dim]] + density[index]);
              const Real rho_p = Real(0.5) * (density[index] + density[index + offset[dim]]);
              const Real dvm = vfield[index] - vel[dim];
              const Real dvp = vfield[index + offset[dim]] - vel[dim];
              divrhov += (rho_p * dvp - rho_m * dvm) * dx_inv[dim];
            } else {
              const Real dvm = vfield[index - offset[dim]] - vel[dim];
              const Real dvp = vfield[index + offset[dim]] - vel[dim];
              divrhov += (density[index + offset[dim]] * dvp - density[index - offset[dim]] * dvm) *
                         twodx_inv[dim];
            }
          }
          mdot -= divrhov;  // positive for inward (converging) mass flux
#ifdef DEBUG_AP
          numincells++;
#endif
        }
#ifdef DEBUG_AP
        else {
          numoutcells++;
        }
#endif
      }
    }
  }

  mdot *= CellVolume;
#ifdef DEBUG_AP
  enzo::print("{}: Num InFlow cells = {}\t Num OutflowCells = {}\t mdot = {:e}\n", __FUNCTION__,
              numincells, numoutcells, mdot);
#endif
  return mdot;
}

/*
 * Calculate and return the average tangential velocity at the 
 * accretion radius.
 */
Real grid::CalculateCirculisationSpeed(int Vel1Num, FLOAT AccretionRadius, FLOAT *pos, Real *vel) {
  int numcells = 0;
  FLOAT total_vorticity[3] = {0.0, 0.0, 0.0};
  Real epsilon = AccretionRadius * 0.02;
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        FLOAT relx = (CellLeftEdge[0][i] + 0.5 * CellWidth[0][i]) - pos[0];
        FLOAT rely = (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]) - pos[1];
        FLOAT relz = (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]) - pos[2];
        FLOAT radius2 = enzo::pow(relx, 2) + enzo::pow(rely, 2) + enzo::pow(relz, 2);
        if ((AccretionRadius * AccretionRadius) > radius2 &&
            ((AccretionRadius - epsilon) * (AccretionRadius - epsilon)) < radius2) {
          /* Tangential velocity = (v x r)/|r^2| */
          FLOAT cellpos[3] = {pos[0] + relx, pos[1] + rely, pos[2] + relz};
          FLOAT vorticity[3] = {0.0, 0.0, 0.0};
          GetVorticityComponent(cellpos, vorticity);
          //tang_vel += sqrt(vrel[0]*vrel[0] + vrel[1]*vrel[1] + vrel[2]*vrel[2] -
          //		  radialvelocity*radialvelocity);
          total_vorticity[0] += vorticity[0];
          total_vorticity[1] += vorticity[1];
          total_vorticity[2] += vorticity[2];
          numcells++;
          //printf("%s: numcells = %" ISYM "\t relpos = (%g, %g, %g)\n", __FUNCTION__, numcells, relpos[0], relpos[1], relpos[2]);
          //printf("%s: vorticty = (%g, %g, %g)\n", __FUNCTION__, vorticity[0], vorticity[1], vorticity[2]);
        }
      }
    }
  }
  if (numcells == 0)
    return 0.0;
  total_vorticity[0] /= numcells;
  total_vorticity[1] /= numcells;
  total_vorticity[2] /= numcells;
  //return tang_vel/numcells;
  FLOAT totalvortmag =
      sqrt(total_vorticity[0] * total_vorticity[0] + total_vorticity[1] * total_vorticity[1] +
           total_vorticity[2] * total_vorticity[2]);

  return totalvortmag * AccretionRadius;
}

// Compute the Bondi-Hoyle radius G*M/(c_inf^2 + v_inf^2) in code length units from
// particle mass mparticle (code mass), velocity vparticle (code velocity), and
// CellTemperature (K, overridden by JeansRefinementColdTemperature if positive),
// using the grid center cell velocity for v_inf. Requires host-resident BaryonField.
FLOAT grid::CalculateBondiHoyleRadius(Real mparticle, Real *vparticle, Real CellTemperature) {
  const int cindex0 = (GridEndIndex[0] - GridStartIndex[0]) / 2 + GridStartIndex[0];
  const int cindex1 = (GridEndIndex[1] - GridStartIndex[1]) / 2 + GridStartIndex[1];
  const int cindex2 = (GridEndIndex[2] - GridStartIndex[2]) / 2 + GridStartIndex[2];
  const int cgindex = GRIDINDEX_NOGHOST(cindex0, cindex1, cindex2);
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  /* Get indices in BaryonField for density, internal energy, thermal energy,
   * velocity */
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Estimate the relative velocity */
  Real vInfinity = sqrt(pow(vparticle[0] - BaryonField[Vel1Num][cgindex], 2) +
                        pow(vparticle[1] - BaryonField[Vel2Num][cgindex], 2) +
                        pow(vparticle[2] - BaryonField[Vel3Num][cgindex], 2));

  if (JeansRefinementColdTemperature > 0)
    CellTemperature = JeansRefinementColdTemperature;

  Real cInfinity = sqrt(Gamma * kboltz * CellTemperature / (Mu * mh)) / LengthUnits * TimeUnits;
  Real Gcode = GravConst * DensityUnits * TimeUnits * TimeUnits;
#ifdef DEBUG_AP
  enzo::print("{}: vInfinity = {:f} km/s\n", __FUNCTION__,
              (vInfinity * LengthUnits / TimeUnits) / 1e5);
  enzo::print("{}: cInfinity = {:f} km/s\n", __FUNCTION__,
              (cInfinity * LengthUnits / TimeUnits) / 1e5);
  enzo::print("{}: CellTemperature = {:f} K\n", __FUNCTION__, CellTemperature);
  enzo::print("{}: Celllength = {:e} pc\n", __FUNCTION__, CellWidth[0][0] * LengthUnits / pc_cm);
#endif
  return enzo::subgrid::ComputeBondiHoyleRadius(Gcode, mparticle, vInfinity, cInfinity);
}
