/***********************************************************************
/
/ Smart Star Particle
/ Author: John Regan
/         Based on previous active particle code from many authors
/ Date: Early 2017
/
************************************************************************/

#include "ActiveParticle_SmartStar.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include "phys_constants.h"
#include "ActiveParticle.h"
#include "EnzoChemicalRegistry.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"
#include "StarTypeDescriptors.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "star/DcbhSvmClassifier.h"
#include "star/IndividualStarFeedback.h"
#include "star/IndividualStarParams.h"
#include "star/StellarYieldTables.h"
#ifdef USE_GRACKLE
#include "GrackleSupport.h"
#endif
#ifdef TRANSFER
#include "RadiationSource.h"
#endif
#define SSDEBUG 0
#define SSDEBUG_TOTALMASS 0

#define DYNAMIC_ACCRETION_RADIUS 0
#define BONDIHOYLERADIUS 0
#define MINIMUMPOTENTIAL 1
#define CALCDIRECTPOTENTIAL 0
#define JEANSREFINEMENT 1
#define GRAVENERGY 0
#define MASSTHRESHOLDCHECK 1
#define JEANSLENGTHCALC 1
#define MASSTHRESHOLD 0.1  // Msolar in grid
#define COOLING_TIME 0
#define JEANS_FACTOR 2

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class SmartStarGrid : private grid {
  friend class ActiveParticleType_SmartStar;
};

/* Note that we only refer to SmartStarGrid here.
 * Given a grid object, we static cast to get this:
 *
 *    SmartStarGrid *thisgrid =
 *      static_cast<SmartStarGrid *>(thisgrid_orig); */
Real ActiveParticleType_SmartStar::EjectedMassThreshold = FLOAT_UNDEFINED;
double ActiveParticleType_SmartStar::LuminosityPerSolarMass = FLOAT_UNDEFINED;
int ActiveParticleType_SmartStar::RadiationSEDNumberOfBins = INT_UNDEFINED;
Real *ActiveParticleType_SmartStar::RadiationEnergyBins = NULL;
Real *ActiveParticleType_SmartStar::RadiationSED = NULL;
int ActiveParticleType_SmartStar::FeedbackDistRadius = INT_UNDEFINED;
int ActiveParticleType_SmartStar::FeedbackDistTotalCells = INT_UNDEFINED;
int ActiveParticleType_SmartStar::FeedbackDistCellStep = INT_UNDEFINED;
Real GetStellarRadius(Real cmass, Real accrate);
int SmartStarPopIII_IMFInitialize(void);
// Initializes SmartStar static thresholds, SED array storage, and feedback distribution
// settings, enables particle-mass refinement flagging, registers all SmartStar attribute
// handlers, and initializes the Pop III IMF when enabled. Called on every rank at startup.
int ActiveParticleType_SmartStar::InitializeParticleType() {
  EjectedMassThreshold = 1.0;
  RadiationSEDNumberOfBins = NUMRADIATIONBINS;
  RadiationEnergyBins = new Real[RadiationSEDNumberOfBins];
  RadiationSED = new Real[RadiationSEDNumberOfBins];
  FeedbackDistRadius = StarFeedbackDistRadius;
  FeedbackDistCellStep = StarFeedbackDistCellStep;

#if SSDEBUG
  enzo::print("{}: Initialising SmartStar\n", __FUNCTION__);
#endif

  // Need to turn on particle mass flagging if it isn't already turned on.
  ActiveParticleType::EnableParticleMassRefinement();

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_SmartStar ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  ah.push_back(new Handler<ap, FLOAT, &ap::AccretionRadius>("AccretionRadius"));
  ah.push_back(new Handler<ap, int, &ap::ParticleClass>("ParticleClass"));
  ah.push_back(new Handler<ap, double, &ap::RadiationLifetime>("RadiationLifetime"));
  ah.push_back(new Handler<ap, double, &ap::StellarAge>("StellarAge"));
  ah.push_back(new Handler<ap, Real, &ap::NotEjectedMass>("NotEjectedMass"));
  ah.push_back(new Handler<ap, Real, &ap::MassToBeEjected>("MassToBeEjected"));
  ah.push_back(new Handler<ap, Real, &ap::eta_disk>("eta_disk"));
  ah.push_back(new Handler<ap, Real, &ap::beta_jet>("beta_jet"));
  ah.push_back(new Handler<ap, Real, &ap::InfluenceRadius>("InfluenceRadius"));
  ah.push_back(new Handler<ap, Real, &ap::epsilon_deltat>("epsilon_deltat"));
  ah.push_back(new Handler<ap, Real, &ap::mass_in_accretion_sphere>("mass_in_accretion_sphere"));
  ah.push_back(
      new ArrayHandler<ap, Real, MAX_DIMENSION, &ap::Accreted_angmom>("Accreted_angmom", 0));
  ah.push_back(new VectorHandler<ap, Real, &ap::AccretionRate>("AccretionRate", 0));
  ah.push_back(new VectorHandler<ap, Real, &ap::AccretionRateTime>("AccretionRateTime", 0));
  ah.push_back(new Handler<ap, int, &ap::TimeIndex>("TimeIndex"));
  ah.push_back(new Handler<ap, Real, &ap::oldmass>("oldmass"));
  ah.push_back(new Handler<ap, Real, &ap::SMSEjectedMass>("SMSEjectedMass"));

  if (PopIIIInitialMassFunction)
    SmartStarPopIII_IMFInitialize();

  if (SmartStarSVMSeeding > 0) {
    if (SmartStarSVMModelFile == nullptr || SmartStarSVMModelFile[0] == '\0' ||
        SmartStarSVMSubset == nullptr || SmartStarSVMSubset[0] == '\0') {
      ENZO_FAIL(
          "SmartStarSVMSeeding > 0 requires non-empty SmartStarSVMModelFile and "
          "SmartStarSVMSubset.");
    }
    enzo::star::DcbhSvmModelSet::instance().ensure_loaded(SmartStarSVMModelFile,
                                                          SmartStarSVMSubset);
  }
  if (SmartStarSMSWindFeedback > 0) {
    if (SmartStarSMSYieldsFilename == nullptr || SmartStarSMSYieldsFilename[0] == '\0') {
      ENZO_FAIL("SmartStarSMSWindFeedback > 0 requires non-empty SmartStarSMSYieldsFilename.");
    }
    enzo::star::StellarYieldTableSet::instance().ensure_sms_loaded(SmartStarSMSYieldsFilename);
  }

  if (debug) {
    enzo::print("SmartStar Initialisation complete\n");
    fflush(stdout);
  }
  return SUCCESS;
}

// Purpose: Evaluates SmartStar formation criteria across cells on MaximumRefinementLevel
// and inserts tagged candidate particles (BirthTime = FLOAT_UNDEFINED, Mass = 0) whose
// gas drain and birth-time finalization occur in RemoveMassFromGridAfterFormation.
//
// Governing Physics & Equations:
//   - Jeans density: rho_J = 1.01 * (Gamma*pi*k_B*T) / (mu*m_H*G*(JEANS_FACTOR*dx)^2),
//     converted to code units and combined via min(BaseDensityThreshold, rho_J).
//   - Converging flow: all three axial velocity differences <= 0 (forward for Zeus).
//   - Excess mass threshold >= MASSTHRESHOLD (0.1 Msun) and local gravitational potential
//     minimum within one Jeans length (ComputeJeansLengthCGS / LengthUnits).
//   - Classification: POPII (Z > Z_crit), SMS (Gauss Mdot > 10 * CRITICAL_ACCRETION_RATE
//     and dx < SMS_RESOLUTION pc), or POPIII (f_H2 > PopIIIH2CriticalFraction).
//
// Algorithm Steps:
//   Step 1: Guard MaximumRefinementLevel, pull baryons read-only, compute unit factors.
//   Step 2: Check Jeans/base overdensity threshold and negative 3D velocity divergence.
//   Step 3: Check excess cell mass and local potential minimum over one Jeans length.
//   Step 4: Compute Gauss converging accretion rate, classify star, and spawn candidate.
//
// Residency & Invariants:
//   - Read-only host baryon access; never mutates grid density or velocities directly.
//   - Potential field uses pooled ScratchScope memory when absent from BaryonField.
int ActiveParticleType_SmartStar::EvaluateFormation(grid *thisgrid_orig,
                                                    ActiveParticleFormationData &data) {
  // No need to do the rest if we're not on the maximum refinement level.
  if (data.level != MaximumRefinementLevel)
    return SUCCESS;

  // Step 1: Pull baryons (and particles when SVM seeding reads enclosed particles) to host.
  SmartStarGrid *thisGrid = static_cast<SmartStarGrid *>(thisgrid_orig);
  const auto host_mask = (SmartStarSVMSeeding > 0)
                             ? (enzo::target::kBaryons | enzo::target::kParticles)
                             : enzo::target::kBaryons;
  thisGrid->RequireOnHost(host_mask, enzo::target::AccessMode::kReadOnly);

  int i, j, k, index, method;

  Real *density = thisGrid->BaryonField[data.DensNum];

  Real *velx = thisGrid->BaryonField[data.Vel1Num];
  Real *vely = thisGrid->BaryonField[data.Vel2Num];
  Real *velz = thisGrid->BaryonField[data.Vel3Num];
  Real divx = 0.0, divy = 0.0, divz = 0.0;
  Real JeansDensityUnitConversion = (Gamma * pi * kboltz) / (Mu * mh * GravConst);
  Real CellTemperature = 0;
  Real JeansDensity = 0;
  const Real BaseDensityThreshold =
      ActiveParticleDensityThreshold * mh / data.DensityUnits;  // in code density
  Real ExtraDensity = 0;
  Real TotalMass = 0.0;
  int GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                          thisGrid->GridDimension[2]};
  Real ConverttoSolar = data.DensityUnits * enzo::pow(data.LengthUnits, 3.0) / SolarMass;
  FLOAT dx = thisGrid->CellWidth[0][0];
  const FLOAT dx_pc = dx * data.LengthUnits / pc_cm;  // in pc

  bool HasMetalField = (data.MetalNum != -1 || data.ColourNum != -1);
  const int kdissH2INum = (SmartStarSVMSeeding > 0) ? FindField(kdissH2I, thisGrid->FieldType,
                                                                thisGrid->NumberOfBaryonFields)
                                                    : -1;
  const int ss_enabled_id =
      (SmartStarSVMSeeding > 0) ? ActiveParticleType_SmartStar().GetEnabledParticleID() : -1;
  bool JeansRefinement = false;
  bool CalculatePotential = false;
  Real *PotentialField = NULL;
  enzo::ScratchScope pot_scratch;
#if CALCDIRECTPOTENTIAL
  CalculatePotential = true;
#else
  if (data.GravPotentialNum >= 0) {
    PotentialField = thisGrid->BaryonField[data.GravPotentialNum];
  }
#endif

  const int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  // determine refinement criteria
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }
#if MASSTHRESHOLDCHECK
  thisGrid->CalculateJeansMass(data.DensNum, data.Temperature, data.DensityUnits);  // In Msolar
#endif

  for (k = thisGrid->GridStartIndex[2]; k <= thisGrid->GridEndIndex[2]; k++) {
    for (j = thisGrid->GridStartIndex[1]; j <= thisGrid->GridEndIndex[1]; j++) {
      for (i = thisGrid->GridStartIndex[0]; i <= thisGrid->GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        Real DensityThreshold = BaseDensityThreshold;
        // If no more room for particles, throw an ENZO_FAIL
        if (data.NumberOfNewParticles >= data.MaxNumberOfNewParticles)
          return FAIL;

        // Step 2: Check Jeans condition or base overdensity ceiling and converging flow.
#if JEANSREFINEMENT
        if (JeansRefinement) {
          CellTemperature = (JeansRefinementColdTemperature > 0) ? JeansRefinementColdTemperature
                                                                 : data.Temperature[index];
          const int JeansFactor = JEANS_FACTOR;
          JeansDensity = JeansDensityUnitConversion * 1.01 * CellTemperature /
                         enzo::pow(data.LengthUnits * dx * JeansFactor, 2);

          JeansDensity /= data.DensityUnits;
          DensityThreshold = enzo::min(DensityThreshold, JeansDensity);
        }
        if (DensityThreshold == huge_number)
          ENZO_VFAIL(
              "Error in Accreting Particles: DensityThreshold = huge_number! \nJeansDensity = {} "
              "\ndata.DensityUnits = {} \nCellTemperature = {} \n",
              enzo::full_prec(JeansDensity), enzo::full_prec(data.DensityUnits),
              enzo::full_prec(CellTemperature));
#endif

        if (density[index] <= DensityThreshold)
          continue;

        /* 3. Negative divergence: For ZEUS, the velocities are
           face-centered, and all of the other routines have
           cell-centered velocities. */

        if (HydroMethod == Zeus_Hydro) {
          divx = velx[index + offset[0]] - velx[index];
          divy = vely[index + offset[1]] - vely[index];
          divz = velz[index + offset[2]] - velz[index];
        } else {
          divx = velx[index + offset[0]] - velx[index - offset[0]];
          divy = vely[index + offset[1]] - vely[index - offset[1]];
          divz = velz[index + offset[2]] - velz[index - offset[2]];
        }
        /* All three components must be negative to pass the test */
        if (divx > 0.0 || divy > 0.0 || divz > 0.0)
          continue;

        FLOAT centralpos[MAX_DIMENSION] = {
            thisGrid->CellLeftEdge[0][i] + static_cast<FLOAT>(0.5) * thisGrid->CellWidth[0][i],
            thisGrid->CellLeftEdge[1][j] + static_cast<FLOAT>(0.5) * thisGrid->CellWidth[1][j],
            thisGrid->CellLeftEdge[2][k] + static_cast<FLOAT>(0.5) * thisGrid->CellWidth[2][k]};

#if COOLING_TIME
        // 4. t_cool < t_freefall (skip if T > 11000 K)
        Real dtot = (density[index] + data.DarkMatterDensity[index]) * data.DensityUnits;
        Real tdyn = sqrt(3.0 * M_PI / 32.0 / GravConst / dtot) / data.TimeUnits;
        if (tdyn < data.CoolingTime[index] && data.Temperature[index] > 1.1e4)
          continue;
#endif
        // Step 3: Verify excess cell mass above threshold and local potential minimum.
#if MASSTHRESHOLDCHECK
        ExtraDensity = density[index] - DensityThreshold;
        TotalMass = ExtraDensity * dx * dx * dx;
        if (TotalMass * ConverttoSolar < (double)MASSTHRESHOLD) {
          continue;
        }
#endif
#if MINIMUMPOTENTIAL
        if (CalculatePotential || PotentialField == NULL) {
          const int size = thisGrid->GetGridSize();
          PotentialField = pot_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
          thisGrid->CalculatePotentialField(PotentialField, data.DensNum, data.DensityUnits,
                                            data.TimeUnits, data.LengthUnits);
          CalculatePotential = false;
        }
        /* 4. Gravitational Minimum Check over a Jeans Length. */
        const Real T_jeans =
            (CellTemperature > Real(0.0)) ? CellTemperature : data.Temperature[index];
        const double JLength =
            enzo::subgrid::ComputeJeansLengthCGS(T_jeans, density[index], data.DensityUnits) /
            data.LengthUnits;
        const Real GravitationalMinimum =
            thisGrid->FindMinimumPotential(centralpos, static_cast<FLOAT>(JLength), PotentialField);
        if (PotentialField[index] > GravitationalMinimum) {
          continue;
        }
#endif
#if GRAVENERGY
        /* 5. Jeans Instability & Bound State Check */
        Real ThermalEnergy =
            thisGrid->FindTotalThermalEnergy(centralpos, LinkingLength * dx, data.GENum);
        Real CalcTotalEnergy =
            thisGrid->FindTotalEnergy(centralpos, LinkingLength * dx, data.TENum);
        Real GravitationalEnergy = gpot[index];
        if (fabs(GravitationalEnergy) <= 2 * ThermalEnergy)
          continue;
        Real KineticEnergy = thisGrid->FindTotalKineticEnergy(
            centralpos, LinkingLength * dx, data.DensNum, data.Vel1Num, data.Vel2Num, data.Vel3Num);
        if (KineticEnergy + ThermalEnergy + GravitationalEnergy >= 0.0)
          continue;
#endif

        // Step 4: Measure Gauss converging inflow, classify star type, and spawn candidate.
        Real cellvel[MAX_DIMENSION] = {velx[index], vely[index], velz[index]};
        if (HydroMethod == Zeus_Hydro) {
          cellvel[0] = Real(0.5) * (velx[index] + velx[index + offset[0]]);
          cellvel[1] = Real(0.5) * (vely[index] + vely[index + offset[1]]);
          cellvel[2] = Real(0.5) * (velz[index] + velz[index + offset[2]]);
        }
        const Real accrate = thisGrid->ConvergentMassFlowGauss(
            data.DensNum, data.Vel1Num, dx * ACCRETIONRADIUS, centralpos, cellvel, -1, -1, -1);

        /* Classify candidate star particle: POPII, SMS (accr or SVM), or POPIII. */
        int stellar_type = -99999;
        if (HasMetalField && data.TotalMetals[index] > PopIIIMetalCriticalFraction) {
          stellar_type = POPII;
        } else if (SmartStarSVMSeeding > 0 && dx_pc < SMS_RESOLUTION) {
          // Verify preloaded SVM classifier without collective MPI or mutation inside OpenMP.
          const enzo::star::DcbhSvmModel *svm =
              (SmartStarSVMModelFile != nullptr && SmartStarSVMSubset != nullptr)
                  ? enzo::star::DcbhSvmModelSet::instance().find_loaded(SmartStarSVMModelFile,
                                                                        SmartStarSVMSubset)
                  : nullptr;
          if (svm == nullptr) {
            return FAIL;
          }

          // Compute central thermodynamic state and local aperture geometry in CGS.
          // ConvergentMassFlowGauss returns positive inflow (-integral div(rho*(v-v*)) dV > 0),
          // matching the positive-inflow convention of pries_wise_2026_svm.h5.
          const double r_ap_code =
              static_cast<double>(SmartStarSVMApertureRadiusPc) * pc_cm / data.LengthUnits;
          const double r_ap_cgs = static_cast<double>(SmartStarSVMApertureRadiusPc) * pc_cm;
          const double cell_vol_cgs = std::pow(static_cast<double>(dx) * data.LengthUnits, 3.0);
          const double d_rho = static_cast<double>(density[index]) * data.DensityUnits;
          const double d_temp = static_cast<double>(
              (CellTemperature > Real(0.0)) ? CellTemperature : data.Temperature[index]);
          const double d_z = HasMetalField ? static_cast<double>(data.TotalMetals[index]) : 0.0;
          const double d_h2 =
              (data.H2Fraction != NULL) ? static_cast<double>(data.H2Fraction[index]) : 0.0;
          const double d_mdot_gs =
              static_cast<double>(accrate) *
              (data.DensityUnits * std::pow(data.LengthUnits, 3.0) / data.TimeUnits);

          double sum_vol_cgs = 0.0;
          double sum_m_gas = 0.0;
          double sum_m_dm = 0.0;
          double sum_m_star = 0.0;
          double sum_vr_m = 0.0;
          double sum_v2_m = 0.0;
          double sum_rx_m = 0.0;
          double sum_ry_m = 0.0;
          double sum_rz_m = 0.0;
          double sum_jvec_gas[3] = {0.0, 0.0, 0.0};
          double sum_vx = 0.0;
          double sum_vy = 0.0;
          double sum_vz = 0.0;
          const int nx = thisGrid->GridDimension[0];
          const int ny = thisGrid->GridDimension[1];
          const int span =
              std::max(1, static_cast<int>(std::ceil(r_ap_code / static_cast<double>(dx))));
          const int i0 = std::max(thisGrid->GridStartIndex[0], i - span);
          const int i1 = std::min(thisGrid->GridEndIndex[0], i + span);
          const int j0 = std::max(thisGrid->GridStartIndex[1], j - span);
          const int j1 = std::min(thisGrid->GridEndIndex[1], j + span);
          const int k0 = std::max(thisGrid->GridStartIndex[2], k - span);
          const int k1 = std::min(thisGrid->GridEndIndex[2], k + span);
          const double r_ap_sq = r_ap_code * r_ap_code;
          const double v_unit_cgs = data.LengthUnits / data.TimeUnits;
          const bool is_zeus = (HydroMethod == Zeus_Hydro);

          // Integrate enclosed gas and dark-matter moments on thisGrid (including r2 == 0).
          for (int kk = k0; kk <= k1; ++kk) {
            const double dz_c =
                (thisGrid->CellLeftEdge[2][kk] + 0.5 * thisGrid->CellWidth[2][kk]) - centralpos[2];
            for (int jj = j0; jj <= j1; ++jj) {
              const double dy_c =
                  (thisGrid->CellLeftEdge[1][jj] + 0.5 * thisGrid->CellWidth[1][jj]) -
                  centralpos[1];
              for (int ii = i0; ii <= i1; ++ii) {
                const double dx_c =
                    (thisGrid->CellLeftEdge[0][ii] + 0.5 * thisGrid->CellWidth[0][ii]) -
                    centralpos[0];
                const double r2 = dx_c * dx_c + dy_c * dy_c + dz_c * dz_c;
                if (r2 > r_ap_sq) {
                  continue;
                }
                const int idx_s = (kk * ny + jj) * nx + ii;
                const double mg =
                    static_cast<double>(density[idx_s]) * data.DensityUnits * cell_vol_cgs;
                const double vx_code = is_zeus
                                           ? (0.5 * (static_cast<double>(velx[idx_s]) +
                                                     static_cast<double>(velx[idx_s + offset[0]])))
                                           : static_cast<double>(velx[idx_s]);
                const double vy_code = is_zeus
                                           ? (0.5 * (static_cast<double>(vely[idx_s]) +
                                                     static_cast<double>(vely[idx_s + offset[1]])))
                                           : static_cast<double>(vely[idx_s]);
                const double vz_code = is_zeus
                                           ? (0.5 * (static_cast<double>(velz[idx_s]) +
                                                     static_cast<double>(velz[idx_s + offset[2]])))
                                           : static_cast<double>(velz[idx_s]);
                const double vx = (vx_code - static_cast<double>(cellvel[0])) * v_unit_cgs;
                const double vy = (vy_code - static_cast<double>(cellvel[1])) * v_unit_cgs;
                const double vz = (vz_code - static_cast<double>(cellvel[2])) * v_unit_cgs;
                const double r_cgs = std::sqrt(r2) * data.LengthUnits;
                const double rx = dx_c * data.LengthUnits;
                const double ry = dy_c * data.LengthUnits;
                const double rz = dz_c * data.LengthUnits;
                const double vr = (r_cgs > 0.0) ? ((rx * vx + ry * vy + rz * vz) / r_cgs) : 0.0;
                // Accumulate enclosed gas/DM mass, radial velocity, dispersion, and COM moments.
                sum_vol_cgs += cell_vol_cgs;
                sum_m_gas += mg;
                if (data.DarkMatterDensity != NULL) {
                  sum_m_dm += static_cast<double>(data.DarkMatterDensity[idx_s]) *
                              data.DensityUnits * cell_vol_cgs;
                }
                sum_vr_m += mg * vr;
                sum_v2_m += mg * (vx * vx + vy * vy + vz * vz);
                sum_rx_m += mg * rx;
                sum_ry_m += mg * ry;
                sum_rz_m += mg * rz;
                sum_vx += mg * vx;
                sum_vy += mg * vy;
                sum_vz += mg * vz;
                sum_jvec_gas[0] += mg * (ry * vz - rz * vy);
                sum_jvec_gas[1] += mg * (rz * vx - rx * vz);
                sum_jvec_gas[2] += mg * (rx * vy - ry * vx);
              }
            }
          }

          // Count enclosed DM and star particles using periodic minimum-image wrapping and
          // ParticleMass * DensityUnits * cell_vol_cgs (cell-volume-normalized mass units).
          auto min_image_delta = [](double pos_a, double pos_b, int dim) noexcept -> double {
            double d = pos_a - pos_b;
            if (IsDomainPeriodicAxis(dim)) {
              const double w = static_cast<double>(DomainRightEdge[dim] - DomainLeftEdge[dim]);
              if (w > 0.0) {
                if (d > 0.5 * w) {
                  d -= w;
                } else if (d < -0.5 * w) {
                  d += w;
                }
              }
            }
            return d;
          };
          auto is_stellar_ptype = [](int pt) noexcept -> bool {
            return pt == PARTICLE_TYPE_STAR || pt == PARTICLE_TYPE_SINGLE_STAR ||
                   pt == PARTICLE_TYPE_CLUSTER || pt == PARTICLE_TYPE_COLOR_STAR ||
                   pt == PARTICLE_TYPE_INDIVIDUAL_STAR || pt == PARTICLE_TYPE_INDIVIDUAL_STAR_WD ||
                   pt == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
                   pt == PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED;
          };
          // Filter standard particles to DM/must-refine and stellar ParticleTypes only.
          if (thisGrid->NumberOfParticles > 0 && thisGrid->ParticlePosition[0] != NULL &&
              thisGrid->ParticleMass != NULL && thisGrid->ParticleType != NULL) {
            for (int p = 0; p < thisGrid->NumberOfParticles; ++p) {
              if (!(thisGrid->ParticleMass[p] > Real(0.0))) {
                continue;
              }
              const int ptype = thisGrid->ParticleType[p];
              if (ptype == PARTICLE_TYPE_RESET) {
                continue;
              }
              const double dxp =
                  min_image_delta(thisGrid->ParticlePosition[0][p], centralpos[0], 0);
              const double dyp =
                  min_image_delta(thisGrid->ParticlePosition[1][p], centralpos[1], 1);
              const double dzp =
                  min_image_delta(thisGrid->ParticlePosition[2][p], centralpos[2], 2);
              if (dxp * dxp + dyp * dyp + dzp * dzp > r_ap_sq) {
                continue;
              }
              const double mp_cgs =
                  static_cast<double>(thisGrid->ParticleMass[p]) * data.DensityUnits * cell_vol_cgs;
              if (ptype == PARTICLE_TYPE_DARK_MATTER || ptype == PARTICLE_TYPE_MUST_REFINE) {
                if (data.DarkMatterDensity == NULL) {
                  sum_m_dm += mp_cgs;
                }
              } else if (is_stellar_ptype(ptype)) {
                sum_m_star += mp_cgs;
              }
            }
          }

          // Include finalized non-BH ActiveParticles stars residing on thisGrid.
          for (int ap_i = 0; ap_i < thisGrid->NumberOfActiveParticles; ++ap_i) {
            ActiveParticleType *ap = thisGrid->ActiveParticles[ap_i];
            if (ap == nullptr || ap->ShouldDelete() || ap->ReturnBirthTime() == FLOAT_UNDEFINED ||
                !(ap->ReturnMass() > 0.0)) {
              continue;
            }
            if (ap->GetEnabledParticleID() == ss_enabled_id &&
                static_cast<ActiveParticleType_SmartStar *>(ap)->ParticleClass == BH) {
              continue;
            }
            const FLOAT *apos = ap->ReturnPosition();
            const double dxp = min_image_delta(apos[0], centralpos[0], 0);
            const double dyp = min_image_delta(apos[1], centralpos[1], 1);
            const double dzp = min_image_delta(apos[2], centralpos[2], 2);
            if (dxp * dxp + dyp * dyp + dzp * dzp <= r_ap_sq) {
              sum_m_star +=
                  static_cast<double>(ap->ReturnMass()) * data.DensityUnits * cell_vol_cgs;
            }
          }

          // Compute COM-referenced gas velocity dispersion, spin parameter, and LW intensity.
          if (data.DarkMatterDensity == NULL && sum_m_dm <= 0.0) {
            sum_m_dm = sum_m_gas;
          }
          const double m_tot_cgs =
              std::max(sum_m_gas + sum_m_dm + sum_m_star, cell_vol_cgs * d_rho);
          const double m_gas_safe = std::max(sum_m_gas, cell_vol_cgs * d_rho);
          double v_rms2 = 0.0;
          double j_mag = 0.0;
          if (sum_m_gas > 0.0) {
            const double v_mean_x = sum_vx / sum_m_gas;
            const double v_mean_y = sum_vy / sum_m_gas;
            const double v_mean_z = sum_vz / sum_m_gas;
            v_rms2 = std::max(
                0.0, sum_v2_m / sum_m_gas -
                         (v_mean_x * v_mean_x + v_mean_y * v_mean_y + v_mean_z * v_mean_z));
            const double r_mean_x = sum_rx_m / sum_m_gas;
            const double r_mean_y = sum_ry_m / sum_m_gas;
            const double r_mean_z = sum_rz_m / sum_m_gas;
            const double j_com_x =
                sum_jvec_gas[0] - sum_m_gas * (r_mean_y * v_mean_z - r_mean_z * v_mean_y);
            const double j_com_y =
                sum_jvec_gas[1] - sum_m_gas * (r_mean_z * v_mean_x - r_mean_x * v_mean_z);
            const double j_com_z =
                sum_jvec_gas[2] - sum_m_gas * (r_mean_x * v_mean_y - r_mean_y * v_mean_x);
            j_mag = std::sqrt(j_com_x * j_com_x + j_com_y * j_com_y + j_com_z * j_com_z);
          }
          const double r_eff_cgs =
              (sum_vol_cgs > 0.0) ? std::min(r_ap_cgs, std::cbrt((3.0 / (4.0 * pi)) * sum_vol_cgs))
                                  : r_ap_cgs;
          const double v_circ =
              (r_eff_cgs > 0.0) ? std::sqrt(GravConst * m_tot_cgs / r_eff_cgs) : 0.0;
          const double lambda_gas =
              (m_gas_safe > 0.0 && v_circ > 0.0 && r_eff_cgs > 0.0)
                  ? (j_mag / (std::sqrt(2.0) * m_gas_safe * r_eff_cgs * v_circ))
                  : 0.0;

          // Convert total H2 LW dissociation rate (background RateData.k31 + local kdissH2I,
          // both in [TimeUnits^-1]) to J_LW [erg s^-1 cm^-2 Hz^-1 sr^-1] via k31 = 1.42e-12 * J21.
          const double k31_bg_code = ((RadiationFieldType != 0 || TabulatedLWBackground != 0) &&
                                      RateData.k31 > tiny_number)
                                         ? static_cast<double>(RateData.k31)
                                         : 0.0;
          const double k31_rt_code =
              (kdissH2INum >= 0 && thisGrid->BaryonField[kdissH2INum] != NULL)
                  ? std::max(0.0, static_cast<double>(thisGrid->BaryonField[kdissH2INum][index]))
                  : 0.0;
          const double k31_cgs =
              (k31_bg_code + k31_rt_code) / std::max(static_cast<double>(data.TimeUnits), 1.0e-30);
          double j_lw_cgs = (k31_cgs / 1.42e-12) * 1.0e-21;
#ifdef USE_GRACKLE
          if (use_grackle == TRUE && grackle_data != NULL &&
              grackle_data->LWbackground_intensity > 0.0) {
            j_lw_cgs += static_cast<double>(grackle_data->LWbackground_intensity) * 1.0e-21;
          }
#endif

          // Assemble feature vector and evaluate SVM gate using a spatial, rank-invariant seed.
          enzo::star::DcbhHaloFeatureInputs feat;
          feat.mass_msun = m_tot_cgs / SolarMass;
          feat.density_cgs =
              (sum_vol_cgs > 0.0 && sum_m_gas > 0.0) ? (sum_m_gas / sum_vol_cgs) : d_rho;
          feat.temp_k = d_temp;
          feat.metallicity = d_z;
          feat.h2_fraction = d_h2;
          feat.rad_vel_cms = (sum_m_gas > 0.0) ? (sum_vr_m / sum_m_gas) : 0.0;
          feat.j_lw_cgs = j_lw_cgs;
          feat.sp_gas = lambda_gas;
          feat.sp_dm = lambda_gas;
          feat.rms_vel_kms = std::sqrt(v_rms2) / 1.0e5;
          feat.radial_mass_flux_gs = d_mdot_gs;
          feat.av_dmdz = 0.0;
          feat.stellar_mass_msun = sum_m_star / SolarMass;

          // Compute decomposition-invariant global cell coordinates and IEEE-754 time key.
          const std::int64_t ix_glb = static_cast<std::int64_t>(std::llround(
              (static_cast<double>(centralpos[0] - DomainLeftEdge[0]) / static_cast<double>(dx)) -
              0.5));
          const std::int64_t iy_glb = static_cast<std::int64_t>(std::llround(
              (static_cast<double>(centralpos[1] - DomainLeftEdge[1]) / static_cast<double>(dx)) -
              0.5));
          const std::int64_t iz_glb = static_cast<std::int64_t>(std::llround(
              (static_cast<double>(centralpos[2] - DomainLeftEdge[2]) / static_cast<double>(dx)) -
              0.5));
          const double raw_time_d = static_cast<double>(thisGrid->ReturnTime());
          const double sim_time_d = (raw_time_d == 0.0) ? 0.0 : raw_time_d;
          std::uint64_t time_key = 0;
          std::memcpy(&time_key, &sim_time_d, sizeof(time_key));
          const std::uint64_t seed_key = enzo::star::DcbhSvmModel::make_spatial_seed_key(
              ix_glb, iy_glb, iz_glb, data.level, time_key);
          if (svm->passes_gate(feat, SmartStarSVMSeeding,
                               static_cast<double>(SmartStarSVMThreshold), seed_key)) {
            stellar_type = (SmartStarSVMPromoteDirectBH != 0) ? BH : SMS;
          } else if (data.H2Fraction != NULL && data.H2Fraction[index] > PopIIIH2CriticalFraction) {
            stellar_type = POPIII;
          }
        } else if ((accrate * yr_s * ConverttoSolar / data.TimeUnits >
                    CRITICAL_ACCRETION_RATE * 10.0) &&
                   (dx_pc < SMS_RESOLUTION)) {
          stellar_type = SMS;
        } else if (data.H2Fraction != NULL && data.H2Fraction[index] > PopIIIH2CriticalFraction) {
          stellar_type = POPIII;
        }

        if (stellar_type < 0)
          continue;

        ActiveParticleType_SmartStar *np = new ActiveParticleType_SmartStar();
        data.NumberOfNewParticles++;
        data.NewParticles.insert(*np);

        np->type = np->GetEnabledParticleID();
        /* Tag newly formed particle with FLOAT_UNDEFINED; finalized in RemoveMassFromGridAfterFormation. */
        np->BirthTime = FLOAT_UNDEFINED;
        np->ParticleClass = stellar_type;
        np->level = data.level;
        np->GridID = data.GridID;
        np->CurrentGrid = thisGrid;

        np->pos[0] = thisGrid->CellLeftEdge[0][i] + 0.5 * thisGrid->CellWidth[0][i];
        np->pos[1] = thisGrid->CellLeftEdge[1][j] + 0.5 * thisGrid->CellWidth[1][j];
        np->pos[2] = thisGrid->CellLeftEdge[2][k] + 0.5 * thisGrid->CellWidth[2][k];

        const std::array<Real, MAX_DIMENSION> apvel =
            thisGrid->AveragedVelocityAtCell3D(index, data.DensNum, data.Vel1Num);
        if (ProblemType == 27) {  // special case of pure spherical collapse
          np->vel[0] = cellvel[0];
          np->vel[1] = cellvel[1];
          np->vel[2] = cellvel[2];
        } else {
          np->vel[0] = apvel[0];
          np->vel[1] = apvel[1];
          np->vel[2] = apvel[2];
        }

        if (HasMetalField)
          np->Metallicity = data.TotalMetals[index];
        else
          np->Metallicity = 0.0;

        np->AccretionRate.clear();
        np->AccretionRateTime.clear();
        np->PushAccretionSample(accrate, thisGrid->ReturnTime());

        np->AccretionRadius = dx * ACCRETIONRADIUS;
        np->InfluenceRadius = dx * ACCRETIONRADIUS;
        np->RadiationLifetime = 2e7 * yr_s / data.TimeUnits;
        np->StellarAge = 0.0;
        np->NotEjectedMass = 0.0;
        np->SMSEjectedMass = 0.0;
        np->Mass = 0.0;
        np->oldmass = 0.0;
      }  // i
    }  // j
  }  // k
  if (data.NumberOfNewParticles > 0 && debug) {
    enzo::print("Particles ({}) Created and done in {}\n", data.NumberOfNewParticles, __FUNCTION__);
  }
  return SUCCESS;
}

/*
 * This routine handles the stellar feedback including the
 * accretion luminosity and supernova feedback.
 * The jet feedback and thermal feedback are
 * calculated in SmartStarParticleFeedback and called from AfterEvolveLevel
 * The radiative feedback is called from BeforeEvolveLevel
 */
int ActiveParticleType_SmartStar::EvaluateFeedback(grid * /*thisgrid_orig*/,
                                                   ActiveParticleFormationData & /*data*/) {
  /* Thermal, supernova, and BH feedback are applied in SmartStarParticleFeedback. */
  return SUCCESS;
}

// Declares supplemental grid fields needed by EvaluateFormation: dark matter density,
// temperature, metallicity, H2 fraction (when MultiSpecies > 1), and cooling time only
// when COOLING_TIME is enabled at compile time.
void ActiveParticleType_SmartStar::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.Temperature = true;
  flags.MetalField = true;
  if (MultiSpecies > 1)
    flags.H2Fraction = true;
#if COOLING_TIME
  flags.CoolingTime = true;
#else
  flags.CoolingTime = false;
#endif
}

/*
 * Do feedback before evolving the level forward 
 */
template <class active_particle_class>
int ActiveParticleType_SmartStar::BeforeEvolveLevel(
    HierarchyEntry * /*Grids*/[], TopGridData * /*MetaData*/, int /*NumberOfGrids*/,
    [[maybe_unused]] LevelHierarchyEntry *LevelArray[], [[maybe_unused]] int ThisLevel,
    [[maybe_unused]] bool CallEvolvePhotons, int /*TotalStarParticleCountPrevious*/[],
    [[maybe_unused]] int SmartStarID) {
  if (SmartStarFeedback == FALSE)
    return SUCCESS;
  if (SmartStarBHRadiativeFeedback == FALSE && SmartStarStellarRadiativeFeedback == FALSE)
    return SUCCESS;

#ifdef TRANSFER
  if (CallEvolvePhotons && LevelArray[ThisLevel] != NULL) {
    FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
    Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

    auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
    ap_table.sync_from_hierarchy(LevelArray);
    const auto &local_ss = ap_table.entries(SmartStarID);

    const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
    const double LConv = (double)TimeUnits / pow(LengthUnits, 3);
    const double mfactor = double(MassUnits) / SolarMass;

    for (ActiveParticleType *base_ap : local_ss) {
      if (base_ap != nullptr && base_ap->IsARadiationSource(Time)) {
        auto *ThisParticle = static_cast<ActiveParticleType_SmartStar *>(base_ap);

        if (ThisParticle->ParticleClass == BH && SmartStarBHRadiativeFeedback == FALSE)
          continue;  // No BH radiative feedback
        if ((ThisParticle->ParticleClass == POPIII || ThisParticle->ParticleClass == SMS ||
             ThisParticle->ParticleClass == POPII) &&
            SmartStarStellarRadiativeFeedback == FALSE)
          continue;  // No stellar radiative feedback

        const int p_lvl = std::clamp(ThisParticle->level, 0, MAX_DEPTH_OF_HIERARCHY - 1);
        grid *lvl_grid = (LevelArray[p_lvl] != NULL) ? LevelArray[p_lvl]->GridData
                                                     : LevelArray[ThisLevel]->GridData;
        const double dx = lvl_grid->GetCellWidth(0, 0);
        const double MassConversion = dx * dx * dx * mfactor;
        const double PMass = ThisParticle->Mass * MassConversion;

        /* Call member routine to determine SED parameters */
        if (ThisParticle->DetermineSEDParameters(Time, dx) == FAIL)
          return FAIL;

        if (PMass * ThisParticle->LuminosityPerSolarMass * LConv < tiny_number)
          continue;

        if (ThisParticle->ParticleClass == BH && ThisParticle->CurrentAccretionRate() <= Real(0.0))
          continue;

        // Set radiation ramp timescale in code units (10 kyr for Pop III/SMS; tdyn for Pop II).
        Real ramptime = 0.0;
        if (POPIII == ThisParticle->ParticleClass || SMS == ThisParticle->ParticleClass) {
          ramptime = yr_s * 1e4 / TimeUnits;
        } else if (POPII == ThisParticle->ParticleClass) {
          ramptime = yr_s * StarClusterMinDynamicalTime / TimeUnits;
        }

        // Build global radiation source; cap emitting mass at 1e5 Msun and copy SED bins.
        RadiationSourceEntry *source = ThisParticle->RadiationSourceInitialize();
        source->GridID = INT_UNDEFINED;
        source->GridLevel = INT_UNDEFINED;
        source->LifeTime = ThisParticle->RadiationLifetime;
        source->Luminosity =
            (ThisParticle->LuminosityPerSolarMass * LConv) * enzo::min(PMass, 100000.0);
        source->RampTime = ramptime;
        source->EnergyBins = RadiationSEDNumberOfBins;
        source->Energy = new Real[RadiationSEDNumberOfBins];
        source->SED = new Real[RadiationSEDNumberOfBins];
        for (int j = 0; j < RadiationSEDNumberOfBins; j++) {
          source->Energy[j] = ThisParticle->RadiationEnergyBins[j];
          source->SED[j] = ThisParticle->RadiationSED[j];
        }
#if SSDEBUG
        if (ThisParticle->ParticleClass == BH) {
          enzo::print("{}: SRC Luminosity: L={:g} Lcode={:g} M={:g} Mcode={:g}\n", __FUNCTION__,
                      ThisParticle->LuminosityPerSolarMass * PMass, source->Luminosity, PMass,
                      ThisParticle->Mass);
          enzo::print("TimeIndex = {}\n", ThisParticle->TimeIndex);
          enzo::print("{}: BH Mass = {:e} Msolar AccretionRate = {:e} Msolar/yr\n", __FUNCTION__,
                      PMass,
                      (ThisParticle->CurrentAccretionRate() * MassConversion / TimeUnits) * yr_s);
          enzo::print("{}: ParticleClass = {}\t SEDs = [{:f}, {:f}, {:f}, {:f}, {:f}]\n",
                      __FUNCTION__, ThisParticle->ParticleClass, ThisParticle->RadiationSED[0],
                      ThisParticle->RadiationSED[1], ThisParticle->RadiationSED[2],
                      ThisParticle->RadiationSED[3], ThisParticle->RadiationSED[4]);
        }
#endif
        ActiveParticleHelpers::InsertGlobalRadiationSource(source);
      }
    }
  }
#endif /* TRANSFER */

  return SUCCESS;
}

// Purpose: Finalizes newborn SmartStar particles (BirthTime == FLOAT_UNDEFINED) after
// formation by draining host-cell gas (well-resolved cases) or iteratively expanding
// multi-grid radial spheres across MPI ranks (low-resolution cases) and deleting rejects.
//
// Governing Physics & Equations:
//   - Well-resolved cell drain: dm = max(0.01*rho, min(rho - rho_thresh, 0.5*rho)),
//     scaling species and colour channels proportionally at fixed B and internal energy.
//   - Low-resolution Pop III / SMS: expand until enclosed mass >= 2 * M_target
//     (IMF draw for Pop III, 1e4 Msun for SMS); Pop II expands until enclosed dynamical
//     time sqrt(3*pi / (32*G*avg_rho)) >= StarClusterMinDynamicalTime, forming
//     (M_cold / M_enc) * StarClusterFormEfficiency * M_enc.
//   - Homogenized formation spheres apply post-drain density and scaled colour densities.
//
// Algorithm Steps:
//   Step 1: Sync table, sort local newborns (SMS -> POPIII -> POPII -> PINT), allreduce.
//   Step 2: Resolve host cell, species/colour indices, and optional Jeans density ceiling.
//   Step 3: Drain well-resolved hosts or queue low-resolution IMF candidates for spheres.
//   Step 4: Build HierarchyAABBIndex and gather batched K-bin radial shell histograms.
//   Step 5: Walk shell bins to pick formation radius, mass, and homogenized colour fields.
//   Step 6: Execute distributed formation sources and collectively remove rejected stars.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   - Deterministic SMS -> POPIII -> POPII -> ascending PINT order before collectives.
//   - Host read-write access on baryon fields; B-field preserved during mass extraction.
int ActiveParticleType_SmartStar::RemoveMassFromGridAfterFormation(
    FLOAT dx, LevelHierarchyEntry *LevelArray[], int ThisLevel, int SmartStarID) {
  if (LevelArray[ThisLevel] == NULL) {
    return SUCCESS;
  }
  const FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  const FLOAT CellVolume = dx * dx * dx;
  const FLOAT dx_pc = dx * LengthUnits / pc_cm;
  const Real tdyn_code = StarClusterMinDynamicalTime / (TimeUnits / yr_s);
  const double mconv_msun = static_cast<double>(CellVolume) * MassUnits / SolarMass;

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_ss = ap_table.entries(SmartStarID);

  // Step 1: Collect rank-local newborn SmartStars (BH -> SMS -> POPIII -> POPII -> ascending PINT).
  std::vector<ActiveParticleType_SmartStar *> local_new_stars;
  constexpr int kClassOrder[4] = {BH, SMS, POPIII, POPII};
  for (int c = 0; c < 4; c++) {
    std::vector<ActiveParticleType_SmartStar *> class_bucket;
    for (ActiveParticleType *base_ap : local_ss) {
      if (base_ap == nullptr) {
        continue;
      }
      auto *SS = static_cast<ActiveParticleType_SmartStar *>(base_ap);
      if (SS->BirthTime == FLOAT_UNDEFINED && SS->ParticleClass == kClassOrder[c]) {
        class_bucket.push_back(SS);
      }
    }
    std::sort(class_bucket.begin(), class_bucket.end(),
              [](ActiveParticleType_SmartStar *a, ActiveParticleType_SmartStar *b) {
                return a->ReturnID() < b->ReturnID();
              });
    local_new_stars.insert(local_new_stars.end(), class_bucket.begin(), class_bucket.end());
  }

  // Global early exit when no rank owns newly formed SmartStar candidates.
  int loc_has_new = local_new_stars.empty() ? 0 : 1;
  int glb_has_new = loc_has_new;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_has_new, &glb_has_new, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_has_new == 0) {
    return SUCCESS;
  }

  bool JeansRefinement = false;
  for (int method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool use_dual = (DualEnergyFormalism != 0);

  // Track per-candidate cumulative radial-shell integrals for unresolved formation spheres.
  struct LowResCandidate {
    ActiveParticleType_SmartStar *ss = nullptr;
    double imf_mass_msun = 0.0;
    double imf_rad_life = 0.0;
    double cum_vol_code = 0.0;
    double cum_mass_msun = 0.0;
    double cum_cold_msun = 0.0;
    double cum_col_msun[enzo::particles::kNumColourChannels] = {};
    int shell_base = 0;
    bool resolved = false;
  };

  std::vector<LowResCandidate> lowres_cands;
  std::vector<enzo::particles::ActiveParticleRemovalAction> removals;

  // Step 2: Pull owning grid baryons to host and resolve field/species/colour indices.
  for (ActiveParticleType_SmartStar *SS : local_new_stars) {
    SmartStarGrid *APGrid = static_cast<SmartStarGrid *>(SS->ReturnCurrentGrid());
    if (APGrid == nullptr || APGrid->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    APGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    if (APGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }
    enzo::subgrid::SpeciesIndices sp;
    if (MultiSpecies) {
      if (APGrid->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm,
                                        sp.h2i, sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
        ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
      }
    }
    int SNColourNum = -1, Metal2Num = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
        Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
    if (APGrid->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                     Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifyColourFields.");
    }
    const int colour_fields[enzo::subgrid::kNumColourChannels] = {
        SNColourNum,  Metal2Num,        MetalIaNum,      MetalIINum,
        MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum};

    // Map particle position to active host cell and compute optional Jeans density floor.
    Real *density = APGrid->BaryonField[DensNum];
    int cellindex_x =
        static_cast<int>((SS->pos[0] - APGrid->CellLeftEdge[0][0]) / APGrid->CellWidth[0][0]);
    int cellindex_y =
        static_cast<int>((SS->pos[1] - APGrid->CellLeftEdge[1][0]) / APGrid->CellWidth[1][0]);
    int cellindex_z =
        static_cast<int>((SS->pos[2] - APGrid->CellLeftEdge[2][0]) / APGrid->CellWidth[2][0]);
    cellindex_x =
        enzo::min(enzo::max(cellindex_x, APGrid->GridStartIndex[0]), APGrid->GridEndIndex[0]);
    cellindex_y =
        enzo::min(enzo::max(cellindex_y, APGrid->GridStartIndex[1]), APGrid->GridEndIndex[1]);
    cellindex_z =
        enzo::min(enzo::max(cellindex_z, APGrid->GridStartIndex[2]), APGrid->GridEndIndex[2]);
    const int cellindex = APGrid->GetIndex(cellindex_x, cellindex_y, cellindex_z);
    Real DensityThreshold = ActiveParticleDensityThreshold * mh / DensityUnits;

#if JEANSREFINEMENT
    if (JeansRefinement) {
      enzo::ScratchScope temp_scratch;
      const int gsize = APGrid->GetGridSize();
      Real *Temperature = temp_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(gsize));
      APGrid->ComputeTemperatureField(Temperature);
      const Real CellTemperature = (JeansRefinementColdTemperature > 0)
                                       ? JeansRefinementColdTemperature
                                       : Temperature[cellindex];
      const Real JeansDensityUnitConversion = (Gamma * pi * kboltz) / (Mu * mh * GravConst);
      Real JeansDensity = JeansDensityUnitConversion * Real(1.01) * CellTemperature /
                          enzo::pow(LengthUnits * dx * JEANS_FACTOR, 2);
      JeansDensity /= DensityUnits;
      DensityThreshold = enzo::min(DensityThreshold, JeansDensity);
    }
#endif

    // Step 3: Compute local mass drain and define fixed-B species-scaling drain lambda.
    const Real old_cell_rho = density[cellindex];
    const Real ParticleDensity =
        enzo::max(Real(0.01) * old_cell_rho,
                  enzo::min(old_cell_rho - DensityThreshold, Real(0.5) * old_cell_rho));
    const Real newcelldensity = old_cell_rho - ParticleDensity;

    auto update_cell_after_mass_drain = [&](Real target_rho) {
      const int offset[3] = {1, APGrid->GridDimension[0],
                             APGrid->GridDimension[0] * APGrid->GridDimension[1]};
      Real vgas[3] = {0, 0, 0};
      enzo::subgrid::ExtractCellCenteredGasVelocity(HydroMethod, APGrid->BaryonField, Vel1Num,
                                                    Vel2Num, Vel3Num, cellindex, offset, vgas);
      const Real bx = is_mhd ? APGrid->BaryonField[B1Num][cellindex] : Real(0);
      const Real by = is_mhd ? APGrid->BaryonField[B2Num][cellindex] : Real(0);
      const Real bz = is_mhd ? APGrid->BaryonField[B3Num][cellindex] : Real(0);
      const Real ge_field = use_dual ? APGrid->BaryonField[GENum][cellindex] : Real(0);
      const Real ge_spec = enzo::eos::extract_internal_energy(
          APGrid->BaryonField[TENum][cellindex], ge_field, old_cell_rho, vgas[0], vgas[1], vgas[2],
          bx, by, bz, use_dual, is_mhd, is_zeus);
      const double scale = (old_cell_rho > Real(0.0)) ? (target_rho / old_cell_rho) : 1.0;
      density[cellindex] = target_rho;
      if (MultiSpecies) {
        enzo::subgrid::ScaleMultiSpeciesAtCell(APGrid->BaryonField, cellindex, MultiSpecies, sp,
                                               scale);
      }
      for (int cf = 0; cf < enzo::subgrid::kNumColourChannels; cf++) {
        if (colour_fields[cf] >= 0) {
          APGrid->BaryonField[colour_fields[cf]][cellindex] =
              static_cast<Real>(APGrid->BaryonField[colour_fields[cf]][cellindex] * scale);
        }
      }
      Real *ge_ptr = use_dual ? &APGrid->BaryonField[GENum][cellindex] : nullptr;
      enzo::eos::update_mass_and_thermal_at_fixed_B(
          target_rho, vgas[0], vgas[1], vgas[2], bx, by, bz, ge_spec,
          APGrid->BaryonField[TENum][cellindex], ge_ptr, use_dual, is_mhd, is_zeus);
    };

    // Queue invalid drains for removal; finalize well-resolved SMS, POPIII, and POPII.
    if (ParticleDensity <= Real(0.0) || newcelldensity <= Real(0.0)) {
      enzo::particles::ActiveParticleRemovalAction act{};
      act.id = SS->ReturnID();
      act.merged_into_id = -1;
      act.death_time = Time;
      act.pre_death_mass_msun = static_cast<Real>(SS->ReturnMass() * mconv_msun);
      act.pre_death_code_mass = static_cast<Real>(SS->ReturnMass());
      act.enabled_type_id = SmartStarID;
      act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
      removals.push_back(act);
      continue;
    }
    if ((SMS == SS->ParticleClass || BH == SS->ParticleClass) && dx_pc <= SMS_RESOLUTION) {
      update_cell_after_mass_drain(newcelldensity);
      SS->BirthTime = APGrid->ReturnTime();
      SS->Mass = ParticleDensity;
      SS->oldmass = 0.0;
      if (BH == SS->ParticleClass) {
        SS->StellarAge = 0.0;
        SS->RadiationLifetime = 1e20;
      } else {
        SS->RadiationLifetime = SmartStarSMSLifetime * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
      }
      SS->InfluenceRadius = dx * ACCRETIONRADIUS;
      continue;
    }
    // Finalize well-resolved Pop III and Pop II hosts directly from the host cell.
    if (POPIII == SS->ParticleClass && dx_pc <= POPIII_RESOLUTION) {
      update_cell_after_mass_drain(newcelldensity);
      SS->BirthTime = APGrid->ReturnTime();
      SS->Mass = ParticleDensity;
      SS->oldmass = 0.0;
      SS->InfluenceRadius = dx * ACCRETIONRADIUS;
      continue;
    }
    if (POPII == SS->ParticleClass) {
      const double cell_gas_msun = static_cast<double>(old_cell_rho) * mconv_msun;
      if (cell_gas_msun * StarClusterFormEfficiency > StarClusterMinimumMass) {
        const Real popii_rho = StarClusterFormEfficiency * old_cell_rho;
        update_cell_after_mass_drain((Real(1.0) - StarClusterFormEfficiency) * old_cell_rho);
        SS->BirthTime = APGrid->ReturnTime();
        SS->Mass = popii_rho;
        SS->oldmass = 0.0;
        SS->RadiationLifetime = 2e7 * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
        SS->InfluenceRadius = dx * ACCRETIONRADIUS;
        continue;
      }
    }

    // Queue unresolved candidates for distributed spheres; sample Pop III IMF mass/life.
    LowResCandidate cand{};
    cand.ss = SS;
    if (POPIII == SS->ParticleClass) {
      SS->AssignMassFromIMF();
      cand.imf_mass_msun = SS->Mass;
      cand.imf_rad_life = SS->RadiationLifetime;
    }
    lowres_cands.push_back(cand);
  }

  // Step 4: Build level AABB index and batch distributed K-bin radial shell sphere requests.
  int loc_has_lowres = lowres_cands.empty() ? 0 : 1;
  int glb_has_lowres = loc_has_lowres;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_has_lowres, &glb_has_lowres, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif

  std::vector<enzo::particles::SphereSourceProxyPOD> formation_sources;
  if (glb_has_lowres != 0) {
    auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
    aabb.ensure_built(LevelArray, ThisLevel, ThisLevel);
    const FLOAT GridWidth = DomainRightEdge[0] - DomainLeftEdge[0];

    while (true) {
      std::vector<enzo::particles::RadialShellRequest> shell_reqs;
      std::vector<std::size_t> req_cand_idx;
      // Queue next K-bin radial slab for unresolved candidates; remove if past box width.
      for (std::size_t ci = 0; ci < lowres_cands.size(); ++ci) {
        auto &cand = lowres_cands[ci];
        if (cand.resolved) {
          continue;
        }
        const FLOAT r_start = static_cast<FLOAT>(cand.shell_base) * dx;
        if (r_start >= GridWidth) {
          enzo::particles::ActiveParticleRemovalAction act{};
          act.id = cand.ss->ReturnID();
          act.merged_into_id = -1;
          act.death_time = Time;
          act.pre_death_mass_msun = Real(0);
          act.pre_death_code_mass = Real(0);
          act.enabled_type_id = SmartStarID;
          act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
          removals.push_back(act);
          cand.resolved = true;
          continue;
        }
        enzo::particles::RadialShellRequest req{};
        req.source_id = cand.ss->ReturnID();
        req.pos[0] = cand.ss->pos[0];
        req.pos[1] = cand.ss->pos[1];
        req.pos[2] = cand.ss->pos[2];
        req.min_level = ThisLevel;
        req.max_level = ThisLevel;
        req.num_bins = enzo::particles::kMaxRadialBins;
        for (int b = 0; b <= enzo::particles::kMaxRadialBins; ++b) {
          req.bin_edges[b] = static_cast<Real>(static_cast<FLOAT>(cand.shell_base + b) * dx);
        }
        shell_reqs.push_back(req);
        req_cand_idx.push_back(ci);
      }

      // Collective check stops iteration once all ranks resolve their formation spheres.
      int loc_pass_any = shell_reqs.empty() ? 0 : 1;
      int glb_pass_any = loc_pass_any;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&loc_pass_any, &glb_pass_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      }
#endif
      if (glb_pass_any == 0) {
        break;
      }

      std::vector<enzo::particles::RadialShellHistogram> shell_hists;
      if (enzo::particles::GatherMultiGridRadialShells(LevelArray, ThisLevel, shell_reqs,
                                                       shell_hists) == FAIL) {
        return FAIL;
      }

      // Step 5: Integrate returned shell bins until formation criterion or stop boundary.
      for (std::size_t ri = 0; ri < shell_hists.size(); ++ri) {
        auto &cand = lowres_cands[req_cand_idx[ri]];
        ActiveParticleType_SmartStar *SS = cand.ss;
        const auto &hist = shell_hists[ri];
        bool sphere_too_small = true;
        FLOAT chosen_radius = FLOAT(0.0);
        Real chosen_rho_after = Real(0.0);
        double chosen_rem_frac = 1.0;
        bool hit_stop = false;

        for (int b = 0; b < enzo::particles::kMaxRadialBins; ++b) {
          const FLOAT Radius = static_cast<FLOAT>(cand.shell_base + b + 1) * dx;
          if (Radius >= GridWidth || !aabb.sphere_contained(ThisLevel, SS->pos, Radius)) {
            hit_stop = true;
            break;
          }
          cand.cum_vol_code += hist.vol_code[b];
          cand.cum_mass_msun += hist.mass_msun[b];
          cand.cum_cold_msun += hist.cold_mass_msun[b];
          for (int c = 0; c < enzo::particles::kNumColourChannels; ++c) {
            cand.cum_col_msun[c] += hist.colour_mass_msun[c][b];
          }
          if (!(cand.cum_mass_msun > 0.0)) {
            hit_stop = true;
            break;
          }

          // Test class criterion: 2*M_target mass (Pop III/SMS) or free-fall time (Pop II).
          double stellar_mass_remove = 0.0;
          if (POPIII == SS->ParticleClass) {
            const double target_msun = cand.imf_mass_msun;
            SS->RadiationLifetime = cand.imf_rad_life;
            SS->StellarAge = SS->RadiationLifetime;
            sphere_too_small = (cand.cum_mass_msun < 2.0 * target_msun);
            stellar_mass_remove = target_msun;
            SS->Mass = (target_msun * SolarMass / MassUnits) / CellVolume;
            SS->oldmass = 0.0;
          } else if (SMS == SS->ParticleClass || BH == SS->ParticleClass) {
            const double target_msun = 10000.0;
            if (BH == SS->ParticleClass) {
              SS->StellarAge = 0.0;
              SS->RadiationLifetime = 1e20;
            } else {
              SS->RadiationLifetime = SmartStarSMSLifetime * yr_s / TimeUnits;
              SS->StellarAge = SS->RadiationLifetime;
            }
            sphere_too_small = (cand.cum_mass_msun < 2.0 * target_msun);
            stellar_mass_remove = target_msun;
            SS->Mass = (target_msun * SolarMass / MassUnits) / CellVolume;
            SS->oldmass = 0.0;
          } else if (POPII == SS->ParticleClass) {
            const double avg_density =
                (SolarMass * cand.cum_mass_msun) /
                ((4.0 * pi / 3.0) * std::pow(static_cast<double>(Radius * LengthUnits), 3));
            const Real dyn_t = static_cast<Real>(
                std::sqrt((3.0 * pi) / (32.0 * GravConst * avg_density)) / TimeUnits);
            const double cold_frac = cand.cum_cold_msun / cand.cum_mass_msun;
            stellar_mass_remove = cold_frac * StarClusterFormEfficiency * cand.cum_mass_msun;
            sphere_too_small = (dyn_t < tdyn_code);
            SS->Mass = (stellar_mass_remove * SolarMass / MassUnits) / CellVolume;
            SS->oldmass = 0.0;
            SS->RadiationLifetime = 2e7 * yr_s / TimeUnits;
            SS->StellarAge = SS->RadiationLifetime;
          }

          // Compute homogenized post-drain density and remaining fraction across shell vol.
          const double rem_mass_msun = std::max(cand.cum_mass_msun - stellar_mass_remove, 0.0);
          const double len_u = static_cast<double>(LengthUnits);
          const double vol_cgs =
              (cand.cum_vol_code > 0.0)
                  ? (cand.cum_vol_code * len_u * len_u * len_u)
                  : ((4.0 * pi / 3.0) * std::pow(static_cast<double>(Radius) * len_u, 3.0));
          chosen_rho_after =
              static_cast<Real>((SolarMass * rem_mass_msun) / vol_cgs / DensityUnits);
          chosen_radius = Radius;
          chosen_rem_frac = std::clamp(rem_mass_msun / cand.cum_mass_msun, 0.0, 1.0);
          if (!sphere_too_small) {
            break;
          }
        }

        // Step 6: Emit homogenized kFormation source proxy or queue unresolved removal.
        if (!sphere_too_small && cand.cum_mass_msun > 0.0 && chosen_rho_after > Real(0.0)) {
          SS->InfluenceRadius = chosen_radius;
          SS->BirthTime = Time;
          enzo::particles::SphereSourceProxyPOD src{};
          src.pos[0] = SS->pos[0];
          src.pos[1] = SS->pos[1];
          src.pos[2] = SS->pos[2];
          src.vel[0] = SS->vel[0];
          src.vel[1] = SS->vel[1];
          src.vel[2] = SS->vel[2];
          src.ejecta_density = static_cast<double>(chosen_rho_after);
          src.ejecta_metal_density = 0.0;
          src.ejecta_thermal_energy = 0.0;
          if (cand.cum_vol_code > 0.0) {
            const double len_u = static_cast<double>(LengthUnits);
            const double vol_cgs = cand.cum_vol_code * len_u * len_u * len_u;
            const double mass_to_code_dens =
                SolarMass / (vol_cgs * static_cast<double>(DensityUnits));
            for (int nc = 0; nc < enzo::particles::kNumColourChannels; ++nc) {
              src.formation_colour_dens[nc] =
                  chosen_rem_frac * cand.cum_col_msun[nc] * mass_to_code_dens;
            }
            src.use_homogenized_formation_metals = 1;
          }
          src.radius = static_cast<Real>(chosen_radius);
          src.source_id = SS->ReturnID();
          src.star_type = (SS->ParticleClass == POPIII) ? PopIII : NormalStar;
          src.mode = static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kFormation);
          src.min_level = ThisLevel;
          src.max_level = ThisLevel;
          formation_sources.push_back(src);
          cand.resolved = true;
          // Advance to the next K-bin radial annulus or mark stopped candidate for deletion.
        } else if (hit_stop) {
          enzo::particles::ActiveParticleRemovalAction act{};
          act.id = SS->ReturnID();
          act.merged_into_id = -1;
          act.death_time = Time;
          act.pre_death_mass_msun = Real(0);
          act.pre_death_code_mass = Real(0);
          act.enabled_type_id = SmartStarID;
          act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
          removals.push_back(act);
          cand.resolved = true;
        } else {
          cand.shell_base += enzo::particles::kMaxRadialBins;
        }
      }
    }

    // Remove any candidates still unresolved after exit and execute distributed sources.
    for (auto &cand : lowres_cands) {
      if (!cand.resolved) {
        enzo::particles::ActiveParticleRemovalAction act{};
        act.id = cand.ss->ReturnID();
        act.merged_into_id = -1;
        act.death_time = Time;
        act.pre_death_mass_msun = Real(0);
        act.pre_death_code_mass = Real(0);
        act.enabled_type_id = SmartStarID;
        act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
        removals.push_back(act);
      }
    }

    if (enzo::particles::ExecuteMultiGridSources(LevelArray, ThisLevel, formation_sources) ==
        FAIL) {
      return FAIL;
    }
  }

  return ap_table.apply_removals_collective(removals, LevelArray, ThisLevel);
}

// Purpose: Computes accretion rates and performs distributed multi-grid Gaussian-kernel
// mass and momentum accretion onto eligible SmartStar particles on MaximumRefinementLevel.
//
// Governing Physics & Modes:
//   - Evaluates one of SmartStarAccretion: Bondi-Hoyle (optional vorticity blend with
//     fw = 1 / (1 + vort_k^0.9)), viscous alpha disk, Cen (2012) disk, angular-momentum
//     limited Bondi-Hoyle (c_visc = 2.1e6), or converging inflow (surface or Gauss).
//   - BH accretion applies radiative loss (1 - eta_disk), optional Eddington cap, and
//     super-Eddington jet budget partitioning (eta_jet = 1.3 * spin^2, beta_jet =
//     2 * eta_jet / v_jet^2, drain_mult = (1 - eta_jet) + beta_jet).
//
// Algorithm Steps:
//   Step 1: Guard MaximumRefinementLevel, compute code/CGS conversions, sync table.
//   Step 2: Filter eligible stars, estimate Bondi-Hoyle radius, pack sphere queries.
//   Step 3: Gather multi-grid accretion sphere stats and refine sound speed / r_bh.
//   Step 4: Compute raw accretion rate mdot for the configured SmartStarAccretion mode.
//   Step 5: Apply BH radiative efficiency, Eddington cap, and super-Eddington jet budget.
//   Step 6: Execute distributed sinks, conserve momentum, and split BH growth vs jet mass.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   - Host read-only access for host-cell estimation; grid drains run collectively via
//     ExecuteMultiGridSinks with max_cell_fraction = 0.5 and 1e-10 * DensityFloor.
int ActiveParticleType_SmartStar::Accrete(FLOAT dx, LevelHierarchyEntry *LevelArray[],
                                          int ThisLevel, int SmartStarID) {
  if (ThisLevel < MaximumRefinementLevel || LevelArray[ThisLevel] == NULL)
    return SUCCESS;

  const FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  // Step 1: Compute code/CGS units, 100 kyr post-SN BH delay, and sync particle table.
  const double MassUnits =
      static_cast<double>(DensityUnits) * std::pow(static_cast<double>(LengthUnits), 3);
  const double msun_to_code_mass = SolarMass / MassUnits;
  const Real CellVolume = static_cast<Real>(dx * dx * dx);
  const double MassConversion = static_cast<double>(CellVolume) * MassUnits;
  const Real TimeDelay = 1e5 * yr_s / TimeUnits;  // 100 kyr post-SN delay for BHs
  const FLOAT dx_pc = dx * LengthUnits / pc_cm;
  const Real Gcode = GravConst * DensityUnits * TimeUnits * TimeUnits;
  const Real VelUnits_kms = LengthUnits / (TimeUnits * Real(1.0e5));

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_ss = ap_table.entries(SmartStarID);

  struct LocalSmartAccrMeta {
    ActiveParticleType_SmartStar *ss = nullptr;
    SmartStarGrid *host_g = nullptr;
    Real acc_rad = Real(0);
    Real bondi_rad = Real(0);
    Real kernel_rad = Real(0);
    Real v_inf = Real(0);
    Real host_rho = Real(0);
    Real host_temp = Real(0);
    Real dt_fixed = Real(0);
  };

  std::vector<LocalSmartAccrMeta> metas;
  std::vector<enzo::particles::AccretionSphereQuery> queries;
  metas.reserve(local_ss.size());
  queries.reserve(local_ss.size());

  // Step 2: Filter eligible stars (resolved Pop III/SMS, delayed BH; skip Pop II).
  for (ActiveParticleType *base_ap : local_ss) {
    if (base_ap == nullptr) {
      continue;
    }
    auto *SS = static_cast<ActiveParticleType_SmartStar *>(base_ap);
    const int pclass = SS->ParticleClass;
    const Real p_age = static_cast<Real>(Time) - SS->BirthTime;
    if (pclass == POPIII) {
      if (dx_pc > POPIII_RESOLUTION)
        continue;
    } else if (pclass == SMS) {
      if (dx_pc > SMS_RESOLUTION)
        continue;
    } else if (pclass == BH) {
      if (p_age < static_cast<Real>(SS->StellarAge) + TimeDelay)
        continue;
    } else if (pclass == POPII) {
      continue;
    }

    // Read host-cell gas state on CPU to estimate relative speed v_inf and temperature.
    auto *sg = static_cast<SmartStarGrid *>(SS->ReturnCurrentGrid());
    if (sg == nullptr || sg->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    sg->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    if (sg->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }
    const FLOAT *p = SS->ReturnPosition();
    const Real *v = SS->ReturnVelocity();
    int ci[3] = {sg->GridStartIndex[0], sg->GridStartIndex[1], sg->GridStartIndex[2]};
    for (int d = 0; d < sg->GridRank; ++d) {
      const int idx_d = static_cast<int>((p[d] - sg->CellLeftEdge[d][0]) / sg->CellWidth[d][0]);
      ci[d] = std::clamp(idx_d, sg->GridStartIndex[d], sg->GridEndIndex[d]);
    }
    const int host_cell = sg->GetIndex(ci[0], ci[1], ci[2]);

    Real host_temp = JeansRefinementColdTemperature;
    if (!(host_temp > Real(0))) {
      enzo::ScratchScope t_scratch;
      Real *temp_f = t_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(sg->GetGridSize()));
      sg->ComputeTemperatureField(temp_f);
      host_temp = temp_f[host_cell];
    }
    // Estimate Bondi-Hoyle and Gaussian kernel radii and enqueue distributed sphere query.
    const Real dv0 = v[0] - sg->BaryonField[Vel1Num][host_cell];
    const Real dv1 = v[1] - sg->BaryonField[Vel2Num][host_cell];
    const Real dv2 = v[2] - sg->BaryonField[Vel3Num][host_cell];
    const Real v_inf = std::sqrt(dv0 * dv0 + dv1 * dv1 + dv2 * dv2);
    const Real c_inf_est =
        std::sqrt(Gamma * kboltz * host_temp / (Mu * mh)) / LengthUnits * TimeUnits;
    const Real mparticle = static_cast<Real>(SS->ReturnMass()) * CellVolume;
    const Real r_bh_est = static_cast<Real>(
        enzo::subgrid::ComputeBondiHoyleRadius(Gcode, mparticle, v_inf, c_inf_est));
    const Real acc_rad = static_cast<Real>(SS->AccretionRadius);
    const Real k_rad = (r_bh_est < static_cast<Real>(dx * FLOAT(4.0)))
                           ? static_cast<Real>(dx)
                           : std::max(r_bh_est, acc_rad);

    enzo::particles::AccretionSphereQuery q{};
    q.sink_id = SS->ReturnID();
    q.pos[0] = p[0];
    q.pos[1] = p[1];
    q.pos[2] = p[2];
    q.vel[0] = v[0];
    q.vel[1] = v[1];
    q.vel[2] = v[2];
    q.radius = acc_rad;
    q.kernel_radius = k_rad;
    q.level = ThisLevel;
    queries.push_back(q);
    metas.push_back(LocalSmartAccrMeta{SS, sg, acc_rad, r_bh_est, k_rad, v_inf,
                                       sg->BaryonField[DensNum][host_cell], host_temp,
                                       sg->dtFixed});
  }

  // Step 3: Collectively gather multi-grid accretion-sphere density and thermal moments.
  std::vector<enzo::particles::AccretionSphereStats> sphere_stats;
  if (enzo::particles::GatherMultiGridAccretionSpheres(LevelArray, ThisLevel, queries,
                                                       sphere_stats) == FAIL) {
    return FAIL;
  }

  struct DrainPlan {
    std::size_t meta_idx = 0;
    bool jet_super_edd = false;
    Real eta_jet = Real(0);
    Real drain_mult = Real(1);
    Real dt_fixed = Real(0);
  };
  std::vector<enzo::particles::SphereSinkRequest> sink_reqs;
  std::vector<DrainPlan> plans;
  sink_reqs.reserve(metas.size());
  plans.reserve(metas.size());

  for (std::size_t idx = 0; idx < metas.size(); ++idx) {
    auto &m = metas[idx];
    ActiveParticleType_SmartStar *SS = m.ss;
    const auto &st = sphere_stats[idx];
    SS->mass_in_accretion_sphere = static_cast<Real>(st.total_gas_mass_code / CellVolume);

    // Derive mean density/temperature, sound speed c_inf, and refined Bondi-Hoyle radius.
    const Real avg_rho = (st.weight_sum > 0.0)
                             ? static_cast<Real>(st.weighted_density_sum / st.weight_sum)
                             : m.host_rho;
    Real avg_t = (st.weight_sum > 0.0 && st.weighted_temp_sum > 0.0)
                     ? static_cast<Real>(st.weighted_temp_sum / st.weight_sum)
                     : m.host_temp;
    if (!(avg_t > Real(0))) {
      avg_t = m.host_temp;
    }
    Real cell_t = (JeansRefinementColdTemperature > 0)
                      ? JeansRefinementColdTemperature
                      : ((st.active_cells > 0 && st.unweighted_temp_sum > 0.0)
                             ? static_cast<Real>(st.unweighted_temp_sum /
                                                 static_cast<double>(st.active_cells))
                             : avg_t);
    const Real c_inf = std::sqrt(Gamma * kboltz * cell_t / (Mu * mh)) / LengthUnits * TimeUnits;
    const Real mparticle = static_cast<Real>(SS->ReturnMass()) * CellVolume;
    const Real r_bh =
        static_cast<Real>(enzo::subgrid::ComputeBondiHoyleRadius(Gcode, mparticle, m.v_inf, c_inf));

    // Step 4: Evaluate accretion rate mdot according to SmartStarAccretion mode.
    Real mdot = Real(0);
    if (SmartStarAccretion == SPHERICAL_BONDI_HOYLE_FORMALISM ||
        SmartStarAccretion == SPHERICAL_BONDI_HOYLE_FORMALISM_WITH_VORTICITY) {
      mdot = enzo::subgrid::ComputeBondiHoyleAccretionRate(avg_rho, static_cast<Real>(dx), r_bh,
                                                           c_inf, m.v_inf);
      if (SmartStarAccretion == SPHERICAL_BONDI_HOYLE_FORMALISM_WITH_VORTICITY) {
        const Real rho_inf =
            avg_rho / bondi_alpha(static_cast<Real>(FLOAT(1.2) * dx) / std::max(r_bh, tiny_number));
        FLOAT vort[3] = {0.0, 0.0, 0.0};
        m.host_g->GetVorticityComponent(SS->ReturnPosition(), vort);
        const Real vort_k = static_cast<Real>(std::sqrt(vort[0] * vort[0] + vort[1] * vort[1] +
                                                        vort[2] * vort[2])) *
                            r_bh / std::max(c_inf, tiny_number);
        const Real fw = Real(1.0) / (Real(1.0) + enzo::pow(vort_k, Real(0.9)));
        const Real mdot_vort =
            static_cast<Real>(4.0 * pi) * rho_inf * r_bh * r_bh * c_inf * Real(0.34) * fw;
        if (mdot > Real(0) && mdot_vort > Real(0)) {
          mdot =
              enzo::pow(enzo::pow(mdot, Real(-2.0)) + enzo::pow(mdot_vort, Real(-2.0)), Real(-0.5));
        }
      }
      // Viscous alpha-disk, Cen (2012) disk, or angular-momentum-limited Bondi-Hoyle modes.
    } else if (SmartStarAccretion == VISCOUS_ANGULAR_MOMENTUM_TRANSPORT) {
      const Real alpha = Real(0.1);
      const Real c_s = std::sqrt(Gamma * kboltz * avg_t / (Mu * mh)) / LengthUnits * TimeUnits;
      mdot = static_cast<Real>(3.0 * pi) * alpha * (c_s * c_s) * (avg_rho * m.acc_rad) /
             std::sqrt(Gcode * avg_rho * Real(8.0) +
                       Gcode * static_cast<Real>(st.total_gas_mass_code) / CellVolume);
    } else if (SmartStarAccretion == ALPHA_DISK_CEN_2012) {
      mdot = m.host_g->CenAccretionRate(avg_rho, SS->AccretionRadius, SS->ReturnPosition(),
                                        SS->ReturnVelocity(), mparticle);
    } else if (SmartStarAccretion == ANGULAR_MOMENTUM_LIMITED_ACCRETION) {
      const Real c_s = std::sqrt(Gamma * kboltz * avg_t / (Mu * mh)) * TimeUnits / LengthUnits;
      Real v_phi = Real(0);
      if (st.vorticity_shell_cells > 0) {
        const double inv_n = 1.0 / static_cast<double>(st.vorticity_shell_cells);
        const double vx = st.vorticity_shell_sum[0] * inv_n;
        const double vy = st.vorticity_shell_sum[1] * inv_n;
        const double vz = st.vorticity_shell_sum[2] * inv_n;
        v_phi = static_cast<Real>(std::sqrt(vx * vx + vy * vy + vz * vz)) * m.acc_rad;
      }
      mdot = enzo::subgrid::ComputeBondiHoyleAccretionRate(avg_rho, static_cast<Real>(dx), r_bh,
                                                           c_inf, m.v_inf);
      const Real vphi_cgs = v_phi * VelUnits_kms;
      const Real cs_cgs = c_s * VelUnits_kms;
      constexpr Real c_visc = Real(2.1e6);
      if (enzo::pow(c_visc, Real(1.0 / 3.0)) * vphi_cgs > cs_cgs && vphi_cgs > tiny_number) {
        mdot *= enzo::pow(cs_cgs / vphi_cgs, Real(3.0)) / c_visc;
      }
      // Converging-flow modes (spherical surface average or Gauss theorem), clamped to 0.5*M/dt.
    } else if (SmartStarAccretion == CONVERGING_MASS_FLOW ||
               SmartStarAccretion == CONVERGING_MASS_FLOW_GAUSS) {
      if (SmartStarAccretion == CONVERGING_MASS_FLOW) {
        mdot = (st.surface_cells > 0)
                   ? static_cast<Real>(std::fabs(4.0 * pi * st.surface_inflow_sum) /
                                       static_cast<double>(st.surface_cells))
                   : Real(0);
      } else {
        mdot = static_cast<Real>(st.gauss_inward_mdot_code);
      }
      if (m.dt_fixed > Real(0)) {
        mdot = std::clamp(mdot, Real(0),
                          Real(0.5) * SS->mass_in_accretion_sphere * CellVolume / m.dt_fixed);
      } else {
        mdot = std::max(mdot, Real(0));
      }
    }

    // Step 5: Apply BH radiative efficiency, Eddington cap, and super-Eddington jet split.
    Real max_mdot = huge_number;
    bool jet_super_edd = false;
    Real eta_jet = Real(0);
    Real drain_mult = Real(1);
    if (BH == SS->ParticleClass && SmartStarBHFeedback) {
      const Real mdot_disk = mdot * (Real(1.0) - SS->eta_disk);
      mdot = mdot_disk;
      if (SmartStarEddingtonCap) {
        const Real mdot_edd = static_cast<Real>(
            enzo::subgrid::ComputeEddingtonAccretionRateCGS(mparticle * MassUnits, SS->eta_disk));
        const Real accrate_cgs = static_cast<Real>(mdot * MassUnits / TimeUnits);
        max_mdot =
            (accrate_cgs > mdot_edd) ? static_cast<Real>(mdot_edd * TimeUnits / MassUnits) : mdot;
      }
      // Partition super-Eddington disk inflow between BH growth and bipolar jet ejecta.
      if (SmartStarBHJetFeedback && mdot_disk > Real(0)) {
        const double bh_mass_msun = SS->ReturnMass() * MassConversion / SolarMass;
        const Real eddrate_msun_yr =
            static_cast<Real>(enzo::subgrid::ComputeEddingtonAccretionRateCGS(
                                  bh_mass_msun * SolarMass, SS->eta_disk) *
                              yr_s / SolarMass);
        const Real accrate_msun_yr =
            static_cast<Real>(mdot_disk * yr_s * MassUnits / (SolarMass * TimeUnits));
        eta_jet = Real(1.3) * enzo::pow(SmartStarSpin, Real(2.0));
        SS->beta_jet = (Real(1.0) / SmartStarJetVelocity) * (Real(1.0) / SmartStarJetVelocity) *
                       Real(2.0) * eta_jet;
        const Real mdot_total = (m.dt_fixed > Real(0))
                                    ? ((SS->mass_in_accretion_sphere * CellVolume) / m.dt_fixed)
                                    : Real(0);
        const Real accretion_ratio = mdot_total / mdot_disk;
        SS->epsilon_deltat =
            enzo::min(Real(1.0), accretion_ratio * (Real(1.0) / (Real(1.0) - SS->eta_disk)) *
                                     (Real(1.0) / (Real(1.0) + SS->beta_jet)));
        SS->MassToBeEjected = Real(0.0);
        if (accrate_msun_yr > eddrate_msun_yr) {
          jet_super_edd = true;
          drain_mult = (Real(1.0) - eta_jet) + SS->beta_jet;
          mdot = mdot_disk * SS->epsilon_deltat * drain_mult;
          if (SmartStarEddingtonCap) {
            max_mdot *= SS->epsilon_deltat * drain_mult;
          }
        }
      }
    }

    // Step 6: Enqueue Gaussian-kernel sink drain with comoving momentum transfer.
    const Real eff_mdot = std::min(mdot, max_mdot);
    const double kernel_denom = st.weighted_density_sum * static_cast<double>(CellVolume);
    if (!(eff_mdot > Real(0)) || !(m.dt_fixed > Real(0)) || !(kernel_denom > 0.0)) {
      continue;
    }

    const FLOAT *p = SS->ReturnPosition();
    enzo::particles::SphereSinkRequest req{};
    req.sink_id = SS->ReturnID();
    req.pos[0] = p[0];
    req.pos[1] = p[1];
    req.pos[2] = p[2];
    req.radius = m.acc_rad;
    req.kernel_radius = m.kernel_rad;
    req.kernel_norm = 1.0 / kernel_denom;
    req.requested_mass_code = static_cast<double>(m.dt_fixed) * static_cast<double>(eff_mdot);
    req.max_cell_fraction = Real(0.5);
    req.rho_floor_override = Real(1.0e-10) * DensityFloor;
    req.min_level = ThisLevel;
    req.max_level = ThisLevel;
    req.include_ghost_zones = true;
    req.skip_under_subgrid_for_accounting = false;
    req.profile = enzo::particles::SinkDrainProfile::kGaussianKernelMass;
    req.kinematics = enzo::particles::SinkDrainKinematics::kComovingMomentumTransfer;
    sink_reqs.push_back(req);
    plans.push_back(DrainPlan{idx, jet_super_edd, eta_jet, drain_mult, m.dt_fixed});
  }

  // Execute distributed sinks collectively across all ranks overlapping accretion spheres.
  std::vector<enzo::particles::SphereSinkResult> sink_results;
  if (enzo::particles::ExecuteMultiGridSinks(LevelArray, ThisLevel, sink_reqs, sink_results) ==
      FAIL) {
    return FAIL;
  }

  for (std::size_t r = 0; r < sink_results.size(); ++r) {
    const auto &res = sink_results[r];
    if (!(res.drained_mass_msun > 0.0)) {
      continue;
    }
    const auto &pl = plans[r];
    ActiveParticleType_SmartStar *SS = metas[pl.meta_idx].ss;
    // Conserve linear momentum and partition drained mass into BH growth vs jet ejecta.
    const double dm_code = res.drained_mass_msun * msun_to_code_mass;
    const double old_m_code = SS->ReturnMass() * static_cast<double>(CellVolume);
    const double new_m_code = old_m_code + dm_code;
    if (new_m_code > 0.0) {
      Real new_vel[3];
      for (int d = 0; d < 3; ++d) {
        const double dp_code = res.drained_mom_msun_codevel[d] * msun_to_code_mass;
        new_vel[d] = static_cast<Real>((old_m_code * static_cast<double>(SS->vel[d]) + dp_code) /
                                       new_m_code);
      }
      SS->SetVelocity(new_vel);
    }

    const Real drained_rho = static_cast<Real>(dm_code / static_cast<double>(CellVolume));
    const Real drained_rate = (pl.dt_fixed > Real(0)) ? (drained_rho / pl.dt_fixed) : Real(0);
    Real growth_rate = drained_rate;
    if (pl.jet_super_edd && pl.drain_mult > Real(0)) {
      const Real disk_rate = drained_rate / pl.drain_mult;
      SS->MassToBeEjected = SS->beta_jet * disk_rate * pl.dt_fixed * CellVolume;
      growth_rate = disk_rate * (Real(1.0) - pl.eta_jet);
    }
    SS->AddMass(static_cast<double>(growth_rate * pl.dt_fixed));
  }

  return SUCCESS;
}

// Collects AccretionRadius refinement zones for all rank-local SmartStar particles from
// RankActiveParticleTable and deposits them onto level via deposit_refinement_zones.
// Runs collectively across MPI ranks on host; returns SUCCESS or FAIL.
int ActiveParticleType_SmartStar::SetFlaggingField(LevelHierarchyEntry *LevelArray[], int level,
                                                   int /*TopGridDims*/[], int SmartStarID) {
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_ss = ap_table.entries(SmartStarID);
  std::vector<enzo::particles::APRefinementZonePOD> local_zones;
  local_zones.reserve(local_ss.size());
  for (ActiveParticleType *base_ap : local_ss) {
    if (base_ap == nullptr) {
      continue;
    }
    const FLOAT *p = base_ap->ReturnPosition();
    enzo::particles::APRefinementZonePOD z{};
    z.pos[0] = p[0];
    z.pos[1] = p[1];
    z.pos[2] = p[2];
    z.radius =
        static_cast<Real>(static_cast<ActiveParticleType_SmartStar *>(base_ap)->AccretionRadius);
    local_zones.push_back(z);
  }
  return ap_table.deposit_refinement_zones(LevelArray, level, local_zones);
}

// Computes the feedback sphere radius in code length units at simulation Time and finest
// cell width dx (LengthUnits, TimeUnits convert CGS). Returns InfluenceRadius (falling
// back to AccretionRadius) during the 10 kyr protostellar stage; expands SMS particles
// with SmartStarSMSWindFeedback > 0 to max(radius, 3.5*dx), post-lifetime Pop III stars
// (> 1 kyr age) to max(PopIIISupernovaRadius, 3.5*dx), Pop II clusters to
// max(InfluenceRadius, 2*dx), and BHs to max(InfluenceRadius, AccretionRadius).
FLOAT ActiveParticleType_SmartStar::ComputeFeedbackRadius(FLOAT Time, FLOAT dx, Real LengthUnits,
                                                          Real TimeUnits) const {
  FLOAT radius =
      (InfluenceRadius > Real(0.0)) ? static_cast<FLOAT>(InfluenceRadius) : AccretionRadius;
  const Real Age = static_cast<Real>(Time - BirthTime);
  constexpr Real ProtostellarLifetime = 1e4;  // yr
  if ((ParticleClass == SMS || ParticleClass == POPIII) &&
      (Age < ProtostellarLifetime * yr_s / TimeUnits)) {
    return radius;
  }
  if (ParticleClass == SMS && SmartStarSMSWindFeedback > 0) {
    return enzo::max(radius, FLOAT(3.5) * dx);
  }
  if (ParticleClass == POPIII && Age > RadiationLifetime && Age * TimeUnits / Myr_s > 1e-3) {
    return enzo::max(static_cast<FLOAT>(PopIIISupernovaRadius * pc_cm / LengthUnits),
                     FLOAT(3.5) * dx);
  }
  if (ParticleClass == POPII) {
    return enzo::max(static_cast<FLOAT>(InfluenceRadius), FLOAT(2.0) * dx);
  }
  if (ParticleClass == BH) {
    return enzo::max(static_cast<FLOAT>(InfluenceRadius), AccretionRadius);
  }
  return radius;
}

// Purpose: Executes distributed multi-grid mechanical and thermal SmartStar feedback on
// MaximumRefinementLevel plus local BH bipolar supercell jets, followed by collective
// particle deletion (including exact pre-explosion mass logging for Pop III PISNe).
//
// Governing Physics & Equations:
//   - Protostellar accretion heating (Age < 1e4 yr): Hosokawa+ (2011) or Smith+ (2011) R_*.
//   - SMS CNO wind/envelope feedback (Nandal+ 2025b/2026) via kIndividualStarFeedback:
//     continuous linear ramp over (0.75 * tau_sms, tau_sms] (mode 1) or single collapse dump
//     at Age > tau_sms (mode 2), routing total metals through ResolveStarMetalField without
//     double-counting Metallicity + SNColour and tracking cumulative ejecta in Msun, followed
//     by direct collapse to BH.
//   - Pop III PISN disruption, Nomoto+ (2006) Type II / hypernova interpolation (25% remnant,
//     75% ejecta), or non-RT 3e4 K HII floor.
//   - Pop II clusters: continuous SNe from kStarClusterSNeStartMyr to kStarClusterSNeEndMyr.
//   - BHs: thermal feedback (5% coupling, optional MadauFit super-Eddington scaling,
//     100 kyr ramp) and bipolar jets along accreted spin (half-opening angle pi/360).
//
// Algorithm Steps:
//   Step 1: Compute unit conversions, Nomoto+ (2006) lookup tables, sync AP table, and
//           collectively ensure SMS yield tables are loaded when SmartStarSMSWindFeedback > 0.
//   Step 2: Filter owning-rank particles and queue deletions (< 1e-10 mass / ShouldDelete).
//   Step 3: Resolve feedback radius and define non-periodic boundary clamping helper.
//   Step 4: Queue protostellar heating, SMS CNO wind/collapse, Pop III SNe/PISN, or Pop II SNe.
//   Step 5: Queue BH thermal feedback and inject local supercell bipolar jets at fixed B.
//   Step 6: Execute distributed sources and apply collective particle removals.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   - Volume-normalized modes (kSupernova, kMbhThermal) preserve unclamped radii so energy
//     density matches normalization volume; local jet pass requires host read-write baryons.
int ActiveParticleType_SmartStar::SmartStarParticleFeedback(FLOAT dx,
                                                            LevelHierarchyEntry *LevelArray[],
                                                            int ThisLevel, int SmartStarID) {
  if (ThisLevel < MaximumRefinementLevel || SmartStarFeedback == FALSE ||
      LevelArray[ThisLevel] == NULL)
    return SUCCESS;

  const FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  const double MassUnits =
      static_cast<double>(DensityUnits) * std::pow(static_cast<double>(LengthUnits), 3);
  const double MassConversion = static_cast<double>(dx * dx * dx) * MassUnits;

  // Step 1: Resolve unit factors and select Nomoto+ (2006) hypernova vs Type II tables.
  static constexpr Real HypernovaMetals[5] = {3.36, 3.53, 5.48, 7.03, 8.59};      // Msun
  static constexpr Real HypernovaEnergy[5] = {10, 10, 20, 25, 30};                // 1e51 erg
  static constexpr Real CoreCollapseMetals[5] = {3.63, 4.41, 6.71, 8.95, 11.19};  // Msun
  static constexpr Real CoreCollapseEnergy[5] = {1, 1, 1, 1, 1};                  // 1e51 erg
  static Real SNExplosionMass[5] = {19.99, 25.0, 30.0, 35.0, 40.01};              // Msun
  const Real *SNExplosionMetals =
      (PopIIIUseHypernova == TRUE) ? HypernovaMetals : CoreCollapseMetals;
  const Real *SNExplosionEnergy =
      (PopIIIUseHypernova == TRUE) ? HypernovaEnergy : CoreCollapseEnergy;

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_ss = ap_table.entries(SmartStarID);

  const bool sms_winds_enabled = (SmartStarSMSWindFeedback > 0);
  if (sms_winds_enabled && !enzo::star::StellarYieldTableSet::instance().sms_loaded()) {
    const char *yfile = (SmartStarSMSYieldsFilename != nullptr) ? SmartStarSMSYieldsFilename : "";
    if (enzo::star::StellarYieldTableSet::instance().ensure_sms_loaded(yfile) == FAIL) {
      return FAIL;
    }
  }
  std::vector<field_type> yield_channel_fields;
  if (sms_winds_enabled) {
    yield_channel_fields = enzo::star::BuildIndividualStarYieldChannels();
    if (std::find(yield_channel_fields.begin(), yield_channel_fields.end(), SNColour) ==
        yield_channel_fields.end()) {
      const auto insert_pos = yield_channel_fields.empty() ? yield_channel_fields.end()
                                                           : (yield_channel_fields.begin() + 1);
      yield_channel_fields.insert(insert_pos, SNColour);
    }
  }
  std::vector<double> local_proxy_yields;
  bool aabb_built_all_levels = false;

  std::vector<enzo::particles::SphereSourceProxyPOD> fb_sources;
  std::vector<enzo::particles::ActiveParticleRemovalAction> removals;
  fb_sources.reserve(local_ss.size());

  // Step 2: Clamp non-periodic feedback spheres and queue sub-threshold deletions.
  auto clamp_sphere_to_domain = [&](const FLOAT pos[3], FLOAT rad) -> FLOAT {
    FLOAT dist_to_boundary = huge_number;
    for (int dim = 0; dim < MAX_DIMENSION; dim++) {
      if (IsDomainPeriodicAxis(dim)) {
        continue;
      }
      dist_to_boundary = enzo::min(dist_to_boundary, enzo::min(DomainRightEdge[dim] - pos[dim],
                                                               pos[dim] - DomainLeftEdge[dim]));
    }
    if (dist_to_boundary == huge_number) {
      return rad;
    }
    if (dist_to_boundary > FLOAT(0.0)) {
      return enzo::min(rad, dist_to_boundary);
    }
    return rad;
  };

  // Filter rank-local SmartStars owned by MyProcessorNumber; delete dead/tiny particles.
  for (ActiveParticleType *base_ap : local_ss) {
    if (base_ap == nullptr) {
      continue;
    }
    auto *SS = static_cast<ActiveParticleType_SmartStar *>(base_ap);
    auto *sg = static_cast<SmartStarGrid *>(SS->ReturnCurrentGrid());
    if (sg == nullptr || sg->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    if (SS->ReturnMass() < 1.0e-10 || SS->ShouldDelete()) {
      enzo::particles::ActiveParticleRemovalAction act{};
      act.id = SS->ReturnID();
      act.merged_into_id = -1;
      act.death_time = Time;
      act.pre_death_mass_msun = static_cast<Real>(SS->Mass * MassConversion / SolarMass);
      act.pre_death_code_mass = static_cast<Real>(SS->Mass);
      act.enabled_type_id = SmartStarID;
      act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
      removals.push_back(act);
      continue;
    }

    // Step 3: Build distributed proxy; keep radius unclamped for volume-normalized modes.
    const Real dt = static_cast<Real>(sg->ReturnTimeStep());
    const Real Age = static_cast<Real>(Time - SS->BirthTime);
    const FLOAT *pos = SS->ReturnPosition();
    const int orig_star_type = (SS->ParticleClass == POPIII) ? PopIII : NormalStar;
    const Real *vel = SS->ReturnVelocity();
    const FLOAT fb_radius =
        clamp_sphere_to_domain(pos, SS->ComputeFeedbackRadius(Time, dx, LengthUnits, TimeUnits));

    auto push_source = [&](enzo::particles::DistributedSourceMode mode, FLOAT rad, double ej_rho,
                           double ej_u, double ej_metal) {
      const bool uses_volume_norm = (mode == enzo::particles::DistributedSourceMode::kSupernova ||
                                     mode == enzo::particles::DistributedSourceMode::kMbhThermal);
      const FLOAT r_clamped = uses_volume_norm ? rad : clamp_sphere_to_domain(pos, rad);
      if (!(r_clamped > FLOAT(0.0))) {
        return;
      }
      enzo::particles::SphereSourceProxyPOD src{};
      src.pos[0] = pos[0];
      src.pos[1] = pos[1];
      src.pos[2] = pos[2];
      src.vel[0] = vel[0];
      src.vel[1] = vel[1];
      src.vel[2] = vel[2];
      src.ejecta_density = ej_rho;
      src.ejecta_metal_density = ej_metal;
      src.ejecta_thermal_energy = ej_u;
      src.radius = static_cast<Real>(r_clamped);
      src.source_id = SS->ReturnID();
      src.star_type = orig_star_type;
      src.mode = static_cast<std::int32_t>(mode);
      src.min_level = ThisLevel;
      src.max_level = ThisLevel;
      src.yield_offset = -1;
      fb_sources.push_back(src);
    };

    // Step 4 (1): Protostellar accretion thermal feedback for Pop III and SMS (< 1e4 yr).
    constexpr Real ProtostellarLifetime = 1e4;
    if ((SS->ParticleClass == SMS || SS->ParticleClass == POPIII) &&
        (Age < ProtostellarLifetime * yr_s / TimeUnits)) {
      const double StellarMass = SS->Mass * MassConversion / SolarMass;
      if (fb_radius > FLOAT(0.0) && StellarMass > 0.0) {
        Real AccretionRate =
            static_cast<Real>(SS->CurrentAccretionRate() * MassUnits / (SolarMass * TimeUnits));
        AccretionRate = enzo::max(AccretionRate, tiny_number);
        Real StarRadius = Real(0);
        if (SS->ParticleClass == SMS) {
          StarRadius = static_cast<Real>(2600.0 * std::sqrt(StellarMass / 100.0));
        } else {
          StarRadius = GetStellarRadius(static_cast<Real>(StellarMass),
                                        AccretionRate * static_cast<Real>(yr_s));
        }
        StarRadius = enzo::max(StarRadius, Real(1e-3));
        const double L_acc_cgs = GravConst * (StellarMass * SolarMass) *
                                 (static_cast<double>(AccretionRate) * SolarMass) /
                                 (static_cast<double>(StarRadius) * SolarRadius);
        const double E_tot_cgs = L_acc_cgs * static_cast<double>(dt) * TimeUnits;
        const double V_fb_cgs =
            (4.0 / 3.0) * pi * std::pow(static_cast<double>(fb_radius * LengthUnits), 3);
        const double u_vol =
            (E_tot_cgs / V_fb_cgs) / (DensityUnits * VelocityUnits * VelocityUnits);
        const double avg_rho = static_cast<double>(SS->mass_in_accretion_sphere);
        const double u_spec =
            (avg_rho > static_cast<double>(tiny_number)) ? (u_vol / avg_rho) : u_vol;
        push_source(enzo::particles::DistributedSourceMode::kThermalSpecific, fb_radius, 0.0,
                    u_spec, 0.0);
      }
      continue;
    }

    /* 2. SMS CNO wind/envelope feedback (Nandal et al. 2025b) and collapse to DCBH */
    if (SS->ParticleClass == SMS) {
      const bool at_collapse = (Age > SS->RadiationLifetime && Age * TimeUnits / Myr_s > 1e-3);
      if (sms_winds_enabled) {
        const auto &yields = enzo::star::StellarYieldTableSet::instance();
        const double sg_dx = static_cast<double>(sg->GetCellWidth(0, 0));
        const double sg_mass_conv =
            (sg_dx > 0.0) ? (sg_dx * sg_dx * sg_dx * MassUnits) : MassConversion;
        const double cur_mass_msun = std::max(0.0, SS->Mass * sg_mass_conv / SolarMass);
        const double already_ej_msun = std::max(0.0, static_cast<double>(SS->SMSEjectedMass));
        const double m_tot_msun = cur_mass_msun + already_ej_msun;
        const double age_now = static_cast<double>(Age);
        const double tau_sms = SS->RadiationLifetime;
        double f_cum = 0.0;
        if (SmartStarSMSWindFeedback == 2) {
          f_cum = at_collapse ? 1.0 : 0.0;
        } else if (at_collapse) {
          f_cum = 1.0;
        } else if (tau_sms > 0.0 && age_now > 0.75 * tau_sms) {
          f_cum = std::clamp((age_now - 0.75 * tau_sms) / (0.25 * tau_sms), 0.0, 1.0);
        }

        if (f_cum > 0.0 && m_tot_msun > 0.0 && cur_mass_msun > 0.0) {
          const auto smode = static_cast<enzo::star::SmsMassLossMode>(SmartStarSMSMassLossMode);
          const double z_star = std::max(0.0, static_cast<double>(SS->Metallicity));
          const bool is_pop3 = (PopIIIMetalCriticalFraction > Real(0.0))
                                   ? (z_star <= static_cast<double>(PopIIIMetalCriticalFraction))
                                   : (z_star <= 0.0);
          const double y_mej =
              std::max(0.0, yields.interpolate_sms_yield_msun(smode, m_tot_msun, z_star, -1));
          // Retain >= 1e-6 Msun so the collapsed DCBH stays above the 1e-10 deletion floor.
          const double max_drain_msun = std::max(0.0, cur_mass_msun - 1.0e-6);
          const double dm_ej_msun =
              std::clamp(f_cum * y_mej - already_ej_msun, 0.0, max_drain_msun);
          if (dm_ej_msun > 0.0 && y_mej > 0.0) {
            const double frac_step = dm_ej_msun / y_mej;
            const double dm_metal_msun =
                std::min(dm_ej_msun, frac_step * std::max(0.0, yields.interpolate_sms_yield_msun(
                                                                   smode, m_tot_msun, z_star, 0)));
            double dm_h_msun = frac_step * std::max(0.0, yields.interpolate_sms_yield_msun(
                                                             smode, m_tot_msun, z_star, 1));
            double dm_he_msun = frac_step * std::max(0.0, yields.interpolate_sms_yield_msun(
                                                              smode, m_tot_msun, z_star, 2));
            const double target_prim_msun = std::max(0.0, dm_ej_msun - dm_metal_msun);
            const double raw_prim_msun = dm_h_msun + dm_he_msun;
            if (raw_prim_msun > 0.0) {
              const double prim_scale = target_prim_msun / raw_prim_msun;
              dm_h_msun *= prim_scale;
              dm_he_msun *= prim_scale;
            } else {
              const double fh =
                  std::clamp(static_cast<double>(CoolData.HydrogenFractionByMass), 0.0, 1.0);
              dm_h_msun = fh * target_prim_msun;
              dm_he_msun = (1.0 - fh) * target_prim_msun;
            }

            const double msun_to_code_mass = (MassUnits > 0.0) ? (SolarMass / MassUnits) : 0.0;
            const double energy_units_erg =
                MassUnits * static_cast<double>(VelocityUnits) * static_cast<double>(VelocityUnits);
            const double erg_to_code_energy =
                (energy_units_erg > 0.0) ? (1.0 / energy_units_erg) : 0.0;
            const double v_wind_cms =
                std::max(0.0, static_cast<double>(SmartStarSMSWindVelocityKmS)) * km_cm;
            const double e_wind_code =
                0.5 * (dm_ej_msun * SolarMass) * v_wind_cms * v_wind_cms * erg_to_code_energy;

            if (!aabb_built_all_levels) {
              enzo::particles::HierarchyAABBIndex::instance().ensure_built(
                  LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
              aabb_built_all_levels = true;
            }
            enzo::particles::SphereSourceProxyPOD prx{};
            for (int d = 0; d < 3; ++d) {
              prx.pos[d] = pos[d];
              prx.vel[d] = vel[d];
            }
            prx.ejecta_density = dm_ej_msun * msun_to_code_mass;
            prx.ejecta_metal_density = dm_metal_msun * msun_to_code_mass;
            prx.ejecta_h_mass = dm_h_msun * msun_to_code_mass;
            prx.ejecta_he_mass = dm_he_msun * msun_to_code_mass;
            prx.radius =
                static_cast<Real>(SS->ComputeFeedbackRadius(Time, dx, LengthUnits, TimeUnits));
            prx.source_id = SS->ReturnID();
            prx.star_type = is_pop3 ? PopIII : NormalStar;
            prx.mode = static_cast<std::int32_t>(
                enzo::particles::DistributedSourceMode::kIndividualStarFeedback);
            prx.min_level = 0;
            prx.max_level = MAX_DEPTH_OF_HIERARCHY - 1;
            prx.overlap_nsample = enzo::star::GlobalIndividualStarParams().feedback_overlap_sample;

            const std::size_t prev_sz = local_proxy_yields.size();
            if (!yield_channel_fields.empty()) {
              prx.yield_offset = static_cast<std::int32_t>(prev_sz);
              const int g_metal_idx = sg->FindBaryonFieldIndex(::Metallicity);
              const int g_sncol_idx = sg->FindBaryonFieldIndex(SNColour);
              const int resolved_metal_idx = enzo::subgrid::ResolveStarMetalField(
                  g_metal_idx, g_sncol_idx, is_pop3 ? PopIII : NormalStar);
              const field_type target_total_metal_ft =
                  (resolved_metal_idx >= 0 && resolved_metal_idx == g_sncol_idx) ? SNColour
                                                                                 : ::Metallicity;
              for (field_type ft : yield_channel_fields) {
                double ym = 0.0;
                if (ft == target_total_metal_ft || (ft == MetalPopIIIDensity && is_pop3) ||
                    ft == MetalWindMassiveDensity) {
                  ym = dm_metal_msun;
                } else if (enzo::chem::is_primary_element_density(ft) ||
                           (is_pop3 && enzo::chem::is_pop3_element_density(ft))) {
                  const int anum = enzo::chem::element_atomic_number(ft);
                  if (anum >= 3 && anum <= enzo::chem::kMaxAtomicNumber) {
                    ym = frac_step * std::max(0.0, yields.interpolate_sms_yield_msun(
                                                       smode, m_tot_msun, z_star, anum));
                  }
                }
                local_proxy_yields.push_back(ym * msun_to_code_mass);
              }
            } else {
              prx.yield_offset = -1;
            }

            const double kin_frac = (e_wind_code > 0.0) ? 1.0 : 0.0;
            bool norm_ok = enzo::particles::NormalizeIndividualStarSourceProxy(
                LevelArray, prx, e_wind_code, kin_frac);
            if (!norm_ok) {
              const Real coarse_fallback_r =
                  std::max(prx.radius,
                           static_cast<Real>(0.75 * static_cast<double>(dx) *
                                             std::pow(static_cast<double>(RefineBy), ThisLevel)));
              prx.radius = coarse_fallback_r;
              norm_ok = enzo::particles::NormalizeIndividualStarSourceProxy(LevelArray, prx,
                                                                            e_wind_code, kin_frac);
            }
            if (norm_ok) {
              fb_sources.push_back(prx);
              const double dm_part = dm_ej_msun * SolarMass / sg_mass_conv;
              const double pre_wind_mass = SS->Mass;
              SS->Mass = std::max(0.0, pre_wind_mass - dm_part);
              const double actual_dm_part = pre_wind_mass - SS->Mass;
              if (SS->oldmass >= Real(0.0)) {
                const double om = static_cast<double>(SS->oldmass);
                if (std::abs(pre_wind_mass - om) <=
                    16.0 * static_cast<double>(enzo::real_epsilon) * std::max(1.0, pre_wind_mass)) {
                  SS->oldmass = static_cast<Real>(SS->Mass);
                } else {
                  SS->oldmass = std::max(Real(0.0), static_cast<Real>(om - actual_dm_part));
                }
              }
              SS->SMSEjectedMass += static_cast<Real>(dm_ej_msun);
            } else {
              local_proxy_yields.resize(prev_sz);
            }
          }
        }
      }
      if (at_collapse) {
        SS->ParticleClass = BH;
        SS->StellarAge = SS->RadiationLifetime;
        SS->RadiationLifetime = 1e20;
      }
      continue;
    }

    /* 3. Pop III end-of-life supernova / PISN true deletion / direct collapse / HII fallback */
    if (SS->ParticleClass == POPIII) {
      const double StellarMass = SS->Mass * MassConversion / SolarMass;
      if (Age > SS->RadiationLifetime && Age * TimeUnits / Myr_s > 1e-3) {
        const FLOAT Radius = enzo::max(
            static_cast<FLOAT>(PopIIISupernovaRadius * pc_cm / LengthUnits), FLOAT(3.5) * dx);
        const double EjectaVolume =
            (4.0 / 3.0) * pi * std::pow(static_cast<double>(Radius * LengthUnits), 3);

        if (enzo::star::IsPISNMass(StellarMass)) {
          const double ej_rho = StellarMass * SolarMass / EjectaVolume / DensityUnits;
          const double he_core = enzo::star::ComputePISNHeliumCoreMass(StellarMass);
          const double sn_energy = enzo::star::ComputePISNEnergyErgs(StellarMass);
          const double ej_metal = he_core * SolarMass / EjectaVolume / DensityUnits;
          const double ej_u = sn_energy / (StellarMass * SolarMass) / VelocityUnits / VelocityUnits;
          push_source(enzo::particles::DistributedSourceMode::kSupernova, Radius, ej_rho, ej_u,
                      ej_metal);

          // Queue physical PISN deletion preserving exact pre-explosion StellarMass
          // (never * tiny_number).
          enzo::particles::ActiveParticleRemovalAction act{};
          act.id = SS->ReturnID();
          act.merged_into_id = -1;
          act.death_time = Time;
          act.pre_death_mass_msun = static_cast<Real>(StellarMass);
          act.pre_death_code_mass = static_cast<Real>(SS->Mass);
          act.enabled_type_id = SmartStarID;
          act.reason = enzo::particles::ParticleDeletionReason::kPairInstabilitySN;
          removals.push_back(act);
          // Interpolate Nomoto+ (2006) Type II/hypernova yields; leave 25% compact remnant.
        } else if (enzo::star::IsTypeIIMass(StellarMass)) {
          double SNEnergy = 1e51;
          double MetalMass = 0.0;
          if (StellarMass < 20.0) {
            SNEnergy = 1e51;
            MetalMass = 0.1077 + 0.3383 * (StellarMass - 11.0);
          } else {
            int bin = 0;
            for (int b = 0; b < 4; ++b) {
              if (static_cast<Real>(StellarMass) >= SNExplosionMass[b]) {
                bin = b;
              }
            }
            const Real frac = (static_cast<Real>(StellarMass) - SNExplosionMass[bin]) /
                              (SNExplosionMass[bin + 1] - SNExplosionMass[bin]);
            SNEnergy = 1e51 * (SNExplosionEnergy[bin] +
                               frac * (SNExplosionEnergy[bin + 1] - SNExplosionEnergy[bin]));
            MetalMass = SNExplosionMetals[bin] +
                        frac * (SNExplosionMetals[bin + 1] - SNExplosionMetals[bin]);
          }
          // Convert progenitor to BH and enqueue 75% ejecta mass, metals, and energy.
          const double RemnantMass = 0.25 * StellarMass;
          const double EjectaMass = StellarMass - RemnantMass;
          MetalMass = std::min(MetalMass, EjectaMass);
          SS->ParticleClass = BH;
          SS->Mass = RemnantMass * SolarMass / MassConversion;
          SS->oldmass = static_cast<Real>(SS->Mass);
          SS->StellarAge = SS->RadiationLifetime;
          SS->RadiationLifetime = 1e20;
          const double ej_rho = EjectaMass * SolarMass / EjectaVolume / DensityUnits;
          const double ej_metal = MetalMass * SolarMass / EjectaVolume / DensityUnits;
          const double ej_u = SNEnergy / (EjectaMass * SolarMass) / VelocityUnits / VelocityUnits;
          push_source(enzo::particles::DistributedSourceMode::kSupernova, Radius, ej_rho, ej_u,
                      ej_metal);
        } else {
          SS->ParticleClass = BH;
          SS->StellarAge = SS->RadiationLifetime;
          SS->RadiationLifetime = 1e20;
        }
        // Non-RT fallback: impose 3e4 K HII-region floor around massive (> 500 Msun) Pop III.
      } else if (StellarMass > 500.0 &&
                 (!RadiativeTransfer || SmartStarStellarRadiativeFeedback == FALSE)) {
        const Real hii_region_temp = Real(3e4);
        const double u_floor =
            static_cast<double>(kboltz * hii_region_temp / ((Gamma - Real(1.0)) * Real(0.6) * mh)) /
            (static_cast<double>(VelocityUnits) * static_cast<double>(VelocityUnits));
        push_source(enzo::particles::DistributedSourceMode::kThermalOverwrite, fb_radius, 0.0,
                    u_floor, 0.0);
      }
      continue;
    }

    /* 4. Pop II star cluster continuous supernova feedback (4 Myr to 20 Myr) */
    if (SS->ParticleClass == POPII) {
      const double AgeInMyr = static_cast<double>(Age) * TimeUnits / Myr_s;
      if (AgeInMyr > enzo::star::kStarClusterSNeStartMyr &&
          AgeInMyr < enzo::star::kStarClusterSNeEndMyr) {
        const FLOAT PopIIRadius =
            enzo::max(static_cast<FLOAT>(SS->InfluenceRadius), FLOAT(2.0) * dx);
        const double StellarMass = SS->Mass * MassConversion / SolarMass;
        const double sn_window_s =
            (enzo::star::kStarClusterSNeEndMyr - enzo::star::kStarClusterSNeStartMyr) * Myr_s;
        double Delta_SF = StarMassEjectionFraction * StellarMass * dt * TimeUnits / sn_window_s;
        Delta_SF = std::min(Delta_SF, 0.5 * StellarMass);
        if (Delta_SF > 0.0) {
          const double EjectaVolume =
              (4.0 / 3.0) * pi * std::pow(static_cast<double>(PopIIRadius * LengthUnits), 3);
          const double ej_rho = Delta_SF * SolarMass / EjectaVolume / DensityUnits;
          const double ej_metal = ej_rho * StarMetalYield;
          const double ej_u = StarClusterSNEnergy / SolarMass / (VelocityUnits * VelocityUnits);
          push_source(enzo::particles::DistributedSourceMode::kSupernova, PopIIRadius, ej_rho, ej_u,
                      ej_metal);
          SS->Mass -= Delta_SF * SolarMass / MassConversion;
          SS->oldmass = static_cast<Real>(SS->Mass);
        }
      }
      continue;
    }

    // Step 5 (5): Black hole thermal feedback and local supercell bipolar jet injection.
    if (SS->ParticleClass == BH && SmartStarBHFeedback == TRUE) {
      constexpr Real kRampTimeYr = Real(100000.0);
      if (SmartStarBHThermalFeedback == TRUE) {
        const Real mdot = SS->CurrentAccretionRate();
        if (mdot > Real(0.0)) {
          Real epsilon = SS->eta_disk / (Real(1.0) - SS->eta_disk);
          const double accrate = mdot * MassUnits / (SolarMass * TimeUnits) * yr_s;
          const double mdot_cgs = mdot * MassUnits / TimeUnits;
          const FLOAT MBHRadius =
              enzo::max(static_cast<FLOAT>(SS->InfluenceRadius), SS->AccretionRadius);
          const double EjectaVolume =
              (4.0 / 3.0) * pi * std::pow(static_cast<double>(MBHRadius), 3);
          const double BHMass = SS->ReturnMass() * MassConversion / SolarMass;
          const double eddrate =
              enzo::subgrid::ComputeEddingtonAccretionRateCGS(BHMass * SolarMass, SS->eta_disk) *
              yr_s / SolarMass;

          // Apply MadauFit super-Eddington efficiency scaling and 100 kyr linear ramp.
          if (SmartStarSuperEddingtonAdjustment == TRUE && accrate > eddrate) {
            const Real mue = Real(1.22), a = Real(0.7);
            const double Ledd =
                4.0 * pi * GravConst * BHMass * SolarMass * mh * mue * clight / sigma_thompson;
            const double medddot = 16.0 * Ledd / (clight * clight);
            const double LSuperEdd = Ledd * MadauFit(a, accrate * SolarMass / yr_s, medddot);
            epsilon = static_cast<Real>(LSuperEdd / (mdot_cgs * clight * clight));
          }

          const double SmartStarDiskEnergyCoupling = 0.05;
          double ej_u_vol = SmartStarDiskEnergyCoupling * static_cast<double>(epsilon) *
                            static_cast<double>(dt) * static_cast<double>(mdot) * clight * clight /
                            (static_cast<double>(VelocityUnits) *
                             static_cast<double>(VelocityUnits) * EjectaVolume);
          const Real BH_Age = static_cast<Real>((Age - SS->StellarAge) * TimeUnits / yr_s);
          if (BH_Age < kRampTimeYr) {
            ej_u_vol *= static_cast<double>(enzo::max(BH_Age / kRampTimeYr, Real(0.0)));
          }
          if (ej_u_vol > 0.0) {
            push_source(enzo::particles::DistributedSourceMode::kMbhThermal, MBHRadius, 0.0,
                        ej_u_vol, 0.0);
          }
        }
      }

      // Local BH bipolar jets on MaximumRefinementLevel inside non-ghost supercell margin.
      if (SmartStarBHJetFeedback == TRUE && SS->level >= MaximumRefinementLevel) {
        if ((SS->NotEjectedMass + SS->MassToBeEjected) * MassUnits / SolarMass >= 1e-10) {
          sg->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          const int ibuff = NumberOfGhostZones;
          constexpr int kSupercell = 1;
          const int ic = static_cast<int>((pos[0] - sg->CellLeftEdge[0][0]) / dx);
          const int jc = static_cast<int>((pos[1] - sg->CellLeftEdge[1][0]) / dx);
          const int kc = static_cast<int>((pos[2] - sg->CellLeftEdge[2][0]) / dx);
          if (ic >= ibuff && ic <= sg->GridDimension[0] - ibuff - 1 && jc >= ibuff &&
              jc <= sg->GridDimension[1] - ibuff - 1 && kc >= ibuff &&
              kc <= sg->GridDimension[2] - ibuff - 1) {
            const Real mdot = SS->CurrentAccretionRate();
            const double BHMass = SS->ReturnMass() * MassConversion / SolarMass;
            const double eddrate =
                enzo::subgrid::ComputeEddingtonAccretionRateCGS(BHMass * SolarMass, SS->eta_disk) *
                yr_s / SolarMass;
            const double AccretionRate = mdot * MassUnits / (SolarMass * TimeUnits);
            Real MassEjected = SS->NotEjectedMass + SS->MassToBeEjected;
            SS->NotEjectedMass = MassEjected;
            SS->MassToBeEjected = Real(0.0);

            const double edd_ratio = (eddrate > 0.0) ? (AccretionRate * yr_s / eddrate) : 0.0;
            const Real BH_Age_yr = static_cast<Real>((Age - SS->StellarAge) * TimeUnits / yr_s);
            // Hold 1 Msun reserve un-ejected and compute jet axis from accreted spin (+z).
            if (SS->NotEjectedMass * MassUnits / SolarMass > SS->EjectedMassThreshold &&
                AccretionRate > 0.0 && edd_ratio > 1.0 && BH_Age_yr >= kRampTimeYr &&
                ic >= ibuff + kSupercell && ic <= sg->GridDimension[0] - ibuff - kSupercell - 1 &&
                jc >= ibuff + kSupercell && jc <= sg->GridDimension[1] - ibuff - kSupercell - 1 &&
                kc >= ibuff + kSupercell && kc <= sg->GridDimension[2] - ibuff - kSupercell - 1) {
              const Real MassKeptInReserve =
                  enzo::max(MassEjected - static_cast<Real>(SolarMass / MassUnits), Real(0.0));
              MassEjected -= MassKeptInReserve;
              if (SS->CalculateAccretedAngularMomentum() == FAIL) {
                return FAIL;
              }
              const Real L_x = SS->Accreted_angmom[0];
              const Real L_y = SS->Accreted_angmom[1];
              const Real L_z = SS->Accreted_angmom[2];
              const Real L_s = std::sqrt(L_x * L_x + L_y * L_y + L_z * L_z);
              Real nx_L = Real(0), ny_L = Real(0), nz_L = Real(1);
              if (L_s > tiny_number) {
                nx_L = L_x / L_s;
                ny_L = L_y / L_s;
                nz_L = L_z / L_s;
              }
              constexpr int kMaxSupercell = 1000;
              enzo::subgrid::SupercellJetEdge jet_edges[kMaxSupercell];
              int n_cell_inside = 0;
              const Real costheta = static_cast<Real>(std::cos(pi / 360.0));
              const int n_cell_edge = enzo::subgrid::CollectSupercellJetEdges(
                  ic, jc, kc, sg->GetGridDimension(0), sg->GetGridDimension(1), kSupercell, nx_L,
                  ny_L, nz_L, costheta, kMaxSupercell, jet_edges, &n_cell_inside);
              // Guard jet speed (< 0.99 c) and resolve EOS/species field indices on host.
              if (n_cell_edge > 0) {
                const Real MBHJetsVelocity = clight * SmartStarJetVelocity / VelocityUnits;
                if (MBHJetsVelocity * VelocityUnits > 0.99 * clight) {
                  ENZO_VFAIL("SmartStarParticleFeedback: ultra-relativistic jet velocity {:g} c\n",
                             MBHJetsVelocity * VelocityUnits / clight);
                }
                int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
                int B1Num = 0, B2Num = 0, B3Num = 0;
                sg->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                               B1Num, B2Num, B3Num);
                enzo::subgrid::SpeciesIndices sp;
                if (MultiSpecies) {
                  sg->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm,
                                            sp.h2i, sp.h2ii, sp.di, sp.dii, sp.hdi);
                }
                const bool is_zeus = enzo::eos::is_zeus_hydro();
                const bool is_mhd = enzo::eos::is_mhd_active();
                const bool use_dual = (GENum >= 0 && DualEnergyFormalism != 0);
                const Real cell_vol = static_cast<Real>(dx * dx * dx);
                const Real rho_jet = MassEjected / (static_cast<Real>(n_cell_edge) * cell_vol);
                // Inject bipolar jet mass/momentum at fixed B and specific internal energy,
                // then scale MultiSpecies proportionally and keep reserve mass un-ejected.
                for (int je = 0; je < n_cell_edge; ++je) {
                  const int idx = jet_edges[je].index;
                  const int dir_sign = enzo::sign(
                      jet_edges[je].nx * nx_L + jet_edges[je].ny * ny_L + jet_edges[je].nz * nz_L);
                  const Real pre_rho = sg->BaryonField[DensNum][idx];
                  const Real vx_o = sg->BaryonField[Vel1Num][idx];
                  const Real vy_o = sg->BaryonField[Vel2Num][idx];
                  const Real vz_o = sg->BaryonField[Vel3Num][idx];
                  const Real bx = is_mhd ? sg->BaryonField[B1Num][idx] : Real(0);
                  const Real by = is_mhd ? sg->BaryonField[B2Num][idx] : Real(0);
                  const Real bz = is_mhd ? sg->BaryonField[B3Num][idx] : Real(0);
                  const Real ge_f = use_dual ? sg->BaryonField[GENum][idx] : Real(0);
                  const Real old_ge = enzo::eos::extract_internal_energy(
                      sg->BaryonField[TENum][idx], ge_f, pre_rho, vx_o, vy_o, vz_o, bx, by, bz,
                      use_dual, is_mhd, is_zeus);
                  const Real post_rho = pre_rho + rho_jet;
                  const Real vx_n =
                      (pre_rho * vx_o + rho_jet * dir_sign * nx_L * MBHJetsVelocity) / post_rho;
                  const Real vy_n =
                      (pre_rho * vy_o + rho_jet * dir_sign * ny_L * MBHJetsVelocity) / post_rho;
                  const Real vz_n =
                      (pre_rho * vz_o + rho_jet * dir_sign * nz_L * MBHJetsVelocity) / post_rho;
                  // Update cell momentum and energy at fixed B, then scale species fractions.
                  sg->BaryonField[Vel1Num][idx] = vx_n;
                  sg->BaryonField[Vel2Num][idx] = vy_n;
                  sg->BaryonField[Vel3Num][idx] = vz_n;
                  sg->BaryonField[DensNum][idx] = post_rho;
                  Real *ge_ptr = use_dual ? &sg->BaryonField[GENum][idx] : nullptr;
                  enzo::eos::update_mass_and_thermal_at_fixed_B(
                      post_rho, vx_n, vy_n, vz_n, bx, by, bz, old_ge, sg->BaryonField[TENum][idx],
                      ge_ptr, use_dual, is_mhd, is_zeus);
                  const double inc =
                      (pre_rho > tiny_number) ? static_cast<double>(post_rho / pre_rho) : 1.0;
                  enzo::subgrid::ScaleMultiSpeciesAtCell(sg->BaryonField, idx, MultiSpecies, sp,
                                                         inc);
                }
                SS->NotEjectedMass = MassKeptInReserve;
                SS->EjectedMassThreshold = Real(1.0);
              }
            }
          }
        }
      }
    }
  }

  // Step 6: Execute distributed sources and collectively delete expired/PISN particles.
  const int exec_call_level = sms_winds_enabled ? 0 : ThisLevel;
  const std::vector<field_type> *ych_ptr =
      (sms_winds_enabled && !yield_channel_fields.empty()) ? &yield_channel_fields : nullptr;
  const std::vector<double> *yval_ptr =
      (sms_winds_enabled && !yield_channel_fields.empty()) ? &local_proxy_yields : nullptr;
  if (enzo::particles::ExecuteMultiGridSources(LevelArray, exec_call_level, fb_sources, -1, ych_ptr,
                                               yval_ptr) == FAIL) {
    return FAIL;
  }
  return ap_table.apply_removals_collective(removals, LevelArray, ThisLevel);
}

bool ActiveParticleType_SmartStar::IsARadiationSource(FLOAT Time) {
  if (BH == ParticleClass)
    return (SmartStarBHRadiativeFeedback == TRUE) ? true : false;
  if (POPIII == ParticleClass || SMS == ParticleClass || POPII == ParticleClass)
    return (SmartStarStellarRadiativeFeedback == TRUE) ? true : false;
  return false;
}

// Updates accretion-rate history vectors (AccretionRate, AccretionRateTime, oldmass) for
// rank-local SmartStars when elapsed time exceeds TIMEGAP * dt or TimeIndex <= 0. Stores
// (dm / dt) * dx^3 in code accretion units; converts via MassUnits / TimeUnits to Msun/yr
// to switch POPIII <-> SMS across CRITICAL_ACCRETION_RATE when dx_pc < SMS_RESOLUTION.
// Runs on host using RankActiveParticleTable; returns SUCCESS.
int ActiveParticleType_SmartStar::UpdateAccretionRateStats(FLOAT dx,
                                                           LevelHierarchyEntry *LevelArray[],
                                                           int ThisLevel, int SmartStarID) {
  if (LevelArray[ThisLevel] == NULL)
    return SUCCESS;
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  double MassUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  double MassConversion = (double)(dx * dx * dx * double(MassUnits));  //convert to g
  MassConversion = MassConversion / SolarMass;
  Real ctime = LevelArray[ThisLevel]->GridData->ReturnTime();
  const FLOAT dx_pc = dx * LengthUnits / pc_cm;
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  for (ActiveParticleType *base_ap : ap_table.entries(SmartStarID)) {
    if (base_ap == nullptr) {
      continue;
    }
    grid *APGrid = base_ap->ReturnCurrentGrid();
    if (APGrid != nullptr && MyProcessorNumber == APGrid->ReturnProcessorNumber()) {
      auto *SS = static_cast<ActiveParticleType_SmartStar *>(base_ap);
      const Real prev_time = SS->CurrentAccretionRateTime();
#if SSDEBUG
      enzo::print("{}: deltatime = {:f} years\t TIMEGAP = {} timesteps\n", __FUNCTION__,
                  (ctime - prev_time) * TimeUnits / yr_s, static_cast<int>(TIMEGAP));
#endif
      // Update when the time between stored rates exceeds TIMEGAP timesteps (or first sample)
      if ((ctime - prev_time > (TIMEGAP * APGrid->ReturnTimeStep())) || SS->TimeIndex <= 0) {
        Real omass = SS->oldmass;
        Real cmass = base_ap->ReturnMass();
        if (cmass < Real(1e-10)) {
          continue;
        }
        if (cmass - omass < Real(-1e-10)) {  // Can happen after a restart due to rounding
          SS->Mass = omass;
          cmass = omass;
        }

        // Compute average accretion rate over [otime, ctime] and append sample to history.
        Real otime = prev_time;
        if (otime < Real(0.0) && !SS->AccretionRateTime.empty()) {
          otime = SS->AccretionRateTime[0];
        }
        Real deltatime = ctime - otime;
        Real accrate = (deltatime > Real(0.0)) ? (cmass - omass) / deltatime : Real(0.0);

        SS->PushAccretionSample(accrate * dx * dx * dx, ctime);
        SS->oldmass = cmass;
        const Real latest_rate_msun_yr =
            (SS->CurrentAccretionRate() * MassUnits / TimeUnits) * yr_s / SolarMass;
        if (debug) {
          enzo::print(stdout, "old_mass = {:e} Msolar\t cmass = {:e} Msolar\n",
                      omass * MassConversion, cmass * MassConversion);
          enzo::print(stdout,
                      "accrate = {:e} Msolar/yr\t accratetime = {:e} yrs \t deltatime = {:f} yrs\t "
                      "index = {}\t Particle Mass = {:e} Msolar\t Class = {}\n",
                      latest_rate_msun_yr, (SS->CurrentAccretionRateTime() * TimeUnits) / yr_s,
                      deltatime * TimeUnits / yr_s, SS->TimeIndex,
                      SS->ReturnMass() * MassConversion, SS->ParticleClass);
        }
        // Hysteretic POPIII <-> SMS transition at CRITICAL_ACCRETION_RATE when resolved.
        if (SS->ParticleClass <= SMS && dx_pc < SMS_RESOLUTION) {
          if (latest_rate_msun_yr > CRITICAL_ACCRETION_RATE) {
            if (SS->ParticleClass == POPIII && debug) {
              enzo::print("{}: UPDATE: ParticleClass switching from POPIII to SMS\n", __FUNCTION__);
            }
            SS->ParticleClass = SMS;
          } else {
            Real Age = Time - SS->BirthTime;
            if (Age * TimeUnits / yr_s > 1e4 && SS->ParticleClass == SMS &&
                SS->SMSEjectedMass <= Real(0.0)) {
              if (debug) {
                enzo::print(
                    "{}: WARNING: ParticleClass switching from SMS to POPIII (deltatime = {:f} "
                    "kyrs)\n",
                    __FUNCTION__, deltatime * TimeUnits / (yr_s * 1e3));
                enzo::print(
                    "{}: WARNING: Accretion Rate = {:f} Msolar/yr. Critical rate = {:f} "
                    "Msolar/yr\n",
                    __FUNCTION__, latest_rate_msun_yr, CRITICAL_ACCRETION_RATE);
              }
              SS->ParticleClass = POPIII;
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}

/*
 * Update stellar lifetimes at each step to account for accretion and mergers
 */
int ActiveParticleType_SmartStar::UpdateRadiationLifetimes(FLOAT dx,
                                                           LevelHierarchyEntry *LevelArray[],
                                                           int ThisLevel, int SmartStarID) {
  if (LevelArray[ThisLevel] == NULL)
    return SUCCESS;
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  const double MassConversion = static_cast<double>(dx * dx * dx) * MassUnits / SolarMass;

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  for (ActiveParticleType *base_ap : ap_table.entries(SmartStarID)) {
    if (base_ap == nullptr) {
      continue;
    }
    grid *APGrid = base_ap->ReturnCurrentGrid();
    if (APGrid != nullptr && MyProcessorNumber == APGrid->ReturnProcessorNumber()) {
      auto *SS = static_cast<ActiveParticleType_SmartStar *>(base_ap);
      const Real cmass = SS->ReturnMass();
      if (cmass < Real(1e-10)) {
        continue;
      }
      if (POPIII == SS->ParticleClass) {
        const double StellarMass = SS->Mass * MassConversion;  // Msolar
        // Schaerer (2002) lifetime in years (clamped to [5, 500] Msun) converted to code units
        SS->RadiationLifetime =
            enzo::star::ComputePopIIISchaererLifetimeYears(StellarMass) / (TimeUnits / yr_s);
        SS->StellarAge = SS->RadiationLifetime;
      } else if (SMS == SS->ParticleClass) {
        SS->RadiationLifetime = SmartStarSMSLifetime * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
      }
    }
  }

  return SUCCESS;
}

/* Find the stellar radius of the sink particle using the SAM from Smith et al. (2011) */
Real GetStellarRadius(Real cmass, Real accrate) {
  const Real m_safe = enzo::max(cmass, tiny_number);
  const Real mdot_norm = enzo::max(accrate, tiny_number) / Real(1.0e-3);
  const Real R_ms = Real(0.28) * enzo::pow(m_safe, Real(0.61));
  const Real p1 = Real(5.0) * enzo::pow(mdot_norm, Real(0.27));  // in Msun
  const Real p2 = Real(7.0) * enzo::pow(mdot_norm, Real(0.27));  // in Msun
  const Real R_p1 = Real(26.0) * enzo::pow(p1, Real(0.27)) * enzo::pow(mdot_norm, Real(0.41));
  const Real A1 = R_p1 / (p1 * p1 * p1);
  const Real R_p2 = A1 * (p2 * p2 * p2);
  const Real A2 = R_p2 * (p2 * p2);

  Real stellar_radius = Real(0.0);
  if (m_safe <= p1) {
    stellar_radius = Real(26.0) * enzo::pow(m_safe, Real(0.27)) * enzo::pow(mdot_norm, Real(0.41));
  } else if (m_safe < p2) {
    stellar_radius = A1 * (m_safe * m_safe * m_safe);
  } else {
    stellar_radius = enzo::max(A2 / (m_safe * m_safe), R_ms);
  }

  return stellar_radius;  // in solar radii
}

ActiveParticleType_info *RegisterActiveParticle_SmartStar() {
  static ActiveParticleType_info *info = register_ptype<ActiveParticleType_SmartStar>("SmartStar");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_SmartStar::AttributeHandlers;
