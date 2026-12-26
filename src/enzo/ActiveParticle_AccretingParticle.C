/***********************************************************************
/
/ Accreting Particle
/
************************************************************************/

#include "ActiveParticle_AccretingParticle.h"
#include "ActiveParticle.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/RankActiveParticleTable.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class AccretingParticleGrid : private grid {
  friend class ActiveParticleType_AccretingParticle;
};

/* Note that we only refer to AccretingParticleGrid here.
 * Given a grid object, we static cast to get this:
 *
 *    AccretingParticleGrid *thisgrid =
 *      static_cast<AccretingParticleGrid *>(thisgrid_orig); */

Real ActiveParticleType_AccretingParticle::OverflowFactor = FLOAT_UNDEFINED;
int ActiveParticleType_AccretingParticle::AccretionRadius = INT_UNDEFINED;
int ActiveParticleType_AccretingParticle::LinkingLength = INT_UNDEFINED;
int ActiveParticleType_AccretingParticle::RadiationParticle = INT_UNDEFINED;
double ActiveParticleType_AccretingParticle::LuminosityPerSolarMass = FLOAT_UNDEFINED;
int ActiveParticleType_AccretingParticle::RadiationSEDNumberOfBins = INT_UNDEFINED;
Real *ActiveParticleType_AccretingParticle::RadiationEnergyBins = NULL;
Real *ActiveParticleType_AccretingParticle::RadiationSED = NULL;
Real ActiveParticleType_AccretingParticle::RadiationLifetime = FLOAT_UNDEFINED;

// Initializes AccretingParticle class defaults (OverflowFactor = 1.01, LinkingLength =
// AccretionRadius = 4 finest cells, single 21 eV radiation bin from global parameters),
// validates RadiativeTransfer/MultiSpecies when radiating, enables particle-mass refinement,
// and registers base plus AccretionRate attribute handlers. Host-only, called once at startup.
int ActiveParticleType_AccretingParticle::InitializeParticleType() {
  // Leaving these defaults hardcoded for testing. NJG

  OverflowFactor = 1.01;
  LinkingLength = 4;
  AccretionRadius = 4;
  RadiationParticle = AccretingParticleRadiation;
  LuminosityPerSolarMass = AccretingParticleLuminosity;
  RadiationSEDNumberOfBins = 1;
  RadiationEnergyBins = new Real[RadiationSEDNumberOfBins];
  RadiationSED = new Real[RadiationSEDNumberOfBins];
  RadiationEnergyBins[0] = 21.0;
  RadiationSED[0] = 1.0;
  RadiationLifetime = 1000;

  /* Error check parameters */

  if (AccretingParticleRadiation) {
    if (RadiativeTransfer == FALSE)
      ENZO_FAIL("RadiativeTransfer must be turned with AccretingParticleRadiation.");
    if (MultiSpecies == FALSE)
      ENZO_FAIL("Multispecies must be turned with AccretingParticleRadiation.");
  }

  // Need to turn on particle mass flagging if it isn't already turned on.
  ActiveParticleType::EnableParticleMassRefinement();

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_AccretingParticle ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  ah.push_back(new Handler<ap, Real, &ap::AccretionRate>("AccretionRate"));

  return SUCCESS;
}

// Forms accreting sink particles on MaximumRefinementLevel cells exceeding the Truelove Jeans
// density threshold (OverflowFactor * Gamma * pi * k_B * T / (mu m_H G (4 dx)^2)) when
// CellFlaggingMethod == 6 is enabled, using JeansRefinementColdTemperature if positive. Stores
// drained excess code density in np->Mass, samples velocity from PPM cell centers or Zeus face
// averages (failing on RK Hydro/MHD), copies metallicity, and drains mass via
// DrainActiveParticleMassFromCell. Host-only (kBaryons | kParticles, read/write).
int ActiveParticleType_AccretingParticle::EvaluateFormation(grid *thisgrid_orig,
                                                            ActiveParticleFormationData &data) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadWrite);
  }
  // No need to do the rest if we're not on the maximum refinement level.
  if (data.level != MaximumRefinementLevel)
    return SUCCESS;

  AccretingParticleGrid *thisGrid = static_cast<AccretingParticleGrid *>(thisgrid_orig);

  int i, j, k, index, method;

  Real *density = thisGrid->BaryonField[data.DensNum];

  Real *velx = thisGrid->BaryonField[data.Vel1Num];
  Real *vely = thisGrid->BaryonField[data.Vel2Num];
  Real *velz = thisGrid->BaryonField[data.Vel3Num];

  Real JeansDensityUnitConversion = (Gamma * pi * kboltz) / (Mu * mh * GravConst);
  Real CellTemperature = 0;
  Real JeansDensity = 0;
  Real DensityThreshold = huge_number;
  Real ExtraDensity = 0;

  int GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                          thisGrid->GridDimension[2]};

  FLOAT dx = thisGrid->CellWidth[0][0];

  bool HasMetalField = (data.MetalNum != -1 || data.ColourNum != -1);
  bool JeansRefinement = false;

  const int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  // determine refinement criteria
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 2) {
    }
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }

  for (k = thisGrid->GridStartIndex[2]; k <= thisGrid->GridEndIndex[2]; k++) {
    for (j = thisGrid->GridStartIndex[1]; j <= thisGrid->GridEndIndex[1]; j++) {
      for (i = thisGrid->GridStartIndex[0]; i <= thisGrid->GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);

        // If no more room for particles, throw an ENZO_FAIL
        if (data.NumberOfNewParticles >= data.MaxNumberOfNewParticles)
          return FAIL;

        // Does this cell violate the Jeans condition?
        DensityThreshold = huge_number;
        if (JeansRefinement) {
          CellTemperature = (JeansRefinementColdTemperature > 0) ? JeansRefinementColdTemperature
                                                                 : data.Temperature[index];
          JeansDensity = JeansDensityUnitConversion * OverflowFactor * CellTemperature /
                         enzo::pow(data.LengthUnits * dx * 4.0, 2);
          JeansDensity /= data.DensityUnits;
          DensityThreshold = enzo::min(DensityThreshold, JeansDensity);
        }
        if (DensityThreshold == huge_number)
          ENZO_VFAIL(
              "Error in Accreting Particles: DensityThreshold = huge_number! \nJeansDensity = {} "
              "\ndata.DensityUnits = {} \nCellTemperature = {} \n",
              enzo::full_prec(JeansDensity), enzo::full_prec(data.DensityUnits),
              enzo::full_prec(CellTemperature));

        if (density[index] <= DensityThreshold)
          continue;

        // Passed creation tests, create sink particle

        ActiveParticleType_AccretingParticle *np = new ActiveParticleType_AccretingParticle();
        data.NumberOfNewParticles++;
        data.NewParticles.insert(*np);

        ExtraDensity = density[index] - DensityThreshold;
        np->Mass = ExtraDensity;  // Particle 'masses' are actually densities
        np->type = np->GetEnabledParticleID();
        np->BirthTime = thisGrid->ReturnTime();

        np->level = data.level;
        np->GridID = data.GridID;
        np->CurrentGrid = thisGrid;

        np->pos[0] = thisGrid->CellLeftEdge[0][i] + 0.5 * thisGrid->CellWidth[0][i];
        np->pos[1] = thisGrid->CellLeftEdge[1][j] + 0.5 * thisGrid->CellWidth[1][j];
        np->pos[2] = thisGrid->CellLeftEdge[2][k] + 0.5 * thisGrid->CellWidth[2][k];

        if (HydroMethod == PPM_DirectEuler) {
          np->vel[0] = velx[index];
          np->vel[1] = vely[index];
          np->vel[2] = velz[index];
        } else if (HydroMethod == Zeus_Hydro) {
          np->vel[0] = 0.5 * (velx[index] + velx[index + offset[0]]);
          np->vel[1] = 0.5 * (vely[index] + vely[index + offset[1]]);
          np->vel[2] = 0.5 * (velz[index] + velz[index + offset[2]]);
        } else {
          ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");
        }

        if (HasMetalField)
          np->Metallicity = data.TotalMetals[index];
        else
          np->Metallicity = 0.0;

        np->AccretionRate = 0.0;

        // Remove mass from grid

        DrainActiveParticleMassFromCell(thisGrid, data, index, density[index] - DensityThreshold);

      }  // i
    }  // j
  }  // k

  return SUCCESS;
}

// Updates each grid-local active particle's cached `level` to match `data.level`. Host-only
// (kBaryons | kParticles, read/write).
int ActiveParticleType_AccretingParticle::EvaluateFeedback(grid *thisgrid_orig,
                                                           ActiveParticleFormationData &data) {
  if (thisgrid_orig != NULL) {
    thisgrid_orig->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                                 enzo::target::AccessMode::kReadWrite);
  }
  AccretingParticleGrid *thisGrid = static_cast<AccretingParticleGrid *>(thisgrid_orig);

  int npart = thisGrid->NumberOfActiveParticles;

  for (int n = 0; n < npart; n++) {
    ActiveParticleType_AccretingParticle *ThisParticle =
        static_cast<ActiveParticleType_AccretingParticle *>(thisGrid->ActiveParticles[n]);

    ThisParticle->level = data.level;
  }

  return SUCCESS;
}

void ActiveParticleType_AccretingParticle::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.Temperature = true;
  flags.MetalField = true;
}

// Under TRANSFER with CallEvolvePhotons set, syncs RankActiveParticleTable and inserts a
// RadiationSourceEntry into GlobalRadiationSources for every rank-local radiating accreting
// particle, converting code-density Mass to Msun via the particle level's cell volume and
// scaling luminosity by TimeUnits / LengthUnits^3. Host-only.
template <class active_particle_class>
int ActiveParticleType_AccretingParticle::BeforeEvolveLevel(
    HierarchyEntry * /*Grids*/[], TopGridData * /*MetaData*/, int /*NumberOfGrids*/,
    [[maybe_unused]] LevelHierarchyEntry *LevelArray[], [[maybe_unused]] int ThisLevel,
    [[maybe_unused]] bool CallEvolvePhotons, int /*TotalStarParticleCountPrevious*/[],
    [[maybe_unused]] int AccretingParticleID) {
#ifdef TRANSFER
  if (CallEvolvePhotons && LevelArray[ThisLevel] != NULL) {
    FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
    Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

    auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
    ap_table.sync_from_hierarchy(LevelArray);
    const auto &local_aps = ap_table.entries(AccretingParticleID);

    const double LConv = (double)TimeUnits / pow(LengthUnits, 3);
    const double mfactor = double(DensityUnits) / SolarMass;

    for (ActiveParticleType *base_ap : local_aps) {
      if (base_ap != nullptr && base_ap->IsARadiationSource(Time)) {
        auto *ThisParticle = static_cast<ActiveParticleType_AccretingParticle *>(base_ap);
        RadiationSourceEntry *source = ThisParticle->RadiationSourceInitialize();
        source->GridID = INT_UNDEFINED;
        source->GridLevel = INT_UNDEFINED;
        const int p_lvl = std::clamp(ThisParticle->ReturnLevel(), 0, MAX_DEPTH_OF_HIERARCHY - 1);
        grid *lvl_grid = (LevelArray[p_lvl] != NULL) ? LevelArray[p_lvl]->GridData
                                                     : LevelArray[ThisLevel]->GridData;
        const double dx = LengthUnits * lvl_grid->GetCellWidth(0, 0);
        const Real MassConversion = static_cast<Real>(dx * dx * dx * mfactor);
        source->LifeTime = RadiationLifetime;
        source->Luminosity =
            (LuminosityPerSolarMass * LConv) * (ThisParticle->ReturnMass() * MassConversion);
        source->EnergyBins = RadiationSEDNumberOfBins;
        source->Energy = new Real[RadiationSEDNumberOfBins];
        source->SED = new Real[RadiationSEDNumberOfBins];
        for (int j = 0; j < RadiationSEDNumberOfBins; j++) {
          source->Energy[j] = RadiationEnergyBins[j];
          source->SED[j] = RadiationSED[j];
        }
        ActiveParticleHelpers::InsertGlobalRadiationSource(source);
      }
    }
  }
#endif /* TRANSFER */

  return SUCCESS;
}

// Purpose: Perform distributed multi-grid Bondi-Hoyle accretion onto all AccretingParticle
// sinks living on MaximumRefinementLevel via DistributedSphereEngine (called from
// AfterEvolveLevel).
//
// Physics & discretization: Evaluates the Bondi-Hoyle radius r_BH = G*M_sink/(v_inf^2+c_inf^2)
// and accretion rate Mdot from kernel-weighted ambient density avg_rho, host-cell relative
// speed v_inf, and sound speed c_inf = sqrt(Gamma*k_B*T/(mu*m_H)) converted to code units
// (GlobalLengthUnits, GlobalTimeUnits). Gaussian kernel radius k_rad is clamped to
// [0.25*dx, 0.5*acc_rad], per-cell drain is capped at 25% above 10*DensityFloor, and particle
// Mass stores code density (mass / dx^3).
//
// Algorithm steps:
//   Step 1: Guard finest level, sync RankActiveParticleTable, and compute unit conversions.
//   Step 2: Build per-sink metadata (T, v_inf, c_inf, r_BH, k_rad) and sphere queries.
//   Step 3: Gather multi-grid Gaussian-weighted densities via GatherMultiGridAccretionSpheres.
//   Step 4: Evaluate Bondi-Hoyle Mdot and build SphereSinkRequest drain specifications.
//   Step 5: Execute collective multi-grid drains via ExecuteMultiGridSinks.
//   Step 6: Fold drained mass and momentum conservatively back onto owning sinks.
//
// Residency & invariants: Host-only; Steps 3 and 5 are collective across MPI ranks. Mass and
// comoving linear momentum drained from cells (including ghost zones) are conserved on sinks.
int ActiveParticleType_AccretingParticle::Accrete(int AccretionRadiusCells, FLOAT dx,
                                                  LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                                  int AccretingParticleID) {
  // Step 1: Guard finest level, sync RankActiveParticleTable, and compute unit conversions.
  if (ThisLevel < MaximumRefinementLevel || LevelArray[ThisLevel] == NULL)
    return SUCCESS;

  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_aps = ap_table.entries(AccretingParticleID);

  const FLOAT acc_rad = static_cast<FLOAT>(AccretionRadiusCells) * dx;
  const Real cell_vol = static_cast<Real>(dx * dx * dx);
  const FLOAT time_now = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time_now);
  const double mass_units =
      static_cast<double>(DensityUnits) * std::pow(static_cast<double>(LengthUnits), 3);
  const double msun_to_code_mass = SolarMass / mass_units;

  struct LocalAccrMeta {
    ActiveParticleType_AccretingParticle *ap = nullptr;
    Real bondi_rad = Real(0);
    Real kernel_rad = Real(0);
    Real c_inf = Real(0);
    Real v_inf = Real(0);
    Real dt_fixed = Real(0);
  };

  std::vector<LocalAccrMeta> metas;
  std::vector<enzo::particles::AccretionSphereQuery> queries;
  metas.reserve(local_aps.size());
  queries.reserve(local_aps.size());

  // Step 2: For each locally owned sink, sample host-cell state and build a sphere query.
  for (ActiveParticleType *base_ap : local_aps) {
    if (base_ap == nullptr) {
      continue;
    }
    auto *ap = static_cast<ActiveParticleType_AccretingParticle *>(base_ap);
    auto *ag = static_cast<AccretingParticleGrid *>(ap->ReturnCurrentGrid());
    if (ag == nullptr || ag->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    ag->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    if (ag->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }
    const FLOAT *p = ap->ReturnPosition();
    const Real *v = ap->ReturnVelocity();
    int ci[3] = {ag->GridStartIndex[0], ag->GridStartIndex[1], ag->GridStartIndex[2]};
    for (int d = 0; d < ag->GridRank; ++d) {
      const int idx_d = static_cast<int>((p[d] - ag->CellLeftEdge[d][0]) / ag->CellWidth[d][0]);
      ci[d] = std::clamp(idx_d, ag->GridStartIndex[d], ag->GridEndIndex[d]);
    }
    const int host_cell = ag->GetIndex(ci[0], ci[1], ci[2]);

    Real cell_temp = JeansRefinementColdTemperature;
    if (!(cell_temp > Real(0))) {
      enzo::ScratchScope t_scratch;
      Real *temp_f = t_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(ag->GetGridSize()));
      ag->ComputeTemperatureField(temp_f);
      cell_temp = temp_f[host_cell];
    }

    // Compute code-unit sound speed, relative speed, Bondi-Hoyle radius, and clamped k_rad.
    const Real dv0 = v[0] - ag->BaryonField[Vel1Num][host_cell];
    const Real dv1 = v[1] - ag->BaryonField[Vel2Num][host_cell];
    const Real dv2 = v[2] - ag->BaryonField[Vel3Num][host_cell];
    const Real v_inf = std::sqrt(dv0 * dv0 + dv1 * dv1 + dv2 * dv2);
    const Real c_inf =
        std::sqrt(Gamma * kboltz * cell_temp / (Mu * mh)) / GlobalLengthUnits * GlobalTimeUnits;
    const Real msink = static_cast<Real>(ap->ReturnMass()) * cell_vol;
    const Real r_bh = static_cast<Real>(
        enzo::subgrid::ComputeBondiHoyleRadius(GravitationalConstant, msink, v_inf, c_inf));

    Real k_rad = static_cast<Real>(acc_rad * FLOAT(0.5));
    if (r_bh < static_cast<Real>(dx * FLOAT(0.25))) {
      k_rad = static_cast<Real>(dx * FLOAT(0.25));
    } else if (r_bh < static_cast<Real>(acc_rad * FLOAT(0.5))) {
      k_rad = r_bh;
    }

    enzo::particles::AccretionSphereQuery q{};
    q.sink_id = ap->ReturnID();
    q.pos[0] = p[0];
    q.pos[1] = p[1];
    q.pos[2] = p[2];
    q.vel[0] = v[0];
    q.vel[1] = v[1];
    q.vel[2] = v[2];
    q.radius = static_cast<Real>(acc_rad);
    q.kernel_radius = k_rad;
    q.level = ThisLevel;
    queries.push_back(q);
    metas.push_back(LocalAccrMeta{ap, r_bh, k_rad, c_inf, v_inf, ag->dtFixed});
  }

  // Step 3: Collectively gather Gaussian-weighted ambient densities across overlapping grids.
  std::vector<enzo::particles::AccretionSphereStats> sphere_stats;
  if (enzo::particles::GatherMultiGridAccretionSpheres(LevelArray, ThisLevel, queries,
                                                       sphere_stats) == FAIL) {
    return FAIL;
  }

  // Step 4: Evaluate Bondi-Hoyle Mdot and build volume-weighted Gaussian sink drain requests.
  std::vector<enzo::particles::SphereSinkRequest> sink_reqs;
  std::vector<std::size_t> req_to_meta;
  sink_reqs.reserve(metas.size());
  req_to_meta.reserve(metas.size());

  for (std::size_t idx = 0; idx < metas.size(); ++idx) {
    auto &m = metas[idx];
    const auto &st = sphere_stats[idx];
    if (!(st.weight_sum > 0.0) || !(m.dt_fixed > Real(0))) {
      m.ap->AccretionRate = Real(0);
      continue;
    }
    const Real avg_rho = static_cast<Real>(st.weighted_density_sum / st.weight_sum);
    const Real mdot = enzo::subgrid::ComputeBondiHoyleAccretionRate(avg_rho, static_cast<Real>(dx),
                                                                    m.bondi_rad, m.c_inf, m.v_inf);
    m.ap->AccretionRate = mdot;
    const double req_mass_code = static_cast<double>(m.dt_fixed) * static_cast<double>(mdot);
    if (!(req_mass_code > 0.0)) {
      continue;
    }
    // Normalize Gaussian kernel by weight_sum; cap per-cell drain at 25% above 10*DensityFloor.
    const FLOAT *p = m.ap->ReturnPosition();
    enzo::particles::SphereSinkRequest req{};
    req.sink_id = m.ap->ReturnID();
    req.pos[0] = p[0];
    req.pos[1] = p[1];
    req.pos[2] = p[2];
    req.radius = static_cast<Real>(acc_rad);
    req.kernel_radius = m.kernel_rad;
    req.kernel_norm = 1.0 / st.weight_sum;
    req.requested_mass_code = req_mass_code;
    req.max_cell_fraction = Real(0.25);
    req.rho_floor_override = Real(10.0) * DensityFloor;
    req.min_level = ThisLevel;
    req.max_level = ThisLevel;
    req.include_ghost_zones = true;
    req.skip_under_subgrid_for_accounting = false;
    req.profile = enzo::particles::SinkDrainProfile::kGaussianKernelVolume;
    req.kinematics = enzo::particles::SinkDrainKinematics::kComovingMomentumTransfer;
    sink_reqs.push_back(req);
    req_to_meta.push_back(idx);
  }

  // Step 5: Execute collective multi-grid mass and momentum drains across overlapping grids.
  std::vector<enzo::particles::SphereSinkResult> sink_results;
  if (enzo::particles::ExecuteMultiGridSinks(LevelArray, ThisLevel, sink_reqs, sink_results) ==
      FAIL) {
    return FAIL;
  }

  // Step 6: Convert drained solar mass/momentum to code units and update each owning sink.
  for (std::size_t r = 0; r < sink_results.size(); ++r) {
    const auto &res = sink_results[r];
    if (!(res.drained_mass_msun > 0.0)) {
      continue;
    }
    auto *ap = metas[req_to_meta[r]].ap;
    const double dm_code = res.drained_mass_msun * msun_to_code_mass;
    const double old_m_code = ap->ReturnMass() * static_cast<double>(cell_vol);
    const double new_m_code = old_m_code + dm_code;
    if (new_m_code > 0.0) {
      const Real *vel = ap->ReturnVelocity();
      Real new_vel[3];
      for (int d = 0; d < 3; ++d) {
        const double dp_code = res.drained_mom_msun_codevel[d] * msun_to_code_mass;
        new_vel[d] =
            static_cast<Real>((old_m_code * static_cast<double>(vel[d]) + dp_code) / new_m_code);
      }
      ap->SetVelocity(new_vel);
    }
    ap->AddMass(dm_code / static_cast<double>(cell_vol));
  }

  return SUCCESS;
}

// Syncs RankActiveParticleTable and deposits spherical refinement zones of radius
// AccretionRadius * dx_finest (code units) around each rank-local accreting particle onto
// `level` via deposit_refinement_zones. Host-only; collective across MPI ranks.
int ActiveParticleType_AccretingParticle::SetFlaggingField(LevelHierarchyEntry *LevelArray[],
                                                           int level, int TopGridDims[],
                                                           int AccretingParticleID) {
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  ap_table.sync_from_hierarchy(LevelArray);
  const auto &local_aps = ap_table.entries(AccretingParticleID);
  const FLOAT dx = ActiveParticleType::FinestLevelCellWidth(TopGridDims);
  const Real zone_rad = static_cast<Real>(AccretionRadius * dx);

  std::vector<enzo::particles::APRefinementZonePOD> local_zones;
  local_zones.reserve(local_aps.size());
  for (ActiveParticleType *base_ap : local_aps) {
    if (base_ap == nullptr) {
      continue;
    }
    const FLOAT *p = base_ap->ReturnPosition();
    enzo::particles::APRefinementZonePOD z{};
    z.pos[0] = p[0];
    z.pos[1] = p[1];
    z.pos[2] = p[2];
    z.radius = zone_rad;
    local_zones.push_back(z);
  }
  return ap_table.deposit_refinement_zones(LevelArray, level, local_zones);
}

bool ActiveParticleType_AccretingParticle::IsARadiationSource(FLOAT Time) {
  return (RadiationParticle == TRUE) ? true : false;
}

ActiveParticleType_info *RegisterActiveParticle_AccretingParticle() {
  static ActiveParticleType_info *info =
      register_ptype<ActiveParticleType_AccretingParticle>("AccretingParticle");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_AccretingParticle::AttributeHandlers;
