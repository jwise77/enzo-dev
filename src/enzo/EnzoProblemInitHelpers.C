#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoChemicalRegistry.h"
#include "EnzoProblemInitHelpers.h"

void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
void MHDCTSetupFieldLabels(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

// Validates that schema fits within MAX_NUMBER_OF_BARYON_FIELDS (reserving 1 slot for
// under-subgrid masking) and applies FieldType[] and NumberOfBaryonFields to this grid.
void grid::ApplyFieldSchema(const enzo::init::FieldSchema &schema) {
  int tmp_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int tmp_n = 0;
  schema.apply_to_fields(tmp_types, tmp_n);
  enzo::chem::ValidateBaryonFieldCapacity(schema.total_requested(), tmp_types, tmp_n,
                                          "grid::ApplyFieldSchema");
  schema.apply_to_fields(FieldType, NumberOfBaryonFields);
}

namespace enzo {
namespace init {

// Builds the canonical FieldSchema for uniform-grid problem initializers with hydro/MHD,
// CR, gravity potential, primordial species, metals, chemical tracers, and Glover network.
FieldSchema BuildUniformGridFieldSchema(int rank) {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  schema.add_hydro(rank, mhd, DualEnergyFormalism != 0);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, mhd && UsePoissonDivergenceCleaning != 0);
  schema.add_cr(CRModel != 0);
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "Grav_Potential");
  schema.add_species(TestProblemData.MultiSpecies);
  const int mm =
      (TestProblemData.MultiMetals > MultiMetals) ? TestProblemData.MultiMetals : MultiMetals;
  schema.add_metals(TestProblemData.UseMetallicityField != 0, StarMakerTypeIaSNe != 0,
                    StarMakerTypeIISNeMetalField != 0, mm == 1);
  enzo::chem::AppendChemicalTracersToSchema(schema, mm);
  schema.add_glover(TestProblemData.GloverChemistryModel);
  return schema;
}

// Builds a non-MHD hydro + chemistry/metal/chemical-tracer FieldSchema for cooling tests.
FieldSchema BuildCoolingTestFieldSchema(int rank) {
  FieldSchema schema;
  schema.add_hydro(rank, false, DualEnergyFormalism != 0);
  schema.add_species(TestProblemData.MultiSpecies);
  const int mm =
      (TestProblemData.MultiMetals > MultiMetals) ? TestProblemData.MultiMetals : MultiMetals;
  schema.add_metals(TestProblemData.UseMetallicityField != 0, false, false, mm == 1);
  enzo::chem::AppendChemicalTracersToSchema(schema, mm);
  return schema;
}

FieldSchema BuildBasicHydroFieldSchema(int rank, bool dual_energy, bool write_potential,
                                       const char *pot_label) {
  FieldSchema schema;
  schema.add_hydro(rank, false, dual_energy);
  schema.add_grav_potential(write_potential, pot_label);
  return schema;
}

FieldSchema BuildHydroShockTubesFieldSchema(int rank) {
  FieldSchema schema;
  schema.add_hydro(rank, enzo::hydro::is_mhd(HydroMethod), DualEnergyFormalism != 0);
  schema.add_shocks(ShockMethod != 0, StorePreShockFields != 0);
  return schema;
}

FieldSchema BuildPoissonSolverTestFieldSchema() {
  FieldSchema schema;
  schema.add_hydro(3, true, DualEnergyFormalism != 0);
  schema.add_mhd(true, true, UsePoissonDivergenceCleaning != 0);
  return schema;
}

// Builds a non-MHD hydro FieldSchema for spherical collapse tests with optional metals,
// chemical tracers, gravity potential, and colour tracer.
FieldSchema BuildSphereCollapseFieldSchema(int rank, bool use_metals, bool use_colour,
                                           const char *colour_label) {
  FieldSchema schema;
  schema.add_hydro(rank, false, DualEnergyFormalism != 0);
  schema.add_species(MultiSpecies);
  schema.add_if(use_metals, Metallicity, "Metal_Density");
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "Grav_Potential");
  schema.add_if(use_colour, Metallicity, colour_label);
  return schema;
}

// Builds the FieldSchema for isolated galaxy simulations (hydro/MHD, CR, primordial
// species, optional metallicity, SNIa metal tracer, and chemical registry tracers).
FieldSchema BuildGalaxySimulationFieldSchema(int rank, bool use_metallicity) {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  schema.add_hydro(rank, mhd, DualEnergyFormalism != 0);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, UsePoissonDivergenceCleaning != 0);
  schema.add_cr(CRModel != 0);
  schema.add_species(MultiSpecies);
  schema.add_if(use_metallicity, Metallicity, "Metal_Density");
  schema.add_if(StarMakerTypeIaSNe != 0, MetalSNIaDensity, "MetalSNIa_Density");
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);
  return schema;
}

FieldSchema BuildCRTestFieldSchema() {
  FieldSchema schema;
  schema.add_hydro(3, true, DualEnergyFormalism != 0);
  schema.add_mhd(HydroMethod == MHD_RK, HydroMethod == MHD_RK, false);
  schema.add_cr(true);
  return schema;
}

// Builds a 3D driven-turbulence FieldSchema (always 3 velocities, omitting TotalEnergy for
// isothermal EOSType == 3 MHD-CT, plus driving acceleration fields).
FieldSchema BuildDrivenFlowFieldSchema() {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  HydroFieldsOptions opts;
  opts.rank = 3;
  opts.always_3_vel = true;
  opts.include_total_energy = !(enzo::hydro::is_mhd_ct(HydroMethod) && EOSType == 3);
  opts.dual_energy = (DualEnergyFormalism != 0);
  schema.add_hydro(opts);
  schema.add_mhd(mhd, HydroMethod == MHD_RK,
                 HydroMethod == MHD_RK && UsePoissonDivergenceCleaning != 0);
  schema.add_driving(true, true);
  return schema;
}

// Builds a 3D MHD blast/field-loop FieldSchema (omitting TotalEnergy under isothermal
// EOSType == 3 MHD-CT, with optional GasEnergy, gravity potential, and metals).
FieldSchema BuildMHDBlastLoopFieldSchema(bool write_potential, bool use_metal) {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  HydroFieldsOptions opts;
  opts.rank = 3;
  opts.always_3_vel = true;
  opts.include_total_energy = !(enzo::hydro::is_mhd_ct(HydroMethod) && EOSType == 3);
  opts.dual_energy = false;
  schema.add_hydro(opts);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, false);
  schema.add_if(DualEnergyFormalism != 0, InternalEnergy, "GasEnergy");
  schema.add_grav_potential(write_potential, "GravPotential");
  schema.add_if(use_metal, Metallicity, "Metal_Density");
  return schema;
}

// Builds a 3D-velocity Orszag-Tang vortex FieldSchema supporting hydro, MHD-RK, and
// isothermal (EOSType == 3) MHD-CT configurations.
FieldSchema BuildMHDOrszagTangFieldSchema() {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  HydroFieldsOptions opts;
  opts.rank = 3;
  opts.always_3_vel = true;
  opts.include_total_energy = !(enzo::hydro::is_mhd_ct(HydroMethod) && EOSType == 3);
  opts.dual_energy = (DualEnergyFormalism != 0);
  schema.add_hydro(opts);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, false);
  return schema;
}

FieldSchema BuildShearingBox3DFieldSchema() {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  schema.add_hydro(3, true, DualEnergyFormalism != 0);
  schema.add_mhd(mhd, mhd, false);
  return schema;
}

// Builds a 2D shearing-box FieldSchema with 3 velocity components and optional MHD-RK
// Bx/By/Bz/Phi plus Poisson divergence-cleaning Phip.
FieldSchema BuildShearingBox2DFieldSchema() {
  FieldSchema schema;
  schema.add_hydro(2, true, DualEnergyFormalism != 0);
  if (HydroMethod == MHD_RK) {
    schema.add(Bfield1, "Bx").add(Bfield2, "By").add(Bfield3, "Bz").add(PhiField, "Phi");
  }
  schema.add_if(UsePoissonDivergenceCleaning != 0, Phi_pField, "Phip");
  return schema;
}

// Builds a turbulence simulation FieldSchema for rank dimensions (3 velocities when MHD is
// active), with optional driving acceleration and gravity potential.
FieldSchema BuildTurbulenceSimulationFieldSchema(int rank) {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  HydroFieldsOptions opts;
  opts.rank = rank;
  opts.always_3_vel = mhd;
  opts.include_total_energy = !(enzo::hydro::is_mhd_ct(HydroMethod) && EOSType == 3);
  opts.dual_energy = (DualEnergyFormalism != 0);
  schema.add_hydro(opts);
  schema.add_mhd(mhd, HydroMethod == MHD_RK, false);
  schema.add_driving(UseDrivingField && enzo::hydro::is_active(HydroMethod), false);
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "GravPotential");
  return schema;
}

// Builds the full cosmology simulation FieldSchema ordering hydro, optional CR/MHD,
// TRANSFER-guarded FLD radiation/rates, primordial species, metals, chemical registry
// tracers, ForbiddenRefinement, gravity potential, optional emissivity, and shock fields.
FieldSchema BuildCosmologySimulationFieldSchema(bool use_metallicity) {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  schema.add(Density, "Density");
  schema.add(TotalEnergy, "TotalEnergy");
  schema.add_if(DualEnergyFormalism != 0, InternalEnergy, "GasEnergy");
  schema.add(Velocity1, "x-velocity");
  schema.add_if(MaxVelocityIndex > 1, Velocity2, "y-velocity");
  schema.add_if(MaxVelocityIndex > 2, Velocity3, "z-velocity");
  schema.add_cr(CRModel != 0);
  schema.add_mhd(mhd, HydroMethod == MHD_RK,
                 HydroMethod == MHD_RK && UsePoissonDivergenceCleaning != 0);
#ifdef TRANSFER
  if (RadiativeTransferFLD > 1) {
    schema.add_fld_radiation(true, "Grey_Radiation_Energy");
    schema.add_fld_rates(RadiativeCooling != 0, RadiativeTransferHydrogenOnly != FALSE,
                         MultiSpecies > 1);
  }
#endif
  schema.add_species(MultiSpecies);
  schema.add_metals(use_metallicity, StarMakerTypeIaSNe != 0, false, MultiMetals == 1);
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);
  schema.add_if(STARMAKE_METHOD(COLORED_POP3_STAR), ForbiddenRefinement, "ForbiddenRefinement");
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "Grav_Potential");
#ifdef EMISSIVITY
  schema.add_if(StarMakerEmissivityField > 0, Emissivity0, "Emissivity");
#endif
  schema.add_shocks(ShockMethod != 0, StorePreShockFields != 0);
  return schema;
}

// Builds a zoom-in nested cosmology FieldSchema with optional baryon fields (hydro/MHD,
// species, metals, tracers, potential, shocks) plus fuzzy dark matter (FDM) fields.
FieldSchema BuildNestedCosmologySimulationFieldSchema(int rank, bool has_baryons,
                                                      bool use_metallicity) {
  FieldSchema schema;
  if (has_baryons) {
    const bool mhd = enzo::hydro::is_mhd(HydroMethod);
    schema.add_hydro(rank, mhd, DualEnergyFormalism != 0);
    schema.add_mhd(mhd, HydroMethod == MHD_RK,
                   HydroMethod == MHD_RK && UsePoissonDivergenceCleaning != 0);
    schema.add_species(MultiSpecies);
    schema.add_metals(use_metallicity, StarMakerTypeIaSNe != 0, false, MultiMetals == 1);
    enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);
    schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "Grav_Potential");
    schema.add_if(STARMAKE_METHOD(COLORED_POP3_STAR), ForbiddenRefinement, "ForbiddenRefinement");
    schema.add_shocks(ShockMethod != 0, StorePreShockFields != 0);
  }
  schema.add_fdm(QuantumPressure == 1, true, true);
  return schema;
}

// Builds a Zeldovich pancake FieldSchema sized to MaxVelocityIndex dimensions with optional
// MHD and Poisson divergence cleaning.
FieldSchema BuildZeldovichPancakeFieldSchema() {
  FieldSchema schema;
  const bool mhd = enzo::hydro::is_mhd(HydroMethod);
  schema.add_hydro(MaxVelocityIndex, mhd, DualEnergyFormalism != 0);
  schema.add_mhd(mhd, HydroMethod == MHD_RK,
                 HydroMethod == MHD_RK && UsePoissonDivergenceCleaning != 0);
  return schema;
}

FieldSchema BuildFDMCollapseFieldSchema(int rank) {
  FieldSchema schema;
  schema.add_hydro(rank, false, false);
  schema.add_fdm(true, true, true);
  schema.add_grav_potential(WritePotential != 0 || CopyGravPotential != 0, "GravPotential");
  return schema;
}

FieldSchema BuildLightBosonFieldSchema() {
  FieldSchema schema;
  schema.add_hydro(3, true, false);
  schema.add_fdm(true, false, true);
  return schema;
}

// Builds a photon radiative-transfer test FieldSchema with hydro, primordial species,
// optional metallicity/colour, RT photoionization rates, and radiation pressure.
FieldSchema BuildPhotonTestFieldSchema(int rank, bool use_metal_or_colour,
                                       const char *metal_label) {
  FieldSchema schema;
  schema.add_hydro(rank, false, DualEnergyFormalism != 0);
  schema.add_species(MultiSpecies);
  schema.add_if(use_metal_or_colour, Metallicity, metal_label);
  schema.add_rt_rates(RadiativeTransfer != 0, MultiSpecies, RadiativeTransferHydrogenOnly != FALSE,
                      true);
#ifdef TRANSFER
  schema.add_rad_pressure(RadiationPressure && RadiativeTransfer, false);
#endif
  return schema;
}

// Builds a radiation-hydrodynamics FLD FieldSchema with 3-velocity hydro, grey radiation
// field rad_label, explicit H/He species toggles, RT rate fields, and optional Emissivity0.
FieldSchema BuildRadHydroFLDFieldSchema(bool include_h, bool include_he, bool include_rates,
                                        bool include_emissivity, const char *ge_label,
                                        const char *rad_label, bool include_dual_energy) {
  FieldSchema schema;
  schema.add_hydro(3, true, include_dual_energy && (DualEnergyFormalism != 0), ge_label);
  schema.add_fld_radiation(true, rad_label);
  if (include_h) {
    schema.add(ElectronDensity, "Electron_Density")
        .add(HIDensity, "HI_Density")
        .add(HIIDensity, "HII_Density");
  }
  if (include_he) {
    schema.add(HeIDensity, "HeI_Density")
        .add(HeIIDensity, "HeII_Density")
        .add(HeIIIDensity, "HeIII_Density");
  }
  if (include_rates) {
    schema.add_rt_rates(true, (MultiSpecies > 1) ? MultiSpecies : 1,
                        RadiativeTransferHydrogenOnly != FALSE, false);
  }
  schema.add_if(include_emissivity, Emissivity0, "Emissivity");
  return schema;
}

// Builds a parameterized Runge-Kutta hydro/MHD FieldSchema controlled by
// HydroRKSchemaOptions (toggling gas, MHD, CR, species, RT, driving, SN colour, potential,
// and gravitational acceleration fields).
FieldSchema BuildHydroRKFieldSchema(const HydroRKSchemaOptions &opts) {
  FieldSchema schema;
  if (opts.use_gas) {
    const bool mhd = opts.include_mhd && (opts.mhd_when_use_mhd ? enzo::hydro::is_mhd(HydroMethod)
                                                                : (HydroMethod == MHD_RK));
    schema.add_hydro(3, mhd, DualEnergyFormalism != 0);
    if (opts.include_mhd) {
      schema.add_mhd(mhd, HydroMethod == MHD_RK,
                     opts.include_phip && (UsePoissonDivergenceCleaning != 0));
    }
    schema.add_cr(opts.include_cr && (CRModel != 0));
    if (opts.include_species) {
      schema.add_species(MultiSpecies);
    }
    if (opts.include_rt) {
      schema.add_rt_rates(RadiativeTransfer != 0, MultiSpecies,
                          RadiativeTransferHydrogenOnly != FALSE, true);
#ifdef TRANSFER
      schema.add_rad_pressure(RadiationPressure && RadiativeTransfer, true);
#endif
    }
    if (opts.include_driving) {
      const bool driving_on = opts.driving_requires_rk
                                  ? (UseDrivingField && enzo::hydro::is_active(HydroMethod))
                                  : (UseDrivingField != 0);
      schema.add_driving(driving_on, false);
    }
    schema.add_if(opts.include_sn_colour, SNColour, "colour");
  }
  schema.add_grav_potential(
      opts.include_grav_potential && (WritePotential != 0 || CopyGravPotential != 0),
      "PotentialField", opts.include_accel_fields);
  return schema;
}

// Validates schema against MAX_NUMBER_OF_BARYON_FIELDS, writes global DataLabel/DataUnits,
// and initializes MHD-CT face-centered field labels when requested.
void RegisterGlobalFieldSchema(const FieldSchema &schema, bool setup_mhdct_labels) {
  int tmp_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int tmp_n = 0;
  schema.apply_to_fields(tmp_types, tmp_n);
  enzo::chem::ValidateBaryonFieldCapacity(schema.total_requested(), tmp_types, tmp_n,
                                          "enzo::init::RegisterGlobalFieldSchema");
  schema.apply_to_labels(DataLabel, DataUnits);
  if (setup_mhdct_labels && enzo::hydro::is_mhd_ct(HydroMethod)) {
    MHDCTSetupFieldLabels();
  }
}

void RegisterUniformGridDataLabels(int rank, bool setup_mhdct_labels) {
  RegisterGlobalFieldSchema(BuildUniformGridFieldSchema(rank), setup_mhdct_labels);
}

void SetDefaultMinMassForRefinement(const TopGridData &meta, int method_slot, int power) {
  if (MinimumMassForRefinement[method_slot] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[method_slot] = ComputeDefaultMinMassForRefinement(
        MinimumOverDensityForRefinement[method_slot], meta.TopGridRank, DomainLeftEdge,
        DomainRightEdge, meta.TopGridDims, power);
  }
}

// Populates unset MinimumMassForRefinement[i] slots using the dark-matter
// (CellFlaggingMethod == 4) or baryon cosmic fraction relative to omega_matter_now.
void SetDefaultCosmoMinMassForRefinement(const TopGridData &meta, Real omega_baryon_now,
                                         Real omega_cdm_now, Real omega_matter_now) {
  for (int i = 0; i < MAX_FLAGGING_METHODS; ++i) {
    if (MinimumMassForRefinement[i] == FLOAT_UNDEFINED) {
      const Real omega_frac =
          ((CellFlaggingMethod[i] == 4) ? omega_cdm_now : omega_baryon_now) / omega_matter_now;
      MinimumMassForRefinement[i] = ComputeDefaultMinMassForRefinement(
          omega_frac * MinimumOverDensityForRefinement[i], meta.TopGridRank, DomainLeftEdge,
          DomainRightEdge, meta.TopGridDims);
    }
  }
}

void ClearLevelArray(LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY]) {
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; ++level) {
    level_array[level] = NULL;
  }
}

// Projects child grid solutions up to parent grids from max_level down to level 1 using
// Enzo's two-pass POST_RECEIVE / SEND MPI protocol and CommunicationReceiveHandler.
// Collective across all MPI ranks; returns SUCCESS or FAIL.
int ProjectHierarchyToParents(LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY],
                              int max_level) {
  for (int level = max_level; level > 0; --level) {
    if (level_array[level] == NULL) {
      continue;
    }
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    for (LevelHierarchyEntry *temp = level_array[level]; temp != NULL;
         temp = temp->NextGridThisLevel) {
      if (temp->GridData->ProjectSolutionToParentGrid(
              *temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL) {
        enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid (POST_RECEIVE).\n");
        return FAIL;
      }
    }
    CommunicationDirection = COMMUNICATION_SEND;
    for (LevelHierarchyEntry *temp = level_array[level]; temp != NULL;
         temp = temp->NextGridThisLevel) {
      if (temp->GridData->ProjectSolutionToParentGrid(
              *temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL) {
        enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid (SEND).\n");
        return FAIL;
      }
    }
    if (NumberOfProcessors > 1) {
      if (CommunicationReceiveHandler() == FAIL) {
        enzo::print(stderr, "Error in CommunicationReceiveHandler (ProjectHierarchyToParents).\n");
        return FAIL;
      }
    }
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  }
  return SUCCESS;
}

// Iteratively rebuilds and initializes AMR subgrids from level 0 up to max_level at
// startup using init_subgrid_fn, runs optional pre_project_fn, and optionally projects
// fine levels onto parents via ProjectHierarchyToParents. Collective across MPI ranks.
int RefineHierarchyAtStart(TopGridData &meta, HierarchyEntry &top_grid,
                           const std::function<int(grid *, int)> &init_subgrid_fn,
                           const RefineAtStartOptions &opts,
                           const std::function<int(LevelHierarchyEntry *[])> &pre_project_fn) {
  const int max_level = (opts.max_level < 0) ? MaximumRefinementLevel : opts.max_level;
  LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY];
  ClearLevelArray(level_array);
  AddLevel(level_array, &top_grid, 0);

  for (int level = 0; level < max_level; ++level) {
    if (RebuildHierarchy(&meta, level_array, level) == FAIL) {
      enzo::print(stderr, "Error in RebuildHierarchy.\n");
      return FAIL;
    }
    if (level_array[level + 1] == NULL) {
      break;
    }
    LevelHierarchyEntry *temp = level_array[level + 1];
    while (temp != NULL) {
      if (init_subgrid_fn(temp->GridData, level + 1) == FAIL) {
        return FAIL;
      }
      temp = temp->NextGridThisLevel;
    }
  }

  if (pre_project_fn && pre_project_fn(level_array) == FAIL) {
    return FAIL;
  }

  if (opts.project_to_parent) {
    if (ProjectHierarchyToParents(level_array, max_level) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

// Parses shared TestProblem* chemistry, metallicity, and multi-metals initial fraction
// parameters from a parameter file line into global TestProblemData. Invoked by
// *Initialize.C problem readers during startup.
//
// Parameters: Covers background H mass fraction and D/H ratio, 9-12 primordial species
// fractions (including the historical HeIIII typo alias), metallicity/MultiMetals settings,
// optional *Inner region overrides, and optional 16-species Glover network fractions.
//
// Step 1: Parse background H/D ratios, primordial species, and metallicity settings.
// Step 2: Optionally parse inner-region primordial species overrides when include_inner.
// Step 3: Optionally parse Glover chemical network fractions (and *Inner overrides).
//
// Host-only parameter-file reader; returns the count of matched parameter keys.
int ReadTestProblemChemistryParam(const char *line, bool include_inner, bool include_glover) {
  int ret = 0;
  // Step 1: Parse background H/D ratios, primordial species, and metallicity settings.
  ret += enzo::read_param(line, "TestProblemHydrogenFractionByMass",
                          TestProblemData.HydrogenFractionByMass);
  ret += enzo::read_param(line, "TestProblemDeuteriumToHydrogenRatio",
                          TestProblemData.DeuteriumToHydrogenRatio);

  ret += enzo::read_param(line, "TestProblemInitialHIFraction", TestProblemData.HI_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHIIFraction", TestProblemData.HII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIFraction", TestProblemData.HeI_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIIFraction", TestProblemData.HeII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIIIFraction", TestProblemData.HeIII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHeIIIIFraction", TestProblemData.HeIII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHMFraction", TestProblemData.HM_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialH2IFraction", TestProblemData.H2I_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialH2IIFraction", TestProblemData.H2II_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialDIFraction", TestProblemData.DI_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialDIIFraction", TestProblemData.DII_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialHDIFraction", TestProblemData.HDI_Fraction);

  // Parse metallicity and MultiMetals flags and initial fractions.
  ret +=
      enzo::read_param(line, "TestProblemUseMetallicityField", TestProblemData.UseMetallicityField);
  ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                          TestProblemData.MetallicityField_Fraction);
  ret += enzo::read_param(line, "TestProblemMultiMetals", TestProblemData.MultiMetals);
  ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField1Fraction",
                          TestProblemData.MultiMetalsField1_Fraction);
  ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField2Fraction",
                          TestProblemData.MultiMetalsField2_Fraction);

  // Step 2: Parse optional inner-region primordial species overrides.
  if (include_inner) {
    ret += enzo::read_param(line, "TestProblemInitialHIFractionInner",
                            TestProblemData.HI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHIIFractionInner",
                            TestProblemData.HII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIFractionInner",
                            TestProblemData.HeI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIIFractionInner",
                            TestProblemData.HeII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIIIFractionInner",
                            TestProblemData.HeIII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHMFractionInner",
                            TestProblemData.HM_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialH2IFractionInner",
                            TestProblemData.H2I_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialH2IIFractionInner",
                            TestProblemData.H2II_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialDIFractionInner",
                            TestProblemData.DI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialDIIFractionInner",
                            TestProblemData.DII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHDIFractionInner",
                            TestProblemData.HDI_Fraction_Inner);
  }

  // Step 3: Parse optional 16-species Glover chemical network fractions.
  if (include_glover) {
    ret += enzo::read_param(line, "TestProblemInitialCOIFraction", TestProblemData.COI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCIFraction", TestProblemData.CI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCIIFraction", TestProblemData.CII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialOIFraction", TestProblemData.OI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialOIIFraction", TestProblemData.OII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialSiIFraction", TestProblemData.SiI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialSiIIFraction", TestProblemData.SiII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialSiIIIFraction", TestProblemData.SiIII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCHIFraction", TestProblemData.CHI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialCH2IFraction", TestProblemData.CH2I_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialCH3IIFraction", TestProblemData.CH3II_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialC2IFraction", TestProblemData.C2I_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHCOIIFraction", TestProblemData.HCOII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialOHIFraction", TestProblemData.OHI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialH2OIFraction", TestProblemData.H2OI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialO2IFraction", TestProblemData.O2I_Fraction);

    // Parse optional inner-region Glover network fraction overrides.
    if (include_inner) {
      ret += enzo::read_param(line, "TestProblemInitialCOIFractionInner",
                              TestProblemData.COI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCIFractionInner",
                              TestProblemData.CI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCIIFractionInner",
                              TestProblemData.CII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialOIFractionInner",
                              TestProblemData.OI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialOIIFractionInner",
                              TestProblemData.OII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialSiIFractionInner",
                              TestProblemData.SiI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialSiIIFractionInner",
                              TestProblemData.SiII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialSiIIIFractionInner",
                              TestProblemData.SiIII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCHIFractionInner",
                              TestProblemData.CHI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCH2IFractionInner",
                              TestProblemData.CH2I_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialCH3IIFractionInner",
                              TestProblemData.CH3II_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialC2IFractionInner",
                              TestProblemData.C2I_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialHCOIIFractionInner",
                              TestProblemData.HCOII_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialOHIFractionInner",
                              TestProblemData.OHI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialH2OIFractionInner",
                              TestProblemData.H2OI_Fraction_Inner);
      ret += enzo::read_param(line, "TestProblemInitialO2IFractionInner",
                              TestProblemData.O2I_Fraction_Inner);
    }
  }

  return ret;
}

// Populates GridHydroMHDFieldIndices for grid g and normalizes optional field slots
// (InternalEnergy, TotalEnergy, Velocity2/3, Bfield1..3, PhiField) to -1 when absent to
// avoid 0-index collision with Density. Returns SUCCESS or FAIL.
int IdentifyGridHydroMHDFields(grid &g, GridHydroMHDFieldIndices &out) {
  out = GridHydroMHDFieldIndices{};
  if (g.IdentifyPhysicalQuantities(out.DensNum, out.GENum, out.Vel1Num, out.Vel2Num, out.Vel3Num,
                                   out.TENum) == FAIL) {
    return FAIL;
  }
  out.has_mhd = enzo::hydro::is_mhd(HydroMethod);
  if (out.has_mhd) {
    if (g.IdentifyMHDQuantities(out.B1Num, out.B2Num, out.B3Num, out.PhiNum) == FAIL) {
      return FAIL;
    }
  }
  int field_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  const int nfields = g.ReturnNumberOfBaryonFields();
  g.ReturnFieldType(field_types);
  NormalizeOptionalFieldIndex(out.GENum, field_types, nfields, InternalEnergy);
  NormalizeOptionalFieldIndex(out.TENum, field_types, nfields, TotalEnergy);
  NormalizeOptionalFieldIndex(out.Vel2Num, field_types, nfields, Velocity2);
  NormalizeOptionalFieldIndex(out.Vel3Num, field_types, nfields, Velocity3);
  if (out.has_mhd) {
    NormalizeOptionalFieldIndex(out.B1Num, field_types, nfields, Bfield1);
    NormalizeOptionalFieldIndex(out.B2Num, field_types, nfields, Bfield2);
    NormalizeOptionalFieldIndex(out.B3Num, field_types, nfields, Bfield3);
    NormalizeOptionalFieldIndex(out.PhiNum, field_types, nfields, PhiField);
  }
  return SUCCESS;
}

// Writes cell idx hydro/MHD state (rho, specific internal energy e_internal, and velocity)
// to host baryon fields of g. Updates GasEnergy under DualEnergyFormalism and composes
// TotalEnergy (omitting kinetic/magnetic terms for Zeus_Hydro; adding 0.5*B^2/rho for MHD).
void WriteCellHydroMHDState(grid &g, const GridHydroMHDFieldIndices &f, int idx, Real rho,
                            Real e_internal, Real vx, Real vy, Real vz) {
  g.AccessBaryonField(f.DensNum)[idx] = rho;
  g.AccessBaryonField(f.Vel1Num)[idx] = vx;
  if (f.Vel2Num >= 0) {
    g.AccessBaryonField(f.Vel2Num)[idx] = vy;
  }
  if (f.Vel3Num >= 0) {
    g.AccessBaryonField(f.Vel3Num)[idx] = vz;
  }
  if (DualEnergyFormalism && f.GENum >= 0) {
    g.AccessBaryonField(f.GENum)[idx] = e_internal;
  }
  Real te = e_internal;
  if (HydroMethod != Zeus_Hydro) {
    Real v2 = vx * vx;
    if (f.Vel2Num >= 0) {
      v2 += vy * vy;
    }
    if (f.Vel3Num >= 0) {
      v2 += vz * vz;
    }
    te += Real(0.5) * v2;
    if (f.has_mhd && rho > Real(0) && f.B1Num >= 0) {
      te += enzo::eos::magnetic_specific(rho, g.AccessBaryonField(f.B1Num)[idx],
                                         g.AccessBaryonField(f.B2Num)[idx],
                                         g.AccessBaryonField(f.B3Num)[idx], true);
    }
  }
  if (f.TENum >= 0) {
    g.AccessBaryonField(f.TENum)[idx] = te;
  }
}

}  // namespace init
}  // namespace enzo
