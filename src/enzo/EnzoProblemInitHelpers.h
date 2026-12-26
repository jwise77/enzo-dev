#ifndef ENZO_PROBLEM_INIT_HELPERS_H_
#define ENZO_PROBLEM_INIT_HELPERS_H_

#include <cstddef>

#include "macros_and_parameters.h"
#include "typedefs.h"

#ifndef ENZO_PROBLEM_INIT_PURE_ONLY
#include <functional>

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;
#endif

namespace enzo {
namespace init {

struct HydroFieldsOptions {
  int rank = 3;
  bool always_3_vel = false;
  bool include_total_energy = true;
  bool zeus_uses_internal_energy = false;
  bool dual_energy = false;
  const char *ge_label = "GasEnergy";
};

struct FieldEntry {
  field_type type = FieldUndefined;
  const char *label = NULL;
  const char *units = NULL;
};

// Pure-core composable field-schema builder pairing FieldType[] and DataLabel[]/DataUnits[]
// so grid initializers and problem initializers share a single source of truth.
class FieldSchema {
 public:
  FieldSchema() = default;

  // Appends (type, label, units) up to MAX_NUMBER_OF_BARYON_FIELDS while always incrementing
  // requested_count_ for capacity diagnostics.
  FieldSchema &add(field_type type, const char *label, const char *units = NULL) {
    ++requested_count_;
    if (count_ < MAX_NUMBER_OF_BARYON_FIELDS) {
      entries_[count_].type = type;
      entries_[count_].label = label;
      entries_[count_].units = units;
      ++count_;
    }
    return *this;
  }

  // Appends (type, label, units) only if no existing entry already has type (skipping
  // deduplication for FieldUndefined).
  FieldSchema &add_unique(field_type type, const char *label, const char *units = NULL) {
    if (type != FieldUndefined) {
      for (int i = 0; i < count_; ++i) {
        if (entries_[i].type == type) {
          return *this;
        }
      }
    }
    return add(type, label, units);
  }

  FieldSchema &add_if(bool cond, field_type type, const char *label, const char *units = NULL) {
    if (cond) {
      add(type, label, units);
    }
    return *this;
  }

  /* Canonical Enzo 3.0 TotalEnergyFirst ordering shared across PPM, RK, and MHD-CT. */
  FieldSchema &add_hydro(const HydroFieldsOptions &opts) {
    add(Density, "Density");
    add_energy_fields(opts);
    add_velocity_fields(opts.rank, opts.always_3_vel);
    return *this;
  }

  // Convenience overload building HydroFieldsOptions from (rank, always_3_vel, dual_energy,
  // ge_label) and appending standard hydro fields.
  FieldSchema &add_hydro(int rank, bool always_3_vel, bool dual_energy,
                         const char *ge_label = "GasEnergy") {
    HydroFieldsOptions opts;
    opts.rank = rank;
    opts.always_3_vel = always_3_vel;
    opts.dual_energy = dual_energy;
    opts.ge_label = ge_label;
    return add_hydro(opts);
  }

  // Appends cell-centered MHD magnetic fields (Bx, By, Bz) and optional hyperbolic (Phi) or
  // Poisson (Phip) divergence-cleaning potentials.
  FieldSchema &add_mhd(bool use_mhd, bool has_phi, bool has_phip, const char *phip_label = "Phip") {
    if (use_mhd) {
      add(Bfield1, "Bx");
      add(Bfield2, "By");
      add(Bfield3, "Bz");
    }
    if (has_phi) {
      add(PhiField, "Phi");
    }
    if (has_phip) {
      add(Phi_pField, phip_label);
    }
    return *this;
  }

  FieldSchema &add_cr(bool cr_model, const char *label = "CREnergyDensity") {
    return add_if(cr_model, CRDensity, label);
  }

  // Appends primordial chemistry species densities for multi_species levels 1 (e-, H, He),
  // 2 (HM, H2I, H2II), and 3 (DI, DII, HDI).
  FieldSchema &add_species(int multi_species) {
    if (multi_species > 0) {
      add(ElectronDensity, "Electron_Density");
      add(HIDensity, "HI_Density");
      add(HIIDensity, "HII_Density");
      add(HeIDensity, "HeI_Density");
      add(HeIIDensity, "HeII_Density");
      add(HeIIIDensity, "HeIII_Density");
      if (multi_species > 1) {
        add(HMDensity, "HM_Density");
        add(H2IDensity, "H2I_Density");
        add(H2IIDensity, "H2II_Density");
      }
      if (multi_species > 2) {
        add(DIDensity, "DI_Density");
        add(DIIDensity, "DII_Density");
        add(HDIDensity, "HDI_Density");
      }
    }
    return *this;
  }

  // Appends deduplicated metallicity, optional SNIa/SNII metal tracers, and legacy
  // MultiMetals == 1 (ExtraType0/1) fields when use_metals is true.
  FieldSchema &add_metals(bool use_metals, bool snia = false, bool snii = false,
                          bool multi_metals = false, const char *metal_label = "Metal_Density") {
    if (use_metals) {
      add_unique(Metallicity, metal_label);
      if (snia) {
        add_unique(MetalSNIaDensity, "MetalSNIa_Density");
      }
      if (snii) {
        add_unique(MetalSNIIDensity, "MetalSNII_Density");
      }
      if (multi_metals) {
        add_unique(ExtraType0, "Z_Field1");
        add_unique(ExtraType1, "Z_Field2");
      }
    }
    return *this;
  }

  // Appends Glover chemical network species densities selected by GloverChemistryModel (gcm
  // modes 1, 2, 3, 5, 7).
  FieldSchema &add_glover(int gcm) {
    if (gcm <= 0) {
      return *this;
    }
    add(HIIDensity, "HII_Density");
    add(HIDensity, "HI_Density");
    add(H2IDensity, "H2I_Density");
    if (gcm == 1 || gcm == 2 || gcm == 3 || gcm == 7) {
      add(DIDensity, "DI_Density");
      add(DIIDensity, "DII_Density");
      add(HDIDensity, "HDI_Density");
      add(HeIDensity, "HeI_Density");
      add(HeIIDensity, "HeII_Density");
      add(HeIIIDensity, "HeIII_Density");
    }
    // Heavy atomic/ionic coolants (CO, C, O, Si) and molecular species for modes 2, 3, 5, 7.
    if (gcm == 3 || gcm == 5 || gcm == 7) {
      add(COIDensity, "COI_Density");
    }
    if (gcm == 2 || gcm == 3 || gcm == 7) {
      add(CIDensity, "CI_Density");
      add(CIIDensity, "CII_Density");
      add(OIDensity, "OI_Density");
      add(OIIDensity, "OII_Density");
    }
    if (gcm == 2 || gcm == 3) {
      add(SiIDensity, "SiI_Density");
      add(SiIIDensity, "SiII_Density");
      add(SiIIIDensity, "SiIII_Density");
    }
    if (gcm == 3 || gcm == 7) {
      add(CHIDensity, "CHI_Density");
      add(CH2IDensity, "CH2I_Density");
      add(CH3IIDensity, "CH3II_Density");
      add(C2IDensity, "C2I_Density");
      add(HCOIIDensity, "HCOII_Density");
      add(OHIDensity, "OHI_Density");
      add(H2OIDensity, "H2OI_Density");
      add(O2IDensity, "O2I_Density");
    }
    return *this;
  }

  FieldSchema &add_fuv_pe_heating(bool active) {
    if (active) {
      add(FUVRate, "FUV_FluxDensity");
      add(PeHeatingRate, "Pe_heating_rate");
    }
    return *this;
  }

  // Appends Moray/ray-tracing photoionization and photodissociation rate fields (HI_kph,
  // PhotoGamma, optional He rates, and H2/HM rates) when TRANSFER is compiled and active.
  FieldSchema &add_rt_rates(bool rt_active, int multi_species, bool hydrogen_only,
                            bool include_h2ii_hm = true) {
#ifdef TRANSFER
    if (rt_active && multi_species > 0) {
      add(kphHI, "HI_kph");
      add(PhotoGamma, "PhotoGamma");
      if (!hydrogen_only) {
        add(kphHeI, "HeI_kph");
        add(kphHeII, "HeII_kph");
      }
      if (multi_species > 1) {
        add(kdissH2I, "H2I_kdiss");
        if (include_h2ii_hm) {
          add(kdissH2II, "H2II_kdiss");
          add(kphHM, "HM_kph");
        }
      }
    }
#else
    if (rt_active && multi_species > 0 && !hydrogen_only && include_h2ii_hm) {
      return *this;
    }
#endif
    return *this;
  }

  // Appends FLD photoionization/photodissociation rate fields (kphHI, PhotoGamma, optional
  // He and H2I rates) when TRANSFER is compiled and active.
  FieldSchema &add_fld_rates(bool active, bool hydrogen_only, bool include_h2 = false) {
#ifdef TRANSFER
    if (active) {
      add(kphHI, "kphHI");
      add(PhotoGamma, "PhotoGamma");
      if (!hydrogen_only) {
        add(kphHeI, "kphHeI");
        add(kphHeII, "kphHeII");
      }
      if (include_h2) {
        add(kdissH2I, "kdissH2I");
      }
    }
#else
    if (active && !hydrogen_only && include_h2) {
      return *this;
    }
#endif
    return *this;
  }

  // Appends 3-component radiation pressure acceleration fields (RadAccel1..3 or
  // x/y/z-RadPressure) when TRANSFER is compiled and active.
  FieldSchema &add_rad_pressure(bool rad_pressure_active, bool use_rad_accel_labels = false) {
#ifdef TRANSFER
    if (rad_pressure_active) {
      if (use_rad_accel_labels) {
        add(RadPressure0, "RadAccel1");
        add(RadPressure1, "RadAccel2");
        add(RadPressure2, "RadAccel3");
      } else {
        add(RadPressure0, "x-RadPressure");
        add(RadPressure1, "y-RadPressure");
        add(RadPressure2, "z-RadPressure");
      }
    }
#else
    if (rad_pressure_active && use_rad_accel_labels) {
      return *this;
    }
#endif
    return *this;
  }

  FieldSchema &add_fld_radiation(bool active, const char *label = "Grey_Radiation_Energy") {
    return add_if(active, RadiationFreq0, label);
  }

  // Appends fuzzy dark matter (FDM) wavefunction components (RePsi, ImPsi) and optional
  // FDMDensity field.
  FieldSchema &add_fdm(bool active, bool underscore_labels = true,
                       bool include_fdm_density = true) {
    if (active) {
      add(RePsi, underscore_labels ? "Re_Psi" : "RePsi");
      add(ImPsi, underscore_labels ? "Im_Psi" : "ImPsi");
      if (include_fdm_density) {
        add(FDMDensity, "FDMDensity");
      }
    }
    return *this;
  }

  // Appends 3D turbulent driving acceleration fields (x/y/z-acceleration or
  // DrivingField1..3) when active.
  FieldSchema &add_driving(bool active, bool accel_labels = false) {
    if (active) {
      if (accel_labels) {
        add(DrivingField1, "x-acceleration");
        add(DrivingField2, "y-acceleration");
        add(DrivingField3, "z-acceleration");
      } else {
        add(DrivingField1, "DrivingField1");
        add(DrivingField2, "DrivingField2");
        add(DrivingField3, "DrivingField3");
      }
    }
    return *this;
  }

  // Appends shock-finder Mach number and optional PreShock_Temperature and
  // PreShock_Density fields.
  FieldSchema &add_shocks(bool shock_find, bool store_preshock = true) {
    if (shock_find) {
      add(Mach, "Mach");
      if (store_preshock) {
        add(PreShockTemperature, "PreShock_Temperature");
        add(PreShockDensity, "PreShock_Density");
      }
    }
    return *this;
  }

  // Appends gravitational potential (pot_label) and optional 3-component acceleration fields
  // when write_potential is enabled.
  FieldSchema &add_grav_potential(bool write_potential, const char *pot_label = "Grav_Potential",
                                  bool include_accel_fields = false) {
    if (write_potential) {
      add(GravPotential, pot_label);
      if (include_accel_fields) {
        add(AccelerationField1, "AccelerationField1");
        add(AccelerationField2, "AccelerationField2");
        add(AccelerationField3, "AccelerationField3");
      }
    }
    return *this;
  }

  int count() const { return count_; }
  int total_requested() const { return requested_count_; }
  bool exceeds_active_capacity() const { return requested_count_ >= MAX_NUMBER_OF_BARYON_FIELDS; }

  const FieldEntry &entry(int idx) const { return entries_[idx]; }

  // Linear search returning the zero-based slot index of type, or -1 if absent.
  int find(field_type type) const {
    for (int i = 0; i < count_; ++i) {
      if (entries_[i].type == type) {
        return i;
      }
    }
    return -1;
  }

  int find_or_zero(field_type type) const {
    const int idx = find(type);
    return (idx >= 0) ? idx : 0;
  }

  void apply_to_fields(int (&field_types)[MAX_NUMBER_OF_BARYON_FIELDS], int &nfields) const {
    nfields = count_;
    for (int i = 0; i < count_; ++i) {
      field_types[i] = entries_[i].type;
    }
  }

  void apply_to_labels(const char *(&labels)[MAX_NUMBER_OF_BARYON_FIELDS],
                       const char *(&units)[MAX_NUMBER_OF_BARYON_FIELDS]) const {
    for (int i = 0; i < count_; ++i) {
      labels[i] = entries_[i].label;
      units[i] = entries_[i].units;
    }
  }

 private:
  // Appends primary energy (TotalEnergy or InternalEnergy for ZEUS) and secondary GasEnergy
  // when dual_energy is enabled.
  void add_energy_fields(const HydroFieldsOptions &opts) {
    if (opts.include_total_energy) {
      if (opts.zeus_uses_internal_energy) {
        add(InternalEnergy, opts.ge_label);
      } else {
        add(TotalEnergy, "TotalEnergy");
      }
    }
    if (opts.dual_energy && !opts.zeus_uses_internal_energy) {
      add(InternalEnergy, opts.ge_label);
    }
  }

  // Appends Velocity1..3 according to rank (or all three when always_3_vel is true).
  void add_velocity_fields(int rank, bool always_3_vel) {
    add(Velocity1, "x-velocity");
    if (rank > 1 || always_3_vel) {
      add(Velocity2, "y-velocity");
    }
    if (rank > 2 || always_3_vel) {
      add(Velocity3, "z-velocity");
    }
  }

  FieldEntry entries_[MAX_NUMBER_OF_BARYON_FIELDS];
  int count_ = 0;
  int requested_count_ = 0;
};

// Computes default Lagrangian refinement mass threshold overdensity * prod_d(dx_d)^power
// in code units from top-grid cell widths.
inline Real ComputeDefaultMinMassForRefinement(Real overdensity, int rank, const FLOAT left_edge[],
                                               const FLOAT right_edge[], const int dims[],
                                               int power = 1) {
  Real mass = overdensity;
  for (int dim = 0; dim < rank; ++dim) {
    const FLOAT cell_width = (right_edge[dim] - left_edge[dim]) / Real(dims[dim]);
    for (int p = 0; p < power; ++p) {
      mass *= cell_width;
    }
  }
  return mass;
}

struct GridHydroMHDFieldIndices {
  int DensNum = -1;
  int GENum = -1;
  int TENum = -1;
  int Vel1Num = -1;
  int Vel2Num = -1;
  int Vel3Num = -1;
  int B1Num = -1;
  int B2Num = -1;
  int B3Num = -1;
  int PhiNum = -1;
  bool has_mhd = false;
};

// IdentifyPhysicalQuantities/IdentifyMHDQuantities initialize absent field
// indices to 0 (not -1), which collides with Density (BaryonField[0]).
// Validate every optional slot against its actual FieldType entry.
inline void NormalizeOptionalFieldIndex(int &slot, const int field_types[], int nfields,
                                        int expected_type) {
  if (slot < 0 || slot >= nfields || field_types[slot] != expected_type) {
    slot = -1;
  }
}

#ifndef ENZO_PROBLEM_INIT_PURE_ONLY

struct RefineAtStartOptions {
  int max_level = -1;  // < 0 uses global MaximumRefinementLevel
  bool project_to_parent = true;
};

struct HydroRKSchemaOptions {
  bool use_gas = true;
  bool include_mhd = false;
  bool mhd_when_use_mhd = false;
  bool include_phip = false;
  bool include_cr = false;
  bool include_species = false;
  bool include_rt = false;
  bool include_driving = false;
  bool driving_requires_rk = false;
  bool include_sn_colour = false;
  bool include_grav_potential = false;
  bool include_accel_fields = false;
};

FieldSchema BuildUniformGridFieldSchema(int rank);
FieldSchema BuildCoolingTestFieldSchema(int rank);
FieldSchema BuildBasicHydroFieldSchema(int rank, bool dual_energy, bool write_potential = false,
                                       const char *pot_label = "Grav_Potential");
FieldSchema BuildHydroShockTubesFieldSchema(int rank);
FieldSchema BuildPoissonSolverTestFieldSchema();
FieldSchema BuildSphereCollapseFieldSchema(int rank, bool use_metals, bool use_colour,
                                           const char *colour_label = "SN_Colour");
FieldSchema BuildGalaxySimulationFieldSchema(int rank, bool use_metallicity);
FieldSchema BuildCRTestFieldSchema();
FieldSchema BuildDrivenFlowFieldSchema();
FieldSchema BuildMHDBlastLoopFieldSchema(bool write_potential, bool use_metal);
FieldSchema BuildMHDOrszagTangFieldSchema();
FieldSchema BuildShearingBox3DFieldSchema();
FieldSchema BuildShearingBox2DFieldSchema();
FieldSchema BuildTurbulenceSimulationFieldSchema(int rank);
FieldSchema BuildCosmologySimulationFieldSchema(bool use_metallicity);
FieldSchema BuildNestedCosmologySimulationFieldSchema(int rank, bool has_baryons,
                                                      bool use_metallicity);
FieldSchema BuildZeldovichPancakeFieldSchema();
FieldSchema BuildFDMCollapseFieldSchema(int rank);
FieldSchema BuildLightBosonFieldSchema();
FieldSchema BuildPhotonTestFieldSchema(int rank, bool use_metal_or_colour, const char *metal_label);
FieldSchema BuildRadHydroFLDFieldSchema(bool include_h, bool include_he, bool include_rates,
                                        bool include_emissivity,
                                        const char *ge_label = "Internal_Energy",
                                        const char *rad_label = "Grey_Radiation_Energy",
                                        bool include_dual_energy = true);
FieldSchema BuildHydroRKFieldSchema(const HydroRKSchemaOptions &opts);

void RegisterGlobalFieldSchema(const FieldSchema &schema, bool setup_mhdct_labels = true);
void RegisterUniformGridDataLabels(int rank, bool setup_mhdct_labels = true);

void SetDefaultMinMassForRefinement(const TopGridData &meta, int method_slot = 0, int power = 1);
void SetDefaultCosmoMinMassForRefinement(const TopGridData &meta, Real omega_baryon_now,
                                         Real omega_cdm_now, Real omega_matter_now);

void ClearLevelArray(LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY]);
int ProjectHierarchyToParents(LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY],
                              int max_level);

int RefineHierarchyAtStart(TopGridData &meta, HierarchyEntry &top_grid,
                           const std::function<int(grid *, int)> &init_subgrid_fn,
                           const RefineAtStartOptions &opts = RefineAtStartOptions{},
                           const std::function<int(LevelHierarchyEntry *[])> &pre_project_fn = {});

int IdentifyGridHydroMHDFields(grid &g, GridHydroMHDFieldIndices &out);
void WriteCellHydroMHDState(grid &g, const GridHydroMHDFieldIndices &f, int idx, Real rho,
                            Real e_internal, Real vx, Real vy = Real(0), Real vz = Real(0));

int ReadTestProblemChemistryParam(const char *line, bool include_inner = false,
                                  bool include_glover = false);

#endif  // ENZO_PROBLEM_INIT_PURE_ONLY

}  // namespace init
}  // namespace enzo

#endif  // ENZO_PROBLEM_INIT_HELPERS_H_
