#include <cmath>
#include <cstdio>
#include <cstring>

#define ENZO_PROBLEM_INIT_PURE_ONLY
#include "EnzoProblemInitHelpers.h"
#include "CosmologySimulationHelpers.h"
#include "Riemann2DParameters.h"

namespace {

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckEqInt(int actual, int expected, const char *msg) {
  if (actual != expected) {
    std::fprintf(stderr, "FAIL: %s (actual=%lld expected=%lld)\n", msg,
                 static_cast<long long>(actual), static_cast<long long>(expected));
    ++g_failures;
  }
}

void CheckEqStr(const char *actual, const char *expected, const char *msg) {
  const bool ok = (actual == NULL && expected == NULL) ||
                  (actual != NULL && expected != NULL && std::strcmp(actual, expected) == 0);
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s (actual=%s expected=%s)\n", msg, actual ? actual : "<null>",
                 expected ? expected : "<null>");
    ++g_failures;
  }
}

void CheckClose(Real actual, Real expected, Real tol, const char *msg) {
  if (!(std::fabs(actual - expected) <= tol)) {
    std::fprintf(stderr, "FAIL: %s (actual=%.12g expected=%.12g tol=%.3g)\n", msg,
                 static_cast<double>(actual), static_cast<double>(expected),
                 static_cast<double>(tol));
    ++g_failures;
  }
}

void TestHydroOrdersAndOptions() {
  using enzo::init::FieldSchema;
  using enzo::init::HydroFieldsOptions;

  // 1D TotalEnergyFirst, DualEnergy OFF
  {
    FieldSchema s;
    s.add_hydro(1, false, false);
    CheckEqInt(s.count(), 3, "1D TE-first count");
    CheckEqInt(s.entry(0).type, Density, "1D TE-first [0]");
    CheckEqInt(s.entry(1).type, TotalEnergy, "1D TE-first [1]");
    CheckEqInt(s.entry(2).type, Velocity1, "1D TE-first [2]");
    CheckEqStr(s.entry(2).label, "x-velocity", "1D TE-first vel1 label");
    CheckEqInt(s.find(Velocity2), -1, "1D TE-first missing vel2");
    CheckEqInt(s.find_or_zero(Velocity2), 0, "1D TE-first find_or_zero");
  }

  // 2D TotalEnergyFirst, always_3_vel = true, DualEnergy ON, custom ge_label
  {
    FieldSchema s;
    s.add_hydro(2, true, true, "Internal_Energy");
    CheckEqInt(s.count(), 6, "2D TE-first 3-vel dual count");
    CheckEqInt(s.entry(0).type, Density, "te-first [0]");
    CheckEqInt(s.entry(1).type, TotalEnergy, "te-first [1]");
    CheckEqInt(s.entry(2).type, InternalEnergy, "te-first [2]");
    CheckEqInt(s.entry(3).type, Velocity1, "te-first [3]");
    CheckEqInt(s.entry(4).type, Velocity2, "te-first [4]");
    CheckEqInt(s.entry(5).type, Velocity3, "te-first [5]");
    CheckEqStr(s.entry(2).label, "Internal_Energy", "custom ge_label");
  }

  // Zeus internal energy replacement (no duplicate InternalEnergy when dual_energy=true)
  {
    HydroFieldsOptions opts;
    opts.rank = 3;
    opts.zeus_uses_internal_energy = true;
    opts.dual_energy = true;
    FieldSchema s;
    s.add_hydro(opts);
    CheckEqInt(s.count(), 5, "Zeus 3D count");
    CheckEqInt(s.entry(1).type, InternalEnergy, "Zeus [1] InternalEnergy");
    CheckEqInt(s.find(TotalEnergy), -1, "Zeus has no TotalEnergy");
  }

  // Isothermal (include_total_energy = false)
  {
    HydroFieldsOptions opts;
    opts.rank = 3;
    opts.include_total_energy = false;
    opts.dual_energy = false;
    FieldSchema s;
    s.add_hydro(opts);
    CheckEqInt(s.count(), 4, "Isothermal 3D count");
    CheckEqInt(s.find(TotalEnergy), -1, "Isothermal no TE");
    CheckEqInt(s.find(Velocity1), 1, "Isothermal vel1 at index 1");
  }
}

void TestPhysicsExtensionsAndApply() {
  using enzo::init::FieldSchema;

  // Schema A (24 fields, safely within MAX_NUMBER_OF_BARYON_FIELDS even without TRANSFER)
  {
    FieldSchema s;
    s.add_hydro(3, false, true).add_mhd(true, true, true, "Phi_p").add_cr(true).add_species(3);

    // 6 (hydro+GE) + 5 (MHD+Phi+Phip) + 1 (CR) + 12 (species) = 24
    CheckEqInt(s.count(), 24, "Schema A count");
    CheckEqStr(s.entry(s.find(Phi_pField)).label, "Phi_p", "custom phip label");
    CheckEqStr(s.entry(s.find(CRDensity)).label, "CREnergyDensity", "CR label");
    CheckEqStr(s.entry(s.find(HDIDensity)).label, "HDI_Density", "MultiSpecies=3 HDI");

    int field_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int nfields = 0;
    s.apply_to_fields(field_types, nfields);
    CheckEqInt(nfields, 24, "apply_to_fields A count");
    CheckEqInt(field_types[0], Density, "apply_to_fields A [0]");
    CheckEqInt(field_types[23], HDIDensity, "apply_to_fields A [23]");

    const char *labels[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    const char *units[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    s.apply_to_labels(labels, units);
    CheckEqStr(labels[0], "Density", "apply_to_labels A [0]");
    CheckEqStr(labels[23], "HDI_Density", "apply_to_labels A [23]");
    CheckTrue(units[0] == NULL && units[23] == NULL, "apply_to_labels A NULL units");
  }

  // Schema B (19 fields)
  {
    FieldSchema s;
    s.add_metals(true, true, true, true)
        .add_driving(true, true)
        .add_shocks(true, true)
        .add_grav_potential(true, "PotentialField", true)
        .add_fld_radiation(true)
        .add_fdm(true, true, true);

    // 5 (metals) + 3 (driving) + 3 (shocks) + 4 (grav+accel) + 1 (FLD) + 3 (FDM) = 19
    CheckEqInt(s.count(), 19, "Schema B count");
    CheckEqStr(s.entry(s.find(MetalSNIaDensity)).label, "MetalSNIa_Density", "SNIa label");
    CheckEqStr(s.entry(s.find(MetalSNIIDensity)).label, "MetalSNII_Density", "SNII label");
    CheckEqStr(s.entry(s.find(ExtraType1)).label, "Z_Field2", "MultiMetals ExtraType1");
    CheckEqStr(s.entry(s.find(DrivingField1)).label, "x-acceleration", "Driving accel label");
    CheckEqStr(s.entry(s.find(PreShockDensity)).label, "PreShock_Density", "PreShock label");
    CheckEqStr(s.entry(s.find(GravPotential)).label, "PotentialField", "GravPotential label");
    CheckEqStr(s.entry(s.find(AccelerationField3)).label, "AccelerationField3", "Accel3 label");
    CheckEqStr(s.entry(s.find(RadiationFreq0)).label, "Grey_Radiation_Energy", "FLD label");
    CheckEqStr(s.entry(s.find(RePsi)).label, "Re_Psi", "FDM Re_Psi label");

    int field_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int nfields = 0;
    s.apply_to_fields(field_types, nfields);
    CheckEqInt(nfields, 19, "apply_to_fields B count");
    CheckEqInt(field_types[18], FDMDensity, "apply_to_fields B [18]");

    const char *labels[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    const char *units[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    s.apply_to_labels(labels, units);
    CheckEqStr(labels[18], "FDMDensity", "apply_to_labels B [18]");
    CheckTrue(units[18] == NULL, "apply_to_labels B NULL units");
  }

  // Capacity clamp at MAX_NUMBER_OF_BARYON_FIELDS
  {
    FieldSchema s;
    for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS + 5; ++i) {
      s.add(Density, "Density");
    }
    CheckEqInt(s.count(), MAX_NUMBER_OF_BARYON_FIELDS, "FieldSchema capacity clamp");
  }
}

void TestGloverAndTransferSchemas() {
  using enzo::init::FieldSchema;

  const int gcm_modes[] = {0, 1, 2, 3, 4, 5, 7};
  const int expected_counts[] = {0, 9, 16, 25, 3, 4, 22};
  for (int idx = 0; idx < 7; ++idx) {
    FieldSchema s;
    s.add_glover(gcm_modes[idx]);
    CheckEqInt(s.count(), expected_counts[idx], "Glover species count");
  }

  // RT rates, FLD rates, and radiation pressure
  {
    FieldSchema s;
    s.add_rt_rates(true, 2, false, true).add_rad_pressure(true, true);
#ifdef TRANSFER
    CheckEqInt(s.count(), 10, "RT rates (MS=2, full He, H2II/HM) + RadAccel count");
    CheckEqStr(s.entry(0).label, "HI_kph", "RT kphHI label");
    CheckEqStr(s.entry(6).label, "HM_kph", "RT kphHM label");
    CheckEqStr(s.entry(7).label, "RadAccel1", "RadAccel1 label");
#else
    CheckEqInt(s.count(), 0, "RT rates disabled without TRANSFER");
#endif
  }

  {
    FieldSchema s;
    s.add_fld_rates(true, false, true);
#ifdef TRANSFER
    CheckEqInt(s.count(), 5, "FLD rates count");
    CheckEqStr(s.entry(0).label, "kphHI", "FLD kphHI label");
    CheckEqStr(s.entry(1).label, "PhotoGamma", "FLD PhotoGamma label");
    CheckEqStr(s.entry(2).label, "kphHeI", "FLD kphHeI label");
    CheckEqStr(s.entry(3).label, "kphHeII", "FLD kphHeII label");
    CheckEqStr(s.entry(4).label, "kdissH2I", "FLD kdissH2I label");
#else
    CheckEqInt(s.count(), 0, "FLD rates disabled without TRANSFER");
#endif
  }
}

void TestComputeDefaultMinMassForRefinement() {
  using enzo::init::ComputeDefaultMinMassForRefinement;

  const FLOAT left[3] = {0.0, -1.0, 2.0};
  const FLOAT right[3] = {2.0, 3.0, 10.0};
  const int dims[3] = {16, 32, 64};

  // dx = 0.125, dy = 0.125, dz = 0.125
  const Real m1 = ComputeDefaultMinMassForRefinement(Real(4.0), 1, left, right, dims, 1);
  CheckClose(m1, Real(0.5), Real(1e-6), "1D default min mass");

  const Real m2 = ComputeDefaultMinMassForRefinement(Real(8.0), 2, left, right, dims, 1);
  CheckClose(m2, Real(0.125), Real(1e-6), "2D default min mass");

  const Real m3 = ComputeDefaultMinMassForRefinement(Real(8.0), 3, left, right, dims, 1);
  CheckClose(m3, Real(0.015625), Real(1e-6), "3D default min mass");

  // Non-cubic + power=2 (e.g., HydroShockTubes / Sod 2-power scaling)
  const FLOAT left_nc[3] = {0.0, 0.0, 0.0};
  const FLOAT right_nc[3] = {1.0, 2.0, 4.0};
  const int dims_nc[3] = {4, 4, 4};  // widths: 0.25, 0.5, 1.0
  const Real mp2 = ComputeDefaultMinMassForRefinement(Real(2.0), 3, left_nc, right_nc, dims_nc, 2);
  // 2 * (0.25^2) * (0.5^2) * (1.0^2) = 2 * 0.0625 * 0.25 * 1.0 = 0.03125
  CheckClose(mp2, Real(0.03125), Real(1e-6), "3D non-cubic power=2 min mass");
}

void TestCosmologyGridFileNameResolution() {
  using enzo::cosmo_init::CosmologyGridFileNames;
  using enzo::cosmo_init::ResolveCosmologyGridFileName;

  char buf[MAX_LINE_LENGTH] = {};
  const char *null_res = ResolveCosmologyGridFileName((const char *)NULL, 0, true, buf);
  CheckTrue(null_res == NULL, "NULL base returns NULL");

  const char *single_res = ResolveCosmologyGridFileName("GridDensity", 0, false, buf);
  CheckEqStr(single_res, "GridDensity", "single-grid keeps base name unchanged");

  const char *multi0 = ResolveCosmologyGridFileName("GridDensity", 0, true, buf);
  CheckEqStr(multi0, "GridDensity.0", "multi-grid gridnum=0 suffix");

  const char *multi12 = ResolveCosmologyGridFileName("ParticlePositions", 12, true, buf);
  CheckEqStr(multi12, "ParticlePositions.12", "multi-grid gridnum=12 suffix");

  struct MockCosmoCfg {
    char *DensityName = NULL;
    char *TotalEnergyName = NULL;
    char *GasEnergyName = NULL;
    char *VelocityNames[MAX_DIMENSION] = {NULL, NULL, NULL};
    char *ParticlePositionName = NULL;
    char *ParticleVelocityName = NULL;
    char *ParticleDisplacementName = NULL;
    char *ParticleMassName = NULL;
    char *ParticleTypeName = NULL;
    char *ParticlePositionNames[MAX_DIMENSION] = {NULL, NULL, NULL};
    char *ParticleVelocityNames[MAX_DIMENSION] = {NULL, NULL, NULL};
    char *ParticleDisplacementNames[MAX_DIMENSION] = {NULL, NULL, NULL};
  };

  char dens[] = "GridDensity";
  char vel0[] = "GridVelX";
  char vel1[] = "GridVelY";
  char ppos[] = "ParticlePositions";
  char ptype[] = "PartType";
  MockCosmoCfg cfg;
  cfg.DensityName = dens;
  cfg.VelocityNames[0] = vel0;
  cfg.VelocityNames[1] = vel1;
  cfg.ParticlePositionName = ppos;
  cfg.ParticleTypeName = ptype;

  CosmologyGridFileNames f_single;
  f_single.resolve(cfg, 1, false, 2);
  CheckEqStr(f_single.DensityName, "GridDensity", "struct single DensityName");
  CheckEqStr(f_single.VelocityNames[0], "GridVelX", "struct single Vel[0]");
  CheckEqStr(f_single.VelocityNames[1], "GridVelY", "struct single Vel[1]");
  CheckTrue(f_single.VelocityNames[2] == NULL, "struct single Vel[2] NULL");
  CheckTrue(f_single.GasEnergyName == NULL, "struct single GasEnergyName NULL");

  CosmologyGridFileNames f_multi;
  f_multi.resolve(cfg, 1, true, 2);
  CheckEqStr(f_multi.DensityName, "GridDensity.1", "struct multi DensityName");
  CheckEqStr(f_multi.VelocityNames[0], "GridVelX.1", "struct multi Vel[0]");
  CheckEqStr(f_multi.VelocityNames[1], "GridVelY.1", "struct multi Vel[1]");
  CheckEqStr(f_multi.ParticlePositionName, "ParticlePositions.1", "struct multi ParticlePos");
  CheckEqStr(f_multi.ParticleTypeName, "PartType.1", "struct multi ParticleType");
  CheckTrue(f_multi.ParticleMassName == NULL, "struct multi ParticleMass NULL");
}

void TestOptionalFieldNormalization() {
  using enzo::init::FieldSchema;
  using enzo::init::GridHydroMHDFieldIndices;
  using enzo::init::NormalizeOptionalFieldIndex;

  // Defaults for all optional slots must be -1 (never 0, which aliases Density).
  GridHydroMHDFieldIndices f;
  CheckEqInt(f.DensNum, -1, "default DensNum");
  CheckEqInt(f.GENum, -1, "default GENum");
  CheckEqInt(f.TENum, -1, "default TENum");
  CheckEqInt(f.Vel1Num, -1, "default Vel1Num");
  CheckEqInt(f.Vel2Num, -1, "default Vel2Num");
  CheckEqInt(f.Vel3Num, -1, "default Vel3Num");
  CheckEqInt(f.B1Num, -1, "default B1Num");
  CheckEqInt(f.B2Num, -1, "default B2Num");
  CheckEqInt(f.B3Num, -1, "default B3Num");
  CheckEqInt(f.PhiNum, -1, "default PhiNum");
  CheckTrue(!f.has_mhd, "default has_mhd false");

  // Simulate 1D hydro without dual energy or MHD: Density=0, TotalEnergy=1, Vel1=2.
  FieldSchema s;
  s.add_hydro(1, false, false);
  int field_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int nfields = 0;
  s.apply_to_fields(field_types, nfields);
  CheckEqInt(nfields, 3, "1D normalization nfields");

  // Legacy IdentifyPhysicalQuantities/IdentifyMHDQuantities leave absent slots at 0.
  f.DensNum = 0;
  f.TENum = 1;
  f.Vel1Num = 2;
  f.GENum = 0;
  f.Vel2Num = 0;
  f.Vel3Num = 0;
  f.B1Num = 0;
  f.B2Num = 0;
  f.B3Num = 0;
  f.PhiNum = 0;

  NormalizeOptionalFieldIndex(f.GENum, field_types, nfields, InternalEnergy);
  NormalizeOptionalFieldIndex(f.TENum, field_types, nfields, TotalEnergy);
  NormalizeOptionalFieldIndex(f.Vel2Num, field_types, nfields, Velocity2);
  NormalizeOptionalFieldIndex(f.Vel3Num, field_types, nfields, Velocity3);
  NormalizeOptionalFieldIndex(f.B1Num, field_types, nfields, Bfield1);
  NormalizeOptionalFieldIndex(f.B2Num, field_types, nfields, Bfield2);
  NormalizeOptionalFieldIndex(f.B3Num, field_types, nfields, Bfield3);
  NormalizeOptionalFieldIndex(f.PhiNum, field_types, nfields, PhiField);

  CheckEqInt(f.DensNum, 0, "DensNum remains 0");
  CheckEqInt(f.TENum, 1, "present TENum remains 1");
  CheckEqInt(f.Vel1Num, 2, "Vel1Num remains 2");
  CheckEqInt(f.GENum, -1, "absent GENum normalized to -1");
  CheckEqInt(f.Vel2Num, -1, "absent Vel2Num normalized to -1");
  CheckEqInt(f.Vel3Num, -1, "absent Vel3Num normalized to -1");
  CheckEqInt(f.B1Num, -1, "absent B1Num normalized to -1");
  CheckEqInt(f.B2Num, -1, "absent B2Num normalized to -1");
  CheckEqInt(f.B3Num, -1, "absent B3Num normalized to -1");
  CheckEqInt(f.PhiNum, -1, "absent PhiNum normalized to -1");

  // Out-of-bounds indices must also normalize to -1.
  int oob_neg = -5;
  int oob_hi = 99;
  NormalizeOptionalFieldIndex(oob_neg, field_types, nfields, TotalEnergy);
  NormalizeOptionalFieldIndex(oob_hi, field_types, nfields, TotalEnergy);
  CheckEqInt(oob_neg, -1, "negative index normalized to -1");
  CheckEqInt(oob_hi, -1, "out-of-range index normalized to -1");

  // Acceleration0..2 must remain 2nd-order interpolatable (not FieldTypeNoInterpolate)
  // while still excluded from density advection (FieldTypeIsDensity == FALSE).
  CheckEqInt(FieldTypeNoInterpolate(Acceleration0), FALSE, "Acceleration0 interpolatable");
  CheckEqInt(FieldTypeNoInterpolate(Acceleration2), FALSE, "Acceleration2 interpolatable");
  CheckEqInt(FieldTypeNoInterpolate(RadPressure0), TRUE, "RadPressure0 no-interpolate");
  CheckEqInt(FieldTypeIsDensity(Acceleration0), FALSE, "Acceleration0 not density");
  CheckEqInt(FieldTypeIsDensity(RadPressure0), FALSE, "RadPressure0 not density");
}

void TestRiemann2DParameters() {
  using enzo::init::Riemann2DParameters;

  Riemann2DParameters p;
  const FLOAT dom_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT dom_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const char *err = nullptr;

  CheckTrue(p.validate(2, Real(1.4), dom_l, dom_r, err), "Riemann2D default valid in 2D");
  CheckTrue(err == nullptr, "Riemann2D default err is null");
  CheckTrue(p.validate(3, Real(1.4), dom_l, dom_r, err), "Riemann2D default valid in 3D");

  // Quadrant indexing convention around (0.5, 0.5).
  CheckEqInt(p.select_quadrant(FLOAT(0.75), FLOAT(0.75)), 0, "Q1 upper-right");
  CheckEqInt(p.select_quadrant(FLOAT(0.5), FLOAT(0.5)), 0, "center maps to Q1");
  CheckEqInt(p.select_quadrant(FLOAT(0.25), FLOAT(0.75)), 1, "Q2 upper-left");
  CheckEqInt(p.select_quadrant(FLOAT(0.25), FLOAT(0.25)), 2, "Q3 lower-left");
  CheckEqInt(p.select_quadrant(FLOAT(0.75), FLOAT(0.25)), 3, "Q4 lower-right");

  // Exact 1D isentropic rarefaction invariants for Gamma = 1.4.
  const Real g = Real(1.4);
  const Real cs[4] = {
      std::sqrt(g * p.pressure[0] / p.density[0]),
      std::sqrt(g * p.pressure[1] / p.density[1]),
      std::sqrt(g * p.pressure[2] / p.density[2]),
      std::sqrt(g * p.pressure[3] / p.density[3]),
  };
  CheckClose(std::pow(p.pressure[1] / p.pressure[0], Real(1.0) / g), p.density[1] / p.density[0],
             Real(1e-4), "isentropic density ratio across Q2|Q1");
  const Real inv_r3_q1 = p.vel_x[0] - Real(2.0) / (g - Real(1.0)) * cs[0];
  const Real inv_r3_q2 = p.vel_x[1] - Real(2.0) / (g - Real(1.0)) * cs[1];
  CheckClose(inv_r3_q2, inv_r3_q1, Real(1e-3), "3-rarefaction Riemann invariant Q2|Q1");
  const Real inv_r1_q2 = p.vel_y[1] + Real(2.0) / (g - Real(1.0)) * cs[1];
  const Real inv_r1_q3 = p.vel_y[2] + Real(2.0) / (g - Real(1.0)) * cs[2];
  CheckClose(inv_r1_q3, inv_r1_q2, Real(1e-3), "1-rarefaction Riemann invariant Q3|Q2");

  // Diagonal reflection symmetry x <-> y, u <-> v.
  CheckClose(p.density[1], p.density[3], Real(0.0), "diagonal density symmetry");
  CheckClose(p.pressure[1], p.pressure[3], Real(0.0), "diagonal pressure symmetry");
  CheckClose(p.vel_x[1], p.vel_y[3], Real(0.0), "diagonal vel_x/vel_y symmetry Q2/Q4");
  CheckClose(p.vel_y[1], p.vel_x[3], Real(0.0), "diagonal vel_y/vel_x symmetry Q2/Q4");
  CheckClose(p.vel_x[2], p.vel_y[2], Real(0.0), "diagonal velocity symmetry Q3");

  // Validation error paths.
  CheckTrue(!p.validate(1, Real(1.4), dom_l, dom_r, err), "rejects 1D");
  CheckTrue(!p.validate(2, Real(1.0), dom_l, dom_r, err), "rejects Gamma == 1.0");
  Riemann2DParameters bad = p;
  bad.center[0] = FLOAT(0.0);
  CheckTrue(!bad.validate(2, Real(1.4), dom_l, dom_r, err), "rejects boundary center");
  bad = p;
  bad.density[2] = Real(0.0);
  CheckTrue(!bad.validate(2, Real(1.4), dom_l, dom_r, err), "rejects zero density");
  bad = p;
  bad.pressure[1] = Real(-0.1);
  CheckTrue(!bad.validate(2, Real(1.4), dom_l, dom_r, err), "rejects negative pressure");
}

}  // namespace

int main() {
  TestHydroOrdersAndOptions();
  TestPhysicsExtensionsAndApply();
  TestGloverAndTransferSchemas();
  TestComputeDefaultMinMassForRefinement();
  TestCosmologyGridFileNameResolution();
  TestOptionalFieldNormalization();
  TestRiemann2DParameters();
  if (g_failures == 0) {
    std::printf("PASS: test_problem_init_helpers\n");
    return 0;
  }
  std::fprintf(stderr, "FAILED: test_problem_init_helpers (%d failures)\n", g_failures);
  return 1;
}
