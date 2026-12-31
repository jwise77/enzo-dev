#ifndef ENZO_COSMOLOGY_SIMULATION_HELPERS_H_
#define ENZO_COSMOLOGY_SIMULATION_HELPERS_H_

#include <stdio.h>

#include "macros_and_parameters.h"
#include "typedefs.h"

#ifndef ENZO_PROBLEM_INIT_PURE_ONLY
class grid;
struct HierarchyEntry;
struct TopGridData;
int InitializeMustRefineParticlesFlaggingList();
#endif

namespace enzo {
namespace cosmo_init {

static constexpr int kMaxCosmologyInitialGrids = 10;

// Pure-core filename resolver for single-grid vs multi-grid cosmology ICs.
// When multi_grid_suffix is true and base_name is non-NULL, formats "<base_name>.<gridnum>"
// into stack buffer buf and returns buf; otherwise returns base_name unchanged.
inline char *ResolveCosmologyGridFileName(char *base_name, int gridnum, bool multi_grid_suffix,
                                          char (&buf)[MAX_LINE_LENGTH]) {
  if (base_name == NULL) {
    return NULL;
  }
  if (!multi_grid_suffix) {
    return base_name;
  }
  enzo::format_to_buf(buf, MAX_LINE_LENGTH, "{}.{}", base_name, gridnum);
  return buf;
}

// Const-qualified overload of ResolveCosmologyGridFileName; returns base_name unchanged or
// formats "<base_name>.<gridnum>" into stack buffer buf when multi_grid_suffix is true.
inline const char *ResolveCosmologyGridFileName(const char *base_name, int gridnum,
                                                bool multi_grid_suffix,
                                                char (&buf)[MAX_LINE_LENGTH]) {
  if (base_name == NULL) {
    return NULL;
  }
  if (!multi_grid_suffix) {
    return base_name;
  }
  enzo::format_to_buf(buf, MAX_LINE_LENGTH, "{}.{}", base_name, gridnum);
  return buf;
}

// Stack-backed resolved IC filenames for one initial grid (zero heap allocations/leaks).
struct CosmologyGridFileNames {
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

  char density_buf[MAX_LINE_LENGTH] = {};
  char total_energy_buf[MAX_LINE_LENGTH] = {};
  char gas_energy_buf[MAX_LINE_LENGTH] = {};
  char velocity_buf[MAX_DIMENSION][MAX_LINE_LENGTH] = {};
  char particle_pos_buf[MAX_LINE_LENGTH] = {};
  char particle_vel_buf[MAX_LINE_LENGTH] = {};
  char particle_disp_buf[MAX_LINE_LENGTH] = {};
  char particle_mass_buf[MAX_LINE_LENGTH] = {};
  char particle_type_buf[MAX_LINE_LENGTH] = {};
  char particle_pos_comp_buf[MAX_DIMENSION][MAX_LINE_LENGTH] = {};
  char particle_vel_comp_buf[MAX_DIMENSION][MAX_LINE_LENGTH] = {};
  char particle_disp_comp_buf[MAX_DIMENSION][MAX_LINE_LENGTH] = {};

  // Resolve all baryon and particle IC filenames from cfg into this struct's stack buffers for
  // grid index gridnum (appending ".<gridnum>" when multi_grid_suffix is true). Populates
  // vector component arrays for dim < rank and clears unused dimensions to NULL; zero heap
  // allocations.
  template <typename ConfigT>
  void resolve(const ConfigT &cfg, int gridnum, bool multi_grid_suffix, int rank) {
    DensityName =
        ResolveCosmologyGridFileName(cfg.DensityName, gridnum, multi_grid_suffix, density_buf);
    TotalEnergyName = ResolveCosmologyGridFileName(cfg.TotalEnergyName, gridnum, multi_grid_suffix,
                                                   total_energy_buf);
    GasEnergyName =
        ResolveCosmologyGridFileName(cfg.GasEnergyName, gridnum, multi_grid_suffix, gas_energy_buf);
    ParticlePositionName = ResolveCosmologyGridFileName(cfg.ParticlePositionName, gridnum,
                                                        multi_grid_suffix, particle_pos_buf);
    ParticleVelocityName = ResolveCosmologyGridFileName(cfg.ParticleVelocityName, gridnum,
                                                        multi_grid_suffix, particle_vel_buf);
    ParticleDisplacementName = ResolveCosmologyGridFileName(cfg.ParticleDisplacementName, gridnum,
                                                            multi_grid_suffix, particle_disp_buf);
    ParticleMassName = ResolveCosmologyGridFileName(cfg.ParticleMassName, gridnum,
                                                    multi_grid_suffix, particle_mass_buf);
    ParticleTypeName = ResolveCosmologyGridFileName(cfg.ParticleTypeName, gridnum,
                                                    multi_grid_suffix, particle_type_buf);
    for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
      if (dim < rank) {
        VelocityNames[dim] = ResolveCosmologyGridFileName(cfg.VelocityNames[dim], gridnum,
                                                          multi_grid_suffix, velocity_buf[dim]);
        ParticlePositionNames[dim] = ResolveCosmologyGridFileName(
            cfg.ParticlePositionNames[dim], gridnum, multi_grid_suffix, particle_pos_comp_buf[dim]);
        ParticleVelocityNames[dim] = ResolveCosmologyGridFileName(
            cfg.ParticleVelocityNames[dim], gridnum, multi_grid_suffix, particle_vel_comp_buf[dim]);
        ParticleDisplacementNames[dim] =
            ResolveCosmologyGridFileName(cfg.ParticleDisplacementNames[dim], gridnum,
                                         multi_grid_suffix, particle_disp_comp_buf[dim]);
      } else {
        VelocityNames[dim] = NULL;
        ParticlePositionNames[dim] = NULL;
        ParticleVelocityNames[dim] = NULL;
        ParticleDisplacementNames[dim] = NULL;
      }
    }
  }
};

#ifndef ENZO_PROBLEM_INIT_PURE_ONLY

struct CosmologySimulationConfig {
  Real OmegaBaryonNow = 1.0;
  Real OmegaCDMNow = 0.0;
  Real InitialTemperature = FLOAT_UNDEFINED;

  char *DensityName = NULL;
  char *TotalEnergyName = NULL;
  char *GasEnergyName = NULL;
  char *ParticlePositionName = NULL;
  char *ParticleVelocityName = NULL;
  char *ParticleDisplacementName = NULL;
  char *ParticleMassName = NULL;
  char *ParticleTypeName = NULL;
  char *VelocityNames[MAX_DIMENSION] = {NULL, NULL, NULL};
  char *ParticleVelocityNames[MAX_DIMENSION] = {NULL, NULL, NULL};
  char *ParticlePositionNames[MAX_DIMENSION] = {NULL, NULL, NULL};
  char *ParticleDisplacementNames[MAX_DIMENSION] = {NULL, NULL, NULL};

  int SubgridsAreStatic = TRUE;

  Real InitialFractionHII = 1.2e-5;
  Real InitialFractionHeII = 1.0e-14;
  Real InitialFractionHeIII = 1.0e-17;
  Real InitialFractionHM = 2.0e-9;
  Real InitialFractionH2I = 2.0e-20;
  Real InitialFractionH2II = 3.0e-14;
  Real InitialFractionMetal = 1.0e-10;
  Real InitialFractionMetalIa = 1.0e-12;
  int UseMetallicityField = FALSE;

  int ManuallySetParticleMassRatio = FALSE;
  Real ManualParticleMassRatio = 1.0;

  int CalculatePositions = FALSE;

  Real InitialUniformBField[MAX_DIMENSION] = {0.0, 0.0, 0.0};

#ifdef TRANSFER
  Real RadHydroInitialRadiationEnergy = 1.0e-32;
#endif

  int GridDimension[kMaxCosmologyInitialGrids][MAX_DIMENSION] = {};
  int GridLevel[kMaxCosmologyInitialGrids] = {};
  FLOAT GridLeftEdge[kMaxCosmologyInitialGrids][MAX_DIMENSION] = {};
  FLOAT GridRightEdge[kMaxCosmologyInitialGrids][MAX_DIMENSION] = {};

  int TempMaskStaticRegions[MAX_STATIC_REGIONS] = {};
  int NumTempMaskStaticRegions = 0;
};

int CosmologySimulationInitializeImpl(bool is_nested, CosmologySimulationConfig &cfg, FILE *fptr,
                                      FILE *Outfptr, HierarchyEntry &TopGrid,
                                      TopGridData &MetaData);

int CosmologySimulationReInitializeImpl(bool is_nested, CosmologySimulationConfig &cfg,
                                        HierarchyEntry *TopGrid, TopGridData &MetaData);

void RecursivelySetCosmologyParticleCount(HierarchyEntry *GridPoint, PINT *Count,
                                          bool broadcast_count);

#endif  // ENZO_PROBLEM_INIT_PURE_ONLY

}  // namespace cosmo_init
}  // namespace enzo

#endif  // ENZO_COSMOLOGY_SIMULATION_HELPERS_H_
