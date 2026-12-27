/***********************************************************************
/
/  PROBLEM TYPE CLASS
/
/  written by: Matthew Turk, Oliver Hahn
/  date:       July, 2010
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <iostream>
#include <string>
#include "preincludes.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"

#include "ActiveParticle.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif

template class ActiveParticleList<ActiveParticleType>;

/* function prototypes */

ActiveParticleType_info *RegisterActiveParticle_AccretingParticle();
ActiveParticleType_info *RegisterActiveParticle_CenOstriker();
ActiveParticleType_info *RegisterActiveParticle_GalaxyParticle();
ActiveParticleType_info *RegisterActiveParticle_Kravtsov();
ActiveParticleType_info *RegisterActiveParticle_PopIII();
ActiveParticleType_info *RegisterActiveParticle_RadiationParticle();
ActiveParticleType_info *RegisterActiveParticle_Skeleton();
ActiveParticleType_info *RegisterActiveParticle_SmartStar();
ActiveParticleType_info *RegisterActiveParticle_SpringelHernquist();

namespace {
// Registers all nine built-in active particle plugins into the global factory map once per
// process via a static guard. Host-only; must be serialized on first invocation.
void EnsureBuiltinActiveParticlesRegistered() {
  static bool registered = false;
  if (registered)
    return;
  registered = true;
  RegisterActiveParticle_AccretingParticle();
  RegisterActiveParticle_CenOstriker();
  RegisterActiveParticle_GalaxyParticle();
  RegisterActiveParticle_Kravtsov();
  RegisterActiveParticle_PopIII();
  RegisterActiveParticle_RadiationParticle();
  RegisterActiveParticle_Skeleton();
  RegisterActiveParticle_SmartStar();
  RegisterActiveParticle_SpringelHernquist();
}
}  // namespace

ActiveParticleMap &get_active_particle_types() {
  static ActiveParticleMap active_particle_type_map;
  return active_particle_type_map;
}

// Looks up a named active particle plugin (registering built-ins if needed), runs its
// parameter initializer, appends it to EnabledActiveParticles, and assigns its process-local
// 0-based runtime ID. Aborts via ENZO_FAIL on unknown names. Host-only.
void EnableActiveParticleType(char *active_particle_type_name) {
  EnsureBuiltinActiveParticlesRegistered();
  std::string dummy = std::string(active_particle_type_name);
  ActiveParticleType_info *my_type = get_active_particle_types()[dummy];
  if (my_type == NULL) {
    ENZO_FAIL("Unknown ParticleType");
  }

  // retrieves active particle specific parameters
  my_type->InitializeParticleType();

  EnabledActiveParticles[EnabledActiveParticlesCount++] = my_type;
  my_type->Enable();
  /* Note that this ID is only unique for each individual instantiation of
       Enzo.  The next time you start it, these numbers might be different.
       This is why they aren't output to a file!
    */
  assert(my_type->GetEnabledParticleID() == EnabledActiveParticlesCount - 1);
  return;
}

// Reads an HDF5 dataset `name` (rank `ndims`, extents `dims`, HDF5 type `data_type`) under
// `group` into caller-allocated host buffer `read_to` using H5P_DEFAULT. Returns SUCCESS or
// aborts via ENZO_FAIL / ENZO_VFAIL on any HDF5 error. Host-only.
int ActiveParticleType::ReadDataset(int ndims, hsize_t *dims, const char *name, hid_t group,
                                    hid_t data_type, void *read_to) {
  hid_t file_dsp_id;
  hid_t dset_id;
  herr_t h5_error = -1;
  herr_t h5_status;
  /* get data into temporary array */

  file_dsp_id = H5Screate_simple((std::int32_t)ndims, dims, NULL);
  if (file_dsp_id == h5_error) {
    ENZO_FAIL("Error creating file dataspace");
  }

  dset_id = H5Dopen(group, name);
  if (dset_id == h5_error)
    ENZO_VFAIL("Error opening {}", name)

  h5_status = H5Dread(dset_id, data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)read_to);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error reading {}", name)

  h5_status = H5Sclose(file_dsp_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing dataspace {}", name)

  h5_status = H5Dclose(dset_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing {}", name)

  return SUCCESS;
}

// Creates and writes an HDF5 dataset `name` (rank `ndims`, extents `dims`, HDF5 type
// `data_type`) under `group` from host buffer `data` using H5P_DEFAULT. Returns SUCCESS or
// aborts via ENZO_VFAIL on any HDF5 error. Host-only.
int ActiveParticleType::WriteDataset(int ndims, hsize_t *dims, const char *name, hid_t group,
                                     hid_t data_type, void *data) {
  hid_t file_dsp_id;
  hid_t dset_id;
  hid_t h5_status;
  herr_t h5_error = -1;

  file_dsp_id = H5Screate_simple((std::int32_t)ndims, dims, NULL);
  if (file_dsp_id == h5_error)
    ENZO_VFAIL("Error creating dataspace for {}", name)

  dset_id = H5Dcreate(group, name, data_type, file_dsp_id, H5P_DEFAULT);
  if (dset_id == h5_error)
    ENZO_VFAIL("Error creating dataset {}", name)

  h5_status = H5Dwrite(dset_id, data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)data);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error writing dataset {}", name)

  h5_status = H5Sclose(file_dsp_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing dataspace {}", name)

  h5_status = H5Dclose(dset_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing dataset {}", name)

  return SUCCESS;
}

// Purpose: Populate the per-grid ActiveParticleFormationData bundle (field indices, unit
// conversion factors, and scratch-backed derived fields) consumed by active-particle formation
// and feedback hooks; derived from the legacy grid::StarParticleHandler setup.
//
// Physics & invariants: Temperature and CoolingTime are computed while TotalEnergy still
// includes magnetic energy. On non-ZEUS active MHD grids, specific magnetic energy
// B^2 / (8*pi*rho) (code units, via enzo::eos::magnetic_specific) is then stripped from
// TotalEnergy and flagged via data.MagneticEnergyStripped so density drains preserve
// volumetric 0.5*B^2; DestroyData restores it using post-update density. Color/metal fields
// are converted to mass fractions for the duration of the formation/feedback call.
//
// Algorithm steps:
//   Step 1: Build physics/units context and populate field indices and unit conversions.
//   Step 2: Evaluate cosmological redshift zred at _grid->Time (a = 1 if non-comoving).
//   Step 3: Compute optional Temperature and CoolingTime scratch fields before MHD stripping.
//   Step 4: Strip specific magnetic energy from TotalEnergy on non-ZEUS active MHD grids.
//   Step 5: Fill optional DarkMatterDensity and convert color fields to mass fractions.
//   Step 6: Build optional H2Fraction, CoolingRate (GadgetCoolingRate), and TotalMetals views.
//   Step 7: Cap MaxNumberOfNewParticles to the total grid cell count.
//
// Residency: Host-only. Derived arrays are allocated from caller-owned `scratch` and must
// not outlive that ScratchScope.
void ActiveParticleType::ConstructData(grid *_grid, ActiveParticleFormationDataFlags &flags,
                                       ActiveParticleFormationData &data,
                                       enzo::ScratchScope &scratch) {
  // Step 1: Build physics/units context and populate field indices and unit conversions.

  int i, j, k, index;
  int H2INum = 0, H2IINum = 0;

  _grid->DebugCheck("StarParticleHandler");

  enzo::ctx::PhysicsContextOptions ctx_opts;
  ctx_opts.include_hydro = true;
  ctx_opts.include_mhd = true;
  ctx_opts.include_colours = true;
  ctx_opts.include_units = true;
  const auto ctx = _grid->BuildPhysicsContext(ctx_opts);

  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int GENum = ctx.hydro.GE;
  const int TENum = ctx.hydro.TE;
  const int Vel1Num = ctx.hydro.Vel1;
  const int Vel2Num = ctx.hydro.Vel2;
  const int Vel3Num = ctx.hydro.Vel3;
  const int B1Num = ctx.mhd.B1;
  const int B2Num = ctx.mhd.B2;
  const int B3Num = ctx.mhd.B3;

  data.CellSize = _grid->CellWidth[0][0];

  /* Find GravPotential Number */
  if (ComputePotential) {
    if (_grid->IdentifyPotentialField(data.GravPotentialNum) == FAIL) {
      ENZO_FAIL("Error in IdentifyPotentialField.");
    }
  }

  /* Set the units. */

  data.DensityUnits = ctx.units.DensityUnits;
  data.LengthUnits = ctx.units.LengthUnits;
  data.TemperatureUnits = ctx.units.TemperatureUnits;
  data.TimeUnits = ctx.units.TimeUnits;
  data.VelocityUnits = ctx.units.VelocityUnits;
  data.MassUnits = data.DensityUnits * enzo::pow(data.LengthUnits, 3);

  if (MultiSpecies > 1) {
    H2INum = FindField(H2IDensity, _grid->FieldType, _grid->NumberOfBaryonFields);
    H2IINum = FindField(H2IIDensity, _grid->FieldType, _grid->NumberOfBaryonFields);
  }

  /* Find metallicity field and set flag. */

  const int SNColourNum = ctx.colours.SNColour;
  const int MetalNum = ctx.colours.Metal;
  const int MetalIaNum = ctx.colours.MetalIa;

  /* Now we fill in the *Num attributes of data */
  data.DensNum = DensNum;
  data.Vel1Num = Vel1Num;
  data.Vel2Num = Vel2Num;
  data.Vel3Num = Vel3Num;
  data.TENum = TENum;
  data.GENum = GENum;
  data.ColourNum = SNColourNum;
  data.MetalNum = MetalNum;
  data.MetalIaNum = MetalIaNum;

  // Step 2: Compute cosmological redshift zred at _grid->Time (a = 1 if non-comoving).

  Real zred;
  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(_grid->Time, &a, &dadt);
  zred = 1.0 * (1.0 + InitialRedshift) / a - 1.0;

  // Step 3: Compute optional Temperature and CoolingTime before MHD energy stripping.
  if (flags.Temperature) {
    /* Compute the temperature field before stripping MHD magnetic energy. */

    Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
    _grid->ComputeTemperatureField(temperature);
    data.Temperature = temperature;
  }

  if (flags.CoolingTime) {
    /* Compute the cooling time before stripping MHD magnetic energy. */

    data.CoolingTime = scratch.alloc<Real>(static_cast<std::size_t>(size));
    _grid->ComputeCoolingTime(data.CoolingTime);
  }

  // Step 4: Strip specific magnetic energy so mass drains preserve volumetric 0.5*B^2;
  // DestroyData restores it using post-update density.
  const bool is_mhd = (!enzo::eos::is_zeus_hydro()) && enzo::eos::is_mhd_active();
  if (is_mhd) {
    for (int n = 0; n < size; n++) {
      _grid->BaryonField[TENum][n] -= enzo::eos::magnetic_specific(
          _grid->BaryonField[DensNum][n], _grid->BaryonField[B1Num][n],
          _grid->BaryonField[B2Num][n], _grid->BaryonField[B3Num][n], true);
    }
    data.MagneticEnergyStripped = true;
  }

  // Step 5: Populate optional DarkMatterDensity and convert color fields to mass fractions.
  if (flags.DarkMatterDensity) {
    Real *dmfield = scratch.alloc<Real>(static_cast<std::size_t>(size));
    _grid->CopyDarkMatterFieldForSubgrid(data.level, dmfield);
    data.DarkMatterDensity = dmfield;
  }

  _grid->ConvertColorFieldsToFractions();

  // Step 6: Build optional H2Fraction, CoolingRate, and TotalMetals derived views.

  Real *h2field = NULL;
  if (flags.H2Fraction) {
    h2field = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
    if (MultiSpecies > 1) {
      for (k = _grid->GridStartIndex[2]; k <= _grid->GridEndIndex[2]; k++)
        for (j = _grid->GridStartIndex[1]; j <= _grid->GridEndIndex[1]; j++) {
          index = (k * _grid->GridDimension[1] + j) * _grid->GridDimension[0] +
                  _grid->GridStartIndex[0];
          for (i = _grid->GridStartIndex[0]; i <= _grid->GridEndIndex[0]; i++, index++)
            h2field[index] = _grid->BaryonField[H2INum][index] + _grid->BaryonField[H2IINum][index];
        }
    }
    data.H2Fraction = h2field;
  }

  if (flags.CoolingRate) {
    /* Compute the cooling rate. */

    data.CoolingRate = scratch.alloc<Real>(static_cast<std::size_t>(size));
    Real cgsdensity;
    Real *electronguessptr;
    Real electronguess = 0.01;
    electronguessptr = &electronguess;
    for (i = 0; i < size; i++) {
      cgsdensity = data.DensityUnits * _grid->BaryonField[DensNum][i];
      data.CoolingRate[i] =
          _grid->GadgetCoolingRate(log10(data.Temperature[i]), cgsdensity, electronguessptr, zred);
    }

  }  // ENDIF CoolingRate

  /* If both metal fields exist, make a total metal field */

  if (flags.MetalField) {
    Real *MetalPointer = NULL;
    Real *TotalMetals = NULL;

    if (MetalNum != -1 && SNColourNum != -1) {
      TotalMetals = scratch.alloc<Real>(static_cast<std::size_t>(size));
      for (i = 0; i < size; i++)
        TotalMetals[i] = _grid->BaryonField[MetalNum][i] + _grid->BaryonField[SNColourNum][i];
      MetalPointer = TotalMetals;
    }  // ENDIF both metal types
    else {
      if (MetalNum != -1)
        MetalPointer = _grid->BaryonField[MetalNum];
      else if (SNColourNum != -1)
        MetalPointer = _grid->BaryonField[SNColourNum];
    }  // ENDELSE both metal types
    data.TotalMetals = MetalPointer;
  }

  //printf("Star type \n");

  // Step 7: Cap candidate new particle slots to the total cell count.
  data.MaxNumberOfNewParticles = size;

  return;
}

// Tears down ActiveParticleFormationData created by ConstructData: nulls scratch-backed
// pointers (owned by caller's ScratchScope), restores specific magnetic energy into
// TotalEnergy using post-update density on non-ZEUS active MHD grids, converts color fields
// back from mass fractions to densities, and clears NewParticles. Host-only.
void ActiveParticleType::DestroyData(grid *_grid, ActiveParticleFormationData &data) {
  /* Derived arrays in data are backed by the caller's enzo::ScratchScope. */
  data.DarkMatterDensity = NULL;
  data.H2Fraction = NULL;
  data.CoolingTime = NULL;
  data.CoolingRate = NULL;
  data.Temperature = NULL;
  data.TotalMetals = NULL;

  /* Restore magnetic energy to total energy using post-update density. */
  const bool is_mhd = (!enzo::eos::is_zeus_hydro()) && enzo::eos::is_mhd_active();
  if (is_mhd) {
    int B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0;
    if (_grid->IdentifyMHDQuantities(B1Num, B2Num, B3Num, PhiNum) == FAIL) {
      ENZO_FAIL("Error in IdentifyMHDQuantities.");
    }
    const int size = _grid->GetGridSize();
    for (int n = 0; n < size; n++) {
      _grid->BaryonField[data.TENum][n] += enzo::eos::magnetic_specific(
          _grid->BaryonField[data.DensNum][n], _grid->BaryonField[B1Num][n],
          _grid->BaryonField[B2Num][n], _grid->BaryonField[B3Num][n], true);
    }
    data.MagneticEnergyStripped = false;
  }

  /* We convert back from Fractions to Values */
  _grid->ConvertColorFieldsFromFractions();

  data.NewParticles.clear();

  /* We don't need to reset anything else. */
}

// Appends the 14 base active-particle attribute handlers (code-unit pos/vel, Mass, BirthTime,
// DynamicalTime, Metallicity, Identifier, level, GridID, WillDelete) to `handlers` for HDF5
// I/O and MPI buffer serialization. Subclasses call this before appending custom attributes.
void ActiveParticleType::SetupBaseParticleAttributes(
    std::vector<ParticleAttributeHandler *> &handlers) {
  typedef ActiveParticleType ap;

  /* Can be handled manually */

  handlers.push_back(new ArrayHandler<ap, FLOAT, 3, &ap::pos>("particle_position_x", 0));
  handlers.push_back(new ArrayHandler<ap, FLOAT, 3, &ap::pos>("particle_position_y", 1));
  handlers.push_back(new ArrayHandler<ap, FLOAT, 3, &ap::pos>("particle_position_z", 2));

  handlers.push_back(new ArrayHandler<ap, Real, 3, &ap::vel>("particle_velocity_x", 0));
  handlers.push_back(new ArrayHandler<ap, Real, 3, &ap::vel>("particle_velocity_y", 1));
  handlers.push_back(new ArrayHandler<ap, Real, 3, &ap::vel>("particle_velocity_z", 2));

  handlers.push_back(new Handler<ap, double, &ap::Mass>("particle_mass"));
  handlers.push_back(new Handler<ap, Real, &ap::BirthTime>("creation_time"));
  handlers.push_back(new Handler<ap, Real, &ap::DynamicalTime>("dynamical_time"));
  handlers.push_back(new Handler<ap, Real, &ap::Metallicity>("metallicity"));
  handlers.push_back(new Handler<ap, PINT, &ap::Identifier>("identifier"));
  handlers.push_back(new Handler<ap, int, &ap::level>("level"));
  handlers.push_back(new Handler<ap, int, &ap::GridID>("GridID"));
  handlers.push_back(new Handler<ap, int, &ap::WillDelete>("WillDelete"));
}

// Inserts CellFlaggingMethod 4 (particle-mass refinement) into the first INT_UNDEFINED slot
// when neither method 4 nor method 8 is already enabled. Host-only, invoked during plugin init.
void ActiveParticleType::EnableParticleMassRefinement(void) {
  bool turn_on = true;
  for (int method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 8 || CellFlaggingMethod[method] == 4) {
      turn_on = false;
      break;
    }
  }
  if (turn_on) {
    int method = 0;
    while (method < MAX_FLAGGING_METHODS && CellFlaggingMethod[method] != INT_UNDEFINED) {
      method++;
    }
    if (method < MAX_FLAGGING_METHODS) {
      CellFlaggingMethod[method] = 4;
    }
  }
}

FLOAT ActiveParticleType::FinestLevelCellWidth(const TopGridData *MetaData) {
  return FinestLevelCellWidth(MetaData->TopGridDims);
}

FLOAT ActiveParticleType::FinestLevelCellWidth(const int TopGridDims[]) {
  return (DomainRightEdge[0] - DomainLeftEdge[0]) /
         (TopGridDims[0] *
          enzo::pow(static_cast<FLOAT>(RefineBy), static_cast<FLOAT>(MaximumRefinementLevel)));
}

// Copies legacy grid particle fields (Mass, pos, vel, and ParticleAttribute[0..2] as
// BirthTime, DynamicalTime, Metallicity) from `_grid` at `particle_index` into this active
// particle, tagging level, GridID, CurrentGrid, and enabled type. Host-only.
void ActiveParticleType::PopulateFromGridParticle(grid *_grid, ActiveParticleFormationData &data,
                                                  int particle_index) {
  this->level = data.level;
  this->GridID = data.GridID;
  this->CurrentGrid = _grid;
  this->Mass = _grid->ParticleMass[particle_index];
  this->type = this->GetEnabledParticleID();
  this->BirthTime = _grid->GetParticleAttributeAt(0, particle_index);
  this->DynamicalTime = _grid->GetParticleAttributeAt(1, particle_index);
  this->Metallicity = _grid->GetParticleAttributeAt(2, particle_index);
  this->pos[0] = _grid->ParticlePosition[0][particle_index];
  this->pos[1] = _grid->ParticlePosition[1][particle_index];
  this->pos[2] = _grid->ParticlePosition[2][particle_index];
  this->vel[0] = _grid->ParticleVelocity[0][particle_index];
  this->vel[1] = _grid->ParticleVelocity[1][particle_index];
  this->vel[2] = _grid->ParticleVelocity[2][particle_index];
}

// Writes this rank ID, Identifier, code-unit position/velocity, and Mass to std::cout on a
// single diagnostic line. Host-only.
void ActiveParticleType::OutputPositionInformation() {
  std::cout << "P: " << MyProcessorNumber << " ";
  std::cout << "API: " << this->ReturnID() << ": ";
  std::cout << this->pos[0] << " ";
  std::cout << this->pos[1] << " ";
  std::cout << this->pos[2] << " ";
  std::cout << "V: ";
  std::cout << this->vel[0] << " ";
  std::cout << this->vel[1] << " ";
  std::cout << this->vel[2] << " ";
  std::cout << "M: ";
  std::cout << this->Mass;
  std::cout << std::endl;
}

// Subtracts `mass_density_drained` (code density) from `cell_index` on `_grid`, clamping the
// result to >= 0. If `MagneticEnergyStripped` is false on a non-ZEUS active MHD grid with
// positive pre- and post-drain density, shifts specific TotalEnergy so volumetric 0.5*B^2 is
// preserved at fixed B. Host-only.
void ActiveParticleType::DrainMassFromCell(grid *_grid, ActiveParticleFormationData &data,
                                           int cell_index, Real mass_density_drained) {
  if (_grid == NULL || data.DensNum < 0 || mass_density_drained <= Real(0.0))
    return;
  const Real old_rho = _grid->BaryonField[data.DensNum][cell_index];
  const Real new_rho = enzo::max(old_rho - mass_density_drained, Real(0.0));
  if (!data.MagneticEnergyStripped && data.TENum >= 0 && !enzo::eos::is_zeus_hydro() &&
      enzo::eos::is_mhd_active() && old_rho > Real(0.0) && new_rho > Real(0.0)) {
    int B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0;
    if (_grid->IdentifyMHDQuantities(B1Num, B2Num, B3Num, PhiNum) == FAIL) {
      ENZO_FAIL("Error in IdentifyMHDQuantities.");
    }
    const Real b1 = _grid->BaryonField[B1Num][cell_index];
    const Real b2 = _grid->BaryonField[B2Num][cell_index];
    const Real b3 = _grid->BaryonField[B3Num][cell_index];
    _grid->BaryonField[data.TENum][cell_index] +=
        enzo::eos::magnetic_specific(new_rho, b1, b2, b3, true) -
        enzo::eos::magnetic_specific(old_rho, b1, b2, b3, true);
  }
  _grid->BaryonField[data.DensNum][cell_index] = new_rho;
}

void DrainActiveParticleMassFromCell(grid *_grid, ActiveParticleFormationData &data, int cell_index,
                                     Real mass_density_drained) {
  ActiveParticleType::DrainMassFromCell(_grid, data, cell_index, mass_density_drained);
}

int ActiveParticleType_info::TotalEnabledParticleCount = 0;

#ifdef TRANSFER
namespace ActiveParticleHelpers {

void InsertGlobalRadiationSource(RadiationSourceEntry *source) {
  if (GlobalRadiationSources->NextSource != NULL) {
    GlobalRadiationSources->NextSource->PreviousSource = source;
  }
  GlobalRadiationSources->NextSource = source;
}

}  // namespace ActiveParticleHelpers
#endif
