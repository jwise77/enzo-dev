/***********************************************************************
/
/  CALL LIBYT AT FIXED TIMESTEPS
/
/  written by: Matthew Turk
/  date:       October, 2022
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#ifdef USE_LIBYT
#include "libyt.h"
#endif

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <string>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "TopGridData.h"

#ifdef USE_LIBYT

int ExposeHierarchyToLibyt(TopGridData *MetaData, HierarchyEntry *Grid, int &GridID,
                           int &LocalGridID, FLOAT WriteTime, int ParentID, int level,
                           yt_grid *GridInfoArray);
void ExposeGridHierarchy(int NumberOfGrids);
void ExportParameterFile(TopGridData *MetaData, FLOAT CurrentTime, FLOAT OldTime, Real dtFixed);

// Map Enzo/HDF5 in-memory `hid_t` primitive type IDs to libyt `yt_dtype` enums.
static yt_dtype MapHDF5TypeToYTType(hid_t hdf5type) {
  if (hdf5type == enzo::hdf5_mem_type<int>()) {
    return enzo::libyt_type<int>();
  } else if (hdf5type == enzo::hdf5_mem_type<PINT>()) {
    return enzo::libyt_type<PINT>();
  } else if (hdf5type == enzo::hdf5_mem_type<Real>()) {
    return enzo::libyt_type<Real>();
  } else if (hdf5type == enzo::hdf5_mem_type<double>()) {
    return YT_DOUBLE;
  } else if (hdf5type == enzo::hdf5_mem_type<Coord>()) {
    return enzo::libyt_type<Coord>();
  } else {
    return YT_DTYPE_UNKNOWN;
  }
}

#endif

// Purpose: Expose Enzo's current AMR hierarchy, simulation metadata, baryon
// fields, and DarkMatter/active-particle arrays to the `libyt` in-situ Python
// analysis library at fixed timesteps (`USE_LIBYT`).
//
// Schema & Units: Exports domain bounds (`Coord`), code-to-CGS conversions
// (`length_unit`, `mass_unit`, `time_unit`, `velocity_unit`, `magnetic_unit`),
// cosmological parameters, baryon field metadata (`DataLabel` plus derived
// `Temperature` and `Cooling_Time`), and 1-indexed grid hierarchy entries.
//
// Steps:
//   1. Count global/local grids and fetch current time, timestep, and CGS units.
//   2. Populate `yt_param_yt` metadata, cosmology, units, and particle schemas.
//   3. Register DarkMatter and active-particle attribute descriptors.
//   4. Register baryon fields, derived fields, and code-specific parameters.
//   5. Expose AMR grid hierarchy (`ExposeHierarchyToLibyt`) and `yt_commit()`.
//   6. Run optional interactive/Jupyter modes, free libyt buffers, and barrier.
//
// MPI & Lifetime Invariants: Collective across all MPI ranks (`CommunicationBarrier`
// at exit); attribute name strings must remain alive until `yt_free()`.
int CallInSitulibyt(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                    int from_topgrid) {
#ifndef USE_LIBYT
  return SUCCESS;
#else

  yt_param_yt *params = (yt_param_yt *)param_yt;
  int i, j;

  /*
    NumberOfPythonCalls++;
    if (from_topgrid) {
      NumberOfPythonTopGridCalls++;
      if (!(PythonTopGridSkip) ||
	  (NumberOfPythonTopGridCalls % PythonTopGridSkip) != 0) return SUCCESS;
    }
    else {
      if (LevelArray[level+1] != NULL) return SUCCESS;
      NumberOfPythonSubcycleCalls++;
      if (!(PythonSubcycleSkip) ||
	  (NumberOfPythonSubcycleCalls % PythonSubcycleSkip) != 0) return SUCCESS;
    }
*/

  FLOAT CurrentTime, OldTime;
  Real dtFixed;
  int num_grids, num_local_grids, start_index;
  num_grids = num_local_grids = 0;
  start_index = 1;

  // Step 1: Count global and local grids across all levels and query time/CGS units.
  LevelHierarchyEntry *Temp2 = LevelArray[0];
  for (int lc = 0; LevelArray[lc] != NULL; lc++) {
    Temp2 = LevelArray[lc];
    while (Temp2 != NULL) {
      num_grids++;
      if (Temp2->GridData->ReturnProcessorNumber() == MyProcessorNumber)
        num_local_grids++;
      Temp2 = Temp2->NextGridThisLevel;
    }
  }

  Temp2 = LevelArray[0];
  while (Temp2->NextGridThisLevel != NULL)
    Temp2 = Temp2->NextGridThisLevel; /* ugh: find last in linked list */
  CurrentTime = LevelArray[level]->GridData->ReturnTime();
  OldTime = LevelArray[level]->GridData->ReturnOldTime();
  dtFixed = LevelArray[level]->GridData->ReturnTimeStep();
  /*
    if (ExposeDataHierarchy(MetaData, Temp2->GridHierarchyEntry, start_index,
                CurrentTime, 1, 0, 0) == FAIL) {
        fprintf(stderr, "Error in ExposeDataHierarchy\n");
        return FAIL;
    }
    */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, CurrentTime);

  // Step 2: Populate `yt_param_yt` domain, cosmology, CGS units, and particle schemas.
  params->frontend = "enzo";
  params->fig_basename = libyt_fig_basename;
  params->domain_left_edge[0] = (double)DomainLeftEdge[0];
  params->domain_left_edge[1] = (double)DomainLeftEdge[1];
  params->domain_left_edge[2] = (double)DomainLeftEdge[2];
  params->domain_right_edge[0] = (double)DomainRightEdge[0];
  params->domain_right_edge[1] = (double)DomainRightEdge[1];
  params->domain_right_edge[2] = (double)DomainRightEdge[2];

  params->current_time = CurrentTime;

  if (ComovingCoordinates) {
    FLOAT a, dadt, FinalRedshift, CurrentRedshift;
    CosmologyComputeExpansionFactor(MetaData->StopTime, &a, &dadt);

    FinalRedshift = (1 + InitialRedshift) / a - 1;

    /* Compute the current redshift (for information only). */

    CosmologyComputeExpansionFactor(CurrentTime, &a, &dadt);
    CurrentRedshift = (1 + InitialRedshift) / a - 1;

    params->cosmological_simulation = 1;
    params->current_redshift = CurrentRedshift;
    params->omega_lambda = OmegaLambdaNow;
    params->omega_matter = OmegaMatterNow;
    params->hubble_constant = HubbleConstantNow;

    /* We will need to add a bunch of additional parameters later. */

  } else {
    params->cosmological_simulation = 0;
  }

  params->length_unit = LengthUnits;
  params->mass_unit = DensityUnits * LengthUnits * LengthUnits * LengthUnits; /* this right? */
  params->time_unit = TimeUnits;
  params->velocity_unit = VelocityUnits;
  params->magnetic_unit =
      sqrt(4.0 * 3.141592653589793238462643383279502884L * DensityUnits) * VelocityUnits;
  params->periodicity[0] = (MetaData->LeftFaceBoundaryCondition[0] == periodic);
  params->periodicity[1] = (MetaData->LeftFaceBoundaryCondition[1] == periodic);
  params->periodicity[2] = (MetaData->LeftFaceBoundaryCondition[2] == periodic);
  params->dimensionality = MetaData->TopGridRank;
  params->domain_dimensions[0] = MetaData->TopGridDims[0];
  params->domain_dimensions[1] = MetaData->TopGridDims[1];
  params->domain_dimensions[2] = MetaData->TopGridDims[2];
  for (int d = 2; d > params->dimensionality - 1; d--) {
    params->domain_dimensions[d] = 1;
  }

  params->refine_by = RefineBy;
  params->index_offset = 1;
  params->num_grids = num_grids;
  params->num_grids_local = num_local_grids;
  /* We do things by DataLabel */

  params->num_fields = MAX_NUMBER_OF_BARYON_FIELDS;
  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    if (!DataLabel[i]) {
      params->num_fields = i;
      break;
    }
  }

  // Add fields for Temperature/Cooling_Time derived field from enzo
  params->num_fields += 2;

  // Add active particle ptypes
  params->num_par_types =
      1 + EnabledActiveParticlesCount;  // DarkMatter and Other ActiveParticle (ex: SmartStar)
  yt_par_type *par_type_list = new yt_par_type[params->num_par_types];

  par_type_list[0].par_type = "DarkMatter";
  par_type_list[0].num_attr = 3 + 3 + 1 + 1 + 1 + NumberOfParticleAttributes;

  // the attributes name should be alive within the entire libyt in situ analysis,
  // because libyt does not make a copy of the names.
  std::vector<std::vector<std::string> > active_particles_attributes;
  std::vector<std::vector<hid_t> > active_particles_attributes_hdf5type;

  for (int i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    active_particles_attributes.emplace_back(
        ActiveParticleTypeToEvaluate->GetParticleAttributeNames());
    active_particles_attributes_hdf5type.emplace_back(
        ActiveParticleTypeToEvaluate->GetParticleAttributesHDF5DataType());

    par_type_list[1 + i].par_type = ActiveParticleTypeToEvaluate->particle_name.c_str();
    par_type_list[1 + i].num_attr = active_particles_attributes[i].size();
  }

  params->par_type_list = par_type_list;

  if (yt_set_Parameters(params) != YT_SUCCESS) {
    enzo::print(stderr, "Error in libyt API yt_set_Parameters\n");
    delete[] par_type_list;
    return FAIL;
  }

  delete[] par_type_list;

  // Step 3: Register DarkMatter particle attributes (`particle_list[0]`) and
  // map active-particle HDF5 attribute types to libyt types.
  yt_particle *particle_list;
  yt_get_ParticlesPtr(&particle_list);

  // TODO: make sure enzo's particle is always DarkMatter
  particle_list[0].par_type = "DarkMatter";

  // We have the attributes: 3 positions, 3 velocities, "mass", ID and Type
  // and extras.
  particle_list[0].num_attr = 3 + 3 + 1 + 1 + 1 + NumberOfParticleAttributes;
  const char *attr_name[] = {"particle_position_x", "particle_position_y", "particle_position_z",
                             "particle_velocity_x", "particle_velocity_y", "particle_velocity_z",
                             "particle_mass",       "particle_index",      "particle_type",
#ifdef WINDS
                             "creation_time",       "dynamical_time",      "metallicity_fraction",
                             "particle_jet_x",      "particle_jet_y",      "particle_jet_z",
                             "typeia_fraction"
#else
                             "creation_time",       "dynamical_time",      "metallicity_fraction",
                             "typeia_fraction"
#endif
  };
  // Units follow libyt conventions; positions use `Coord`, velocities/mass use `Real`.
  const char *attr_unit[] = {
      "code_length",
      "code_length",
      "code_length",
      "code_velocity",
      "code_velocity",
      "code_velocity",
      "code_mass",
      "",
      "",
#ifdef WINDS
      "code_time",
      "code_time",
      "",
      "",
      "",
      "",
      "",
#else
      "code_time",
      "code_time",
      "",
      ""
#endif
  };
  // Synthesize generic names if `NumberOfParticleAttributes` exceeds `known_attr_count`.
  const int known_attr_count = static_cast<int>(sizeof(attr_name) / sizeof(attr_name[0]));
  std::vector<std::string> extra_attr_names;
  if (particle_list[0].num_attr > known_attr_count) {
    extra_attr_names.reserve(
        static_cast<std::size_t>(particle_list[0].num_attr - known_attr_count));
    for (int v = known_attr_count; v < particle_list[0].num_attr; v++) {
      extra_attr_names.push_back(enzo::format("particle_attribute_{}", v - 9));
    }
  }
  for (int v = 0; v < particle_list[0].num_attr; v++) {
    if (v < known_attr_count) {
      particle_list[0].attr_list[v].attr_name = attr_name[v];
      particle_list[0].attr_list[v].attr_unit = attr_unit[v];
    } else {
      particle_list[0].attr_list[v].attr_name =
          extra_attr_names[static_cast<std::size_t>(v - known_attr_count)].c_str();
      particle_list[0].attr_list[v].attr_unit = "";
    }
    particle_list[0].attr_list[v].attr_dtype =
        (v < 3) ? enzo::libyt_type<Coord>() : enzo::libyt_type<Real>();
  }
  // Now go back and reset it for index and type
  particle_list[0].attr_list[7].attr_dtype = enzo::libyt_type<PINT>();
  particle_list[0].attr_list[8].attr_dtype = enzo::libyt_type<int>();
  particle_list[0].coor_x = attr_name[0];
  particle_list[0].coor_y = attr_name[1];
  particle_list[0].coor_z = attr_name[2];

  // we need to map hdf5type to yt datatype,
  // since we want to avoid storing yt data type in ParticleAttributeHandler class and causing
  for (int i = 0; i < EnabledActiveParticlesCount; i++) {
    for (int v = 0; v < active_particles_attributes[i].size(); v++) {
      particle_list[1 + i].attr_list[v].attr_name = active_particles_attributes[i][v].c_str();
      particle_list[1 + i].attr_list[v].attr_dtype =
          MapHDF5TypeToYTType(active_particles_attributes_hdf5type[i][v]);
    }

    particle_list[1 + i].coor_x = "particle_position_x";
    particle_list[1 + i].coor_y = "particle_position_y";
    particle_list[1 + i].coor_z = "particle_position_z";
  }

  // Step 4: Bind code-specific parameters and register `DataLabel` baryon
  // fields plus derived `Temperature` and `Cooling_Time` fields for libyt.
  char tempname[256];
#include "InitializeLibytInterface_finderfunctions.inc"

  yt_field *field_list;
  yt_get_FieldsPtr(&field_list);

  int libyt_field_i = 0;
  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    /* This will be out of date when/if a new field is added to DataLables.
         *
         * We could potentially be much more careful about this, but looking at
         * the logic in grid::WriteGrid it is clear that the assumption, for IO
         * purposes, that DataLabel[f] maps to BaryonField[f], is implicit
         * throughout many relevant places.
         *
         * Note that this does not account for some other potential fields,
         * such as Temperature, that are not stored in DataLabel, which we will
         * address by hand.
         *
         * */
    if (!DataLabel[i])
      break;
    /* This tells us that BaryonFields[i] maps to
         * libyt_field[libyt_field_lookup[i]]
         *
         * */

    field_list[libyt_field_i].field_name = DataLabel[i];
    if (strcmp(DataLabel[i], "x-velocity") == 0 || strcmp(DataLabel[i], "y-velocity") == 0 ||
        strcmp(DataLabel[i], "z-velocity") == 0) {
      if (HydroMethod == Zeus_Hydro) {
        field_list[libyt_field_i].field_type = "face-centered";
      } else {
        field_list[libyt_field_i].field_type = "cell-centered";
      }
    } else {
      field_list[libyt_field_i].field_type = "cell-centered";
    }
    field_list[libyt_field_i].field_dtype = enzo::libyt_type<Real>();
    for (j = 0; j < 2 * params->dimensionality; j++) {
      /*
             * It may be possible that in some cases, this global value is not
             * correct; however, it's pretty unlikely, and non-cell-centered
             * fields will be stored in different member fields anyway.
             *
             * */
      field_list[libyt_field_i].field_ghost_cell[j] = NumberOfGhostZones;
    }
    libyt_field_lookup[i] = libyt_field_i++;
  }

  /* Now we add on the following fields, as per grid::WriteGrid:
     *
     *  - Temperature
     *  - Dust_Temperature (ignore for now)
     *  - Cooling_Time
     *
     *  Each of these is predicated on the global parameter associated with
     *  them.
     *
     * */

  field_list[libyt_field_i].field_name = "Temperature";
  field_list[libyt_field_i].field_type = "cell-centered";
  field_list[libyt_field_i].field_dtype = enzo::libyt_type<Real>();
  for (j = 0; j < 2 * params->dimensionality; j++) {
    field_list[libyt_field_i].field_ghost_cell[j] = NumberOfGhostZones;
  }
  libyt_field_i = libyt_field_i + 1;

  field_list[libyt_field_i].field_name = "Cooling_Time";
  field_list[libyt_field_i].field_type = "cell-centered";
  field_list[libyt_field_i].field_unit = "code_time";
  field_list[libyt_field_i].field_dtype = enzo::libyt_type<Real>();
  for (j = 0; j < 2 * params->dimensionality; j++) {
    field_list[libyt_field_i].field_ghost_cell[j] = NumberOfGhostZones;
  }

  /* We now have to do everything we do in CallPython.C, which amounts to
     *
     *  - ExposeGridHierarchy (not necessary anymore)
     *  - ExposeDataHierarchy (a recursive call)
     *
     * */

  // Step 5: Expose the AMR grid hierarchy starting from the tail of level 0
  // (1-indexed global/local grid IDs) and commit metadata to libyt.
  yt_grid *GridInfoArray;
  yt_get_GridsPtr(&GridInfoArray);

  /* These are 1-indexed, so when we access elements we -1 them */
  int GlobalGridID = 1;
  int LocalGridID = 1;
  Temp2 = LevelArray[0];
  while (Temp2->NextGridThisLevel != NULL)
    Temp2 = Temp2->NextGridThisLevel; /* ugh: find last in linked list */
  if (ExposeHierarchyToLibyt(MetaData, Temp2->GridHierarchyEntry, GlobalGridID, LocalGridID,
                             CurrentTime, 0, 0, GridInfoArray) == FAIL) {
    enzo::print(stderr, "Error in ExposeHierarchyToLibyt\n");
    return FAIL;
  }

  // Step 6: Commit hierarchy/fields to libyt, run optional interactive/Jupyter
  // hooks, release `libyt_generated_data`, and synchronize MPI ranks.
  if (yt_commit() != YT_SUCCESS) {
    enzo::print(stderr, "Error in libyt API yt_commit\n");
    return FAIL;
  }

  /* Run Python function using yt_run_Function and yt_run_FunctionArguments
     * The following code blocks are examples of how to call the Python function with or without passing args.
     * This part is optional as long as we don't need to call Python function, and we can use it as a template. */

  /*   yt_run_Function is used to run a Python function without arguments.
     *   For example, this is equivalent to call yt_inline() in Python.*/
  // if (yt_run_Function("yt_inline") != YT_SUCCESS) {
  // 	   fprintf(stderr, "Error while running yt_run_Function and call yt_inline\n");
  // 	   return FAIL;
  // }

  /*   yt_run_FunctionArguments is used to run a Python function with arguments.
     *   For example, this is equivalent to call yt_inline_args('density') in Python. */
  // if (yt_run_FunctionArguments("yt_inline_args",    // Python function name
  //                              1,                   // number of args expected in the Python function
  //                              "\'density\'"        // argument passed to yt_inline_args
  //                              ) != YT_SUCCESS) {
  //     fprintf(stderr, "Error while running yt_run_FunctionArguments and call yt_inline_args\n");
  //     return FAIL;
  // }

#ifdef USE_LIBYT_INTERACTIVE
  /* Call interactive Python prompt. */
  if (yt_run_InteractiveMode("LIBYT_STOP") != YT_SUCCESS) {
    enzo::print(stderr, "Error in libyt API yt_run_InteractiveMode\n");
    enzo::print(stderr,
                "One reason might be compiling libyt without -DINTERACTIVE_MODE=ON, which does not "
                "support yt_run_InteractiveMode.\n");
  }
#endif

#ifdef USE_LIBYT_RELOAD
  /* Reloading script */
  if (yt_run_ReloadScript("LIBYT_STOP", "RELOAD", "reload.py") != YT_SUCCESS) {
    enzo::print(stderr, "Error in libyt API yt_run_ReloadScript\n");
    enzo::print(stderr,
                "One reason might be compiling libyt without -DINTERACTIVE_MODE=ON, which does not "
                "support yt_run_ReloadScript.\n");
  }
#endif

#ifdef USE_LIBYT_JUPYTER
  /* Launch libyt Jupyter kernel */
  if (yt_run_JupyterKernel("LIBYT_STOP", false) != YT_SUCCESS) {
    enzo::print(stderr, "Error in libyt API yt_run_JupyterKernel\n");
    enzo::print(stderr,
                "One reason might be compiling libyt without -DJUPYTER_KERNEL=ON, which does not "
                "support yt_run_JupyterKernel.\n");
  }
#endif

  /* Free resources allocated for libyt. */
  if (yt_free() != YT_SUCCESS) {
    enzo::print(stderr, "Error in libyt API yt_free\n");
    return FAIL;
  }

  for (std::size_t i = 0; i < libyt_generated_data.size(); i++) {
    if (libyt_generated_data[i].ptr != nullptr && libyt_generated_data[i].deleter != nullptr) {
      libyt_generated_data[i].deleter(libyt_generated_data[i].ptr);
    }
  }
  libyt_generated_data.clear();

  CommunicationBarrier();
  return SUCCESS;
#endif
}
