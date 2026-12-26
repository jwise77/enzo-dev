#ifdef USE_LIBYT
/***********************************************************************
/
/  GRID CLASS (GIVE OUR INFO TO LIBYT)
/
/  written by: Matthew Turk
/  date:       April, 2023
/
/  PURPOSE:
/
/  RETURNS:
/    ENZO_SUCCESS or FAIL
/
************************************************************************/

#include <string>
#include <map>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <unistd.h>
#include "libyt.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"

#ifdef USE_LIBYT
namespace {
void DeleteLibytRealArray(void *p) {
  delete[] static_cast<Real *>(p);
}
void DeleteLibytCharArray(void *p) {
  delete[] static_cast<char *>(p);
}
}  // namespace
#endif

// Populate libyt yt_grid descriptor GridInfo (active dimensions, edges, field pointers,
// derived Temperature in K and proper CGS |t_cool| in s, particles, and active particles) for
// this grid. Callers guard rank ownership externally; WriteTime is no longer accepted.
void grid::ConvertToLibyt(int LocalGridID, int GlobalGridID, int ParentID, int level,
                          yt_grid &GridInfo) {
  this->DebugCheck("Converting to libyt arrays");
  this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadWrite);

  /* Declarations */

  /* libyt only wants us to set any array values if the grid is local.  Note
     * that this is opposite what we do in other places, where operations on
     * the hierarchy (that don't involve fields) are often replicated on all
     * processes. 
     *
     * *But* there may be times when we actually do want to do this.  So,
     * we don't do the check in here -- instead, we rely on it being checked
     * externally.
     *
     * In here, we'll happily do whatever we're told.
     *
     * */
  Real cell_width[MAX_DIMENSION] = {1.0, 1.0, 1.0};
  for (int i = 0; i < MAX_DIMENSION; i++) {
    GridInfo.grid_dimensions[i] =
        (this->GridEndIndex[i]) - (this->GridStartIndex[i]) + 1;  // this is active dimension
    GridInfo.left_edge[i] = this->GridLeftEdge[i];
    GridInfo.right_edge[i] = this->GridRightEdge[i];
    cell_width[i] = (GridInfo.right_edge[i] - GridInfo.left_edge[i]) / GridInfo.grid_dimensions[i];
  }
  GridInfo.id = GlobalGridID;
  GridInfo.parent_id = ParentID;
  GridInfo.level = level;

  for (int field = 0; field < NumberOfBaryonFields; field++) {
    /* These are pointers, and *not* copies. Ownership is retained here. *
         * Note that we are only setting with the *current* BaryonField values,
         * and ignoring OldBaryonField.
         *
         * The other thing to note here is that we need to be extra careful
         * about fields being in different order in different grids.  So what we
         * do is use our global lookup table to map the field_type enum to the
         * libyt field entry.
         * 
         * This means we do not need to do any species field identification.
         *
         * (This may be far too cautious in almost all cases.  I mean,
         * grid::WriteGrid assumes that DataLabel corresponds to the field
         * index, and that is also what we assume internally for libyt
         * initialization.)
         *
         * */
    int libyt_field = libyt_field_lookup[field];
    if (libyt_field == -1)
      continue;  // TODO: will this ever be -1?
    GridInfo.field_data[libyt_field].data_ptr = BaryonField[field];
    /* Zeus velocities are face-centered with +1 cell along their staggered axis. */
    if (HydroMethod == Zeus_Hydro) {
      if (strcmp(DataLabel[field], "x-velocity") == 0) {
        GridInfo.field_data[libyt_field].data_dimensions[0] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[2];
        GridInfo.field_data[libyt_field].data_dimensions[1] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[1];
        GridInfo.field_data[libyt_field].data_dimensions[2] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[0] + 1;
      } else if (strcmp(DataLabel[field], "y-velocity") == 0) {
        GridInfo.field_data[libyt_field].data_dimensions[0] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[2];
        GridInfo.field_data[libyt_field].data_dimensions[1] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[1] + 1;
        GridInfo.field_data[libyt_field].data_dimensions[2] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[0];
      } else if (strcmp(DataLabel[field], "z-velocity") == 0) {
        GridInfo.field_data[libyt_field].data_dimensions[0] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[2] + 1;
        GridInfo.field_data[libyt_field].data_dimensions[1] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[1];
        GridInfo.field_data[libyt_field].data_dimensions[2] =
            NumberOfGhostZones * 2 + GridInfo.grid_dimensions[0];
      }
    }
  }

  /* Compute derived Temperature (K) and proper CGS |t_cool| (s) fields;
     libyt_generated_data assumes ownership on success. */
  long grid_size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  Real *temp_field = new Real[grid_size];
  Real *cooling_time_field = new Real[grid_size];

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, this->Time);

  if (this->ComputeTemperatureField(temp_field) == SUCCESS) {
    libyt_generated_data.push_back(LibytAllocatedBuffer{temp_field, DeleteLibytRealArray});
    int temp_field_i = ((yt_param_yt *)param_yt)->num_fields - 2;
    GridInfo.field_data[temp_field_i].data_ptr = temp_field;
  } else {
    delete[] temp_field;
  }

  if (this->ComputeCoolingTime(cooling_time_field) == SUCCESS) {
    for (long i = 0; i < grid_size; i++) {
      cooling_time_field[i] = fabs(cooling_time_field[i]) * TimeUnits;
    }
    libyt_generated_data.push_back(LibytAllocatedBuffer{cooling_time_field, DeleteLibytRealArray});
    int cooling_time_field_i = ((yt_param_yt *)param_yt)->num_fields - 1;
    GridInfo.field_data[cooling_time_field_i].data_ptr = cooling_time_field;
  } else {
    delete[] cooling_time_field;
  }

  /* par_count_list can take multiple particle types */
  if (this->ReturnNumberOfParticles() > 0) {
    // Get real particle mass
    Real *particle_mass = new Real[this->ReturnNumberOfParticles()];
    for (int i = 0; i < this->ReturnNumberOfParticles(); i++) {
      particle_mass[i] = this->ParticleMass[i] * cell_width[0] * cell_width[1] * cell_width[2];
    }
    libyt_generated_data.push_back(LibytAllocatedBuffer{particle_mass, DeleteLibytRealArray});

    // Load particle data
    GridInfo.par_count_list[0] = this->ReturnNumberOfParticles();
    for (int field = 0; field < 3; field++) {
      /* Set particle positions and velocities */
      GridInfo.particle_data[0][field].data_ptr = this->ParticlePosition[field];
      GridInfo.particle_data[0][field + 3].data_ptr = this->ParticleVelocity[field];
    }
    GridInfo.particle_data[0][6].data_ptr = particle_mass;
    GridInfo.particle_data[0][7].data_ptr = this->ParticleNumber;
    GridInfo.particle_data[0][8].data_ptr = this->ParticleType;
    const int n_par_attr =
        enzo::min(NumberOfParticleAttributes, static_cast<int>(MAX_NUMBER_OF_PARTICLE_ATTRIBUTES));
    for (int field = 0; field < n_par_attr; field++) {
      GridInfo.particle_data[0][9 + field].data_ptr = this->ParticleAttribute[field];
    }
  } else {
    GridInfo.par_count_list[0] = 0;
  }

  /* fill in active particle count */
  std::vector<int> active_particle_count(EnabledActiveParticlesCount, 0);
  for (int i = 0; i < NumberOfActiveParticles; i++) {
    active_particle_count[(this->ActiveParticles)[i]->GetEnabledParticleID()]++;
  }
  for (int i = 0; i < EnabledActiveParticlesCount; i++) {
    GridInfo.par_count_list[1 + i] = active_particle_count[i];
  }

  /* fill in buffer only if there is active particle, which is sum of active particle count > 0
     * ignore AccretionRate/AccretionRateTime/Accreted_angmom for now since they are not one dimensional */
  if (NumberOfActiveParticles > 0) {
    for (int i = 0; i < EnabledActiveParticlesCount; i++) {
      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];

      // the returned buffer ignores multi-dimensional array for now, it set them as nullptr.
      std::vector<void *> par_attr_buffer = ActiveParticleTypeToEvaluate->GetParticleAttributes(
          this->ActiveParticles, i, NumberOfActiveParticles, active_particle_count[i],
          ActiveParticleTypeToEvaluate->particle_name);

      for (std::size_t a = 0; a < par_attr_buffer.size(); a++) {
        GridInfo.particle_data[1 + i][a].data_ptr = par_attr_buffer[a];
        if (par_attr_buffer[a] != nullptr) {
          libyt_generated_data.push_back(
              LibytAllocatedBuffer{par_attr_buffer[a], DeleteLibytCharArray});
        }
      }
    }
  }
}
#endif
