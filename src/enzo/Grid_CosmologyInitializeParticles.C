/***********************************************************************
/
/  GRID CLASS (INITIALIZE 3D-GRID PARTICLES FROM VELOCITY/DISPLACEMENT OR POSITION FILES)
/
/  written by: John H. Wise
/  date:       January, 2009
/  modified1:  Unified shared implementation for CosmologyInitializeParticles
/              and CosmologyReadParticles3D.
/
/  PURPOSE:
/    Reads 3D grid-shaped particle IC fields (velocities, positions or
/    displacements, optional masses and types), masks out cells covered by
/    static subgrids, and populates the grid's particle arrays.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "h5utilities.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "InitsReadFile.h"

//#define ICPART_SHIFT8

int grid::CosmologyReadGridParticlesImpl(
    bool calculate_positions, char *CosmologySimulationParticleVelocityName,
    char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
    char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
    char *CosmologySimulationParticleVelocityNames[],
    char *CosmologySimulationParticleDisplacementNames[], Real CosmologySimulationOmegaBaryonNow,
    int *Offset, int level) {
  int dim, i, j, k, index;
  bool OneComponentPerFile = true;

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Check if we have one component per file. */

  if (calculate_positions) {
    if (CosmologySimulationParticleVelocityName != NULL &&
        CosmologySimulationParticleVelocityNames[0] != NULL) {
      ENZO_FAIL(
          "grid::CosmologyInitializeParticles: Both 3-component and 1-component "
          "particle velocity files are defined.  Choose one or the other!\n");
    }
    OneComponentPerFile = (CosmologySimulationParticleVelocityNames[0] != NULL);
  }

  /* Create a mask omitting particles covered by static subgrids. */

  int count, region, size = 1;
  int StartRegion[MAX_DIMENSION], EndRegion[MAX_DIMENSION];
  int ActiveDim[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    size *= ActiveDim[dim];
  }
  bool *mask = new bool[size];
  bool skip;

  NumberOfParticles = size;
  for (i = 0; i < size; i++)
    mask[i] = true;

  for (region = 0; region < MAX_STATIC_REGIONS; region++) {
    skip = false;
    if (StaticRefineRegionLevel[region] == level) {
      for (dim = 0; dim < GridRank; dim++)
        if (enzo::max(StaticRefineRegionLeftEdge[region][dim], GridLeftEdge[dim]) >=
            enzo::min(StaticRefineRegionRightEdge[region][dim], GridRightEdge[dim]))
          skip = true;
      if (skip)
        continue;
      // Clip each overlapping static region to [0, ActiveDim) in grid cell indices.
      for (dim = 0; dim < GridRank; dim++) {
        StartRegion[dim] = (int)enzo::nint(
            (StaticRefineRegionLeftEdge[region][dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
        EndRegion[dim] = (int)enzo::nint(
            (StaticRefineRegionRightEdge[region][dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
        StartRegion[dim] = enzo::max(StartRegion[dim], 0);
        EndRegion[dim] = enzo::min(EndRegion[dim], ActiveDim[dim]);
      }

      for (k = StartRegion[2]; k < EndRegion[2]; k++)
        for (j = StartRegion[1]; j < EndRegion[1]; j++) {
          index = (k * ActiveDim[1] + j) * ActiveDim[0] + StartRegion[0];
          for (i = StartRegion[0]; i < EndRegion[0]; i++, index++) {
            mask[index] = false;
            NumberOfParticles--;
          }
        }
    }
  }

  /* When calculating positions from velocities, read the vfact attribute
     stored in the root group of the particle velocity file (from mpgrafic/MUSIC). */

  Real disp_factor = 0;
  if (calculate_positions) {
    hid_t file_id;
    herr_t err = 0, h5_error = -1;

    if (OneComponentPerFile)
      file_id = openH5File(CosmologySimulationParticleVelocityNames[0]);
    else
      file_id = openH5File(CosmologySimulationParticleVelocityName);
    if (file_id == h5_error) {
      ENZO_FAIL("Error opening particle velocity file.\n");
    }

    float vfact;
    hid_t grp_id = H5Gopen(file_id, "/");
    if (readAttribute(grp_id, H5T_NATIVE_FLOAT, "vfact", &vfact) != 0) {
      err = -1;
    }
    H5Gclose(grp_id);
    H5Fclose(file_id);
    if (err != 0) {
      ENZO_FAIL("Error reading vfact attribute from particle velocity file.\n");
    }

    disp_factor = 1e-5 * VelocityUnits / vfact / (ComovingBoxSize / HubbleConstantNow);
  }

  /* Read 3D particle position (if explicit), velocity, optional mass, and optional type fields. */

  Real *temp_vel[MAX_DIMENSION] = {NULL, NULL, NULL};
  FLOAT *temp_pos[MAX_DIMENSION] = {NULL, NULL, NULL};
  Real *mass = NULL;
  int *types = NULL;
  Real *tempbuffer = NULL;
  int *int_tempbuffer = NULL;

  for (dim = 0; dim < GridRank; dim++) {
    if (!calculate_positions) {
      if (ReadFile(CosmologySimulationParticlePositionNames[dim], GridRank, GridDimension,
                   GridStartIndex, GridEndIndex, Offset, NULL, &tempbuffer, 0, 1) == FAIL) {
        ENZO_VFAIL("Error reading particle position field {}.\n", dim)
      }
      temp_pos[dim] = new FLOAT[size];
      for (i = 0; i < size; i++)
        temp_pos[dim][i] = (FLOAT)tempbuffer[i];
      delete[] tempbuffer;
      tempbuffer = NULL;
    }

    // Velocity components come either from one file per axis or a packed 3-component file.
    if (OneComponentPerFile) {
      if (ReadFile(CosmologySimulationParticleVelocityNames[dim], GridRank, GridDimension,
                   GridStartIndex, GridEndIndex, Offset, NULL, &tempbuffer, 0, 1) == FAIL) {
        ENZO_VFAIL("Error reading particle velocity field {}.\n", dim)
      }
    } else {
      if (ReadFile(CosmologySimulationParticleVelocityName, GridRank, GridDimension, GridStartIndex,
                   GridEndIndex, Offset, NULL, &tempbuffer, dim, 3) == FAIL) {
        ENZO_VFAIL("Error reading particle velocity field {}.\n", dim)
      }
    }
    temp_vel[dim] = new Real[size];
    for (i = 0; i < size; i++)
      temp_vel[dim][i] = (Real)tempbuffer[i];
    delete[] tempbuffer;
    tempbuffer = NULL;
  }

  // Optional per-particle mass (code units) and integer particle type fields.
  if (CosmologySimulationParticleMassName != NULL) {
    if (ReadFile(CosmologySimulationParticleMassName, GridRank, GridDimension, GridStartIndex,
                 GridEndIndex, Offset, NULL, &tempbuffer, 0, 1) == FAIL) {
      ENZO_FAIL("Error reading particle mass.\n");
    }
    mass = new Real[size];
    for (i = 0; i < size; i++)
      mass[i] = (Real)tempbuffer[i];
    delete[] tempbuffer;
    tempbuffer = NULL;
  }

  if (CosmologySimulationParticleTypeName != NULL) {
    if (ReadIntFile(CosmologySimulationParticleTypeName, GridRank, GridDimension, GridStartIndex,
                    GridEndIndex, Offset, NULL, &int_tempbuffer, 0, 1) == FAIL) {
      ENZO_FAIL("Error reading particle types.\n");
    }
    types = new int[size];
    for (i = 0; i < size; i++)
      types[i] = (int)int_tempbuffer[i];
    delete[] int_tempbuffer;
    int_tempbuffer = NULL;
  }

  /* Populate masked ParticleVelocity and ParticlePosition arrays. */

  const bool has_displacements =
      calculate_positions && (CosmologySimulationParticleDisplacementName != NULL ||
                              CosmologySimulationParticleDisplacementNames[0] != NULL);

  FLOAT this_pos[3];
  count = 0;
  this->AllocateNewParticles(NumberOfParticles);
  for (k = 0; k < ActiveDim[2]; k++) {
    this_pos[2] = GridLeftEdge[2] + (k + 0.5) * CellWidth[2][0];
    for (j = 0; j < ActiveDim[1]; j++) {
      this_pos[1] = GridLeftEdge[1] + (j + 0.5) * CellWidth[1][0];
      index = (k * ActiveDim[1] + j) * ActiveDim[0];
      for (i = 0; i < ActiveDim[0]; i++, index++) {
        if (mask[index]) {
          this_pos[0] = GridLeftEdge[0] + (i + 0.5) * CellWidth[0][0];
          for (dim = 0; dim < MAX_DIMENSION; dim++) {
            ParticleVelocity[dim][count] = temp_vel[dim][index];
            if (!calculate_positions) {
              ParticlePosition[dim][count] = temp_pos[dim][index];
            } else if (!has_displacements) {
              ParticlePosition[dim][count] =
                  this_pos[dim] + disp_factor * ParticleVelocity[dim][count];
            }
          }
          count++;
        }
      }
    }
  }

  /* If explicit particle displacement file(s) were supplied, compute positions from them. */

  if (has_displacements) {
    if (CosmologySimulationParticleDisplacementName != NULL &&
        CosmologySimulationParticleDisplacementNames[0] != NULL) {
      ENZO_FAIL(
          "grid::CosmologyInitializeParticles: Both 3-component and 1-component "
          "particle displacement files are defined.  Choose one or the other!\n");
    }

    for (dim = 0; dim < GridRank; dim++) {
      if (CosmologySimulationParticleDisplacementNames[dim] != NULL) {
        if (ReadFile(CosmologySimulationParticleDisplacementNames[dim], GridRank, GridDimension,
                     GridStartIndex, GridEndIndex, Offset, NULL, &tempbuffer, 0, 1) == FAIL) {
          ENZO_VFAIL("Error reading particle displacement field {}.\n", dim)
        }
      } else {
        if (ReadFile(CosmologySimulationParticleDisplacementName, GridRank, GridDimension,
                     GridStartIndex, GridEndIndex, Offset, NULL, &tempbuffer, dim, 3) == FAIL) {
          ENZO_VFAIL("Error reading particle displacement field {}.\n", dim)
        }
      }

      count = 0;
      for (k = 0; k < ActiveDim[2]; k++) {
        this_pos[2] = GridLeftEdge[2] + (k + 0.5) * CellWidth[2][0];
        for (j = 0; j < ActiveDim[1]; j++) {
          this_pos[1] = GridLeftEdge[1] + (j + 0.5) * CellWidth[1][0];
          index = (k * ActiveDim[1] + j) * ActiveDim[0];
          for (i = 0; i < ActiveDim[0]; i++, index++) {
            if (mask[index]) {
              this_pos[0] = GridLeftEdge[0] + (i + 0.5) * CellWidth[0][0];
              ParticlePosition[dim][count] = this_pos[dim] + tempbuffer[index];
              count++;
            }
          }
        }
      }

      delete[] tempbuffer;
      tempbuffer = NULL;
    }
  }

  /* If provided, store masses. */

  if (mass != NULL) {
    count = 0;
    for (k = 0; k < ActiveDim[2]; k++)
      for (j = 0; j < ActiveDim[1]; j++) {
        index = (k * ActiveDim[1] + j) * ActiveDim[0];
        for (i = 0; i < ActiveDim[0]; i++, index++)
          if (mask[index]) {
            ParticleMass[count] = mass[index];
            count++;
          }
      }
  }

  /* If provided, store particle types (with optional MRP promotion when calculating positions). */

  int num_flip = 0;
  if (types != NULL) {
    count = 0;
    for (k = 0; k < ActiveDim[2]; k++)
      for (j = 0; j < ActiveDim[1]; j++) {
        index = (k * ActiveDim[1] + j) * ActiveDim[0];
        for (i = 0; i < ActiveDim[0]; i++, index++)
          if (mask[index]) {
            if (calculate_positions && MustRefineParticlesCreateParticles >= 2) {
              if (types[index] == 0 && CosmologySimulationNumberOfInitialGrids - 1 == level) {
                ParticleType[count] = PARTICLE_TYPE_MUST_REFINE;
                num_flip++;
              } else {
                ParticleType[count] = PARTICLE_TYPE_DARK_MATTER;
              }
            } else {
              ParticleType[count] = types[index];
            }
            count++;
          }
      }
  }
  if (calculate_positions) {
    enzo::print("Number of MRPs created on level {} is {}.\n", level, num_flip);
  }

#ifdef ICPART_SHIFT8
  /* Shift particles adjacent to static grid boundaries by 1/8th of a cell inwards. */

  FLOAT shift;
  int dim2, dim3, index1, index2;
  bool inside1[MAX_DIMENSION], inside2[MAX_DIMENSION];

  count = 0;
  int *index_arr = new int[size];
  for (k = 0; k < ActiveDim[2]; k++)
    for (j = 0; j < ActiveDim[1]; j++) {
      index = (k * ActiveDim[1] + j) * ActiveDim[0];
      for (i = 0; i < ActiveDim[0]; i++, index++)
        if (mask[index]) {
          index_arr[index] = count;
          count++;
        } else {
          index_arr[index] = INT_UNDEFINED;
        }
    }

  // Scale the 1/8-cell inward shift inversely by the dark-matter mass fraction.
  shift = CellWidth[0][0] / (8.0 * (1.0 - CosmologySimulationOmegaBaryonNow / OmegaMatterNow));

  if (level == 0) {
    for (region = 0; region < MAX_STATIC_REGIONS; region++) {
      if (StaticRefineRegionLevel[region] == level) {
        for (dim = 0; dim < MAX_DIMENSION; dim++) {
          StartRegion[dim] = (int)enzo::nint(
              (StaticRefineRegionLeftEdge[region][dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
          EndRegion[dim] = (int)enzo::nint(
              (StaticRefineRegionRightEdge[region][dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);

          inside1[dim] = StartRegion[dim] - 1 >= 0 && StartRegion[dim] - 1 < ActiveDim[dim];
          inside2[dim] = EndRegion[dim] + 1 > 0 && EndRegion[dim] + 1 < ActiveDim[dim];
          StartRegion[dim] = enzo::max(StartRegion[dim], 0);
          EndRegion[dim] = enzo::min(EndRegion[dim], ActiveDim[dim]);
        }

        // Visit the two transverse faces per axis, shifting boundary-adjacent particles.
        for (dim = 0; dim < MAX_DIMENSION; dim++) {
          dim2 = (dim + 1) % MAX_DIMENSION;
          dim3 = (dim + 2) % MAX_DIMENSION;

          for (j = StartRegion[dim3]; j < EndRegion[dim3]; j++) {
            for (i = StartRegion[dim2]; i < EndRegion[dim2]; i++) {
              switch (dim) {
                case 0:
                  index1 = (j * ActiveDim[1] + i) * ActiveDim[0] + StartRegion[0] - 1;
                  index2 = (j * ActiveDim[1] + i) * ActiveDim[0] + EndRegion[0] + 1;
                  break;
                case 1:
                  index1 = (i * ActiveDim[1] + StartRegion[1] - 1) * ActiveDim[0] + j;
                  index2 = (i * ActiveDim[1] + EndRegion[1] + 1) * ActiveDim[0] + j;
                  break;
                case 2:
                  index1 = ((StartRegion[2] - 1) * ActiveDim[1] + j) * ActiveDim[0] + i;
                  index2 = ((EndRegion[2] + 1) * ActiveDim[1] + j) * ActiveDim[0] + i;
                  break;
              }

              if (inside1[dim])
                ParticlePosition[dim][index_arr[index1]] += shift;
              if (inside2[dim])
                ParticlePosition[dim][index_arr[index2]] -= shift;
            }
          }
        }
      }
    }
  }
  delete[] index_arr;
#endif /* ICPART_SHIFT8 */

  for (dim = 0; dim < GridRank; dim++) {
    delete[] temp_vel[dim];
    delete[] temp_pos[dim];
  }
  delete[] mask;
  delete[] mass;
  delete[] types;

  return SUCCESS;
}

// Wrapper around CosmologyReadGridParticlesImpl that derives particle positions from
// velocities (via the HDF5 vfact attribute) or explicit displacement files. Offset indexes
// this grid's subvolume in the IC files; level drives static-region masking and optional
// MRP promotion. Returns SUCCESS or FAIL.
int grid::CosmologyInitializeParticles(char *CosmologySimulationParticleVelocityName,
                                       char *CosmologySimulationParticleDisplacementName,
                                       char *CosmologySimulationParticleMassName,
                                       char *CosmologySimulationParticleTypeName,
                                       char *CosmologySimulationParticleVelocityNames[],
                                       char *CosmologySimulationParticleDisplacementNames[],
                                       Real CosmologySimulationOmegaBaryonNow, int *Offset,
                                       int level) {
  return this->CosmologyReadGridParticlesImpl(
      true, CosmologySimulationParticleVelocityName, CosmologySimulationParticleDisplacementName,
      CosmologySimulationParticleMassName, CosmologySimulationParticleTypeName, NULL,
      CosmologySimulationParticleVelocityNames, CosmologySimulationParticleDisplacementNames,
      CosmologySimulationOmegaBaryonNow, Offset, level);
}
