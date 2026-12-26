#ifdef USE_PYTHON
/***********************************************************************
/
/  GRID CLASS (TURN ALL OF OUR FIELDS INTO NUMPY ARRAYS)
/
/  written by: Matthew Turk
/  date:       September, 2008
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
#include <unistd.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"

// Expose grid baryon fields, derived temperature, particle arrays, and hierarchy metadata to
// embedded Python/yt via NumPy array views in grid_dictionary/old_grid_dictionary and
// pre-allocated hierarchy output arrays container[0..10] (indexed at GridID - 1).
//
// Data layout and ownership: wraps BaryonField, OldBaryonField (3D C-order shape nz x ny x nx
// in code units), and 1D Particle* arrays as zero-copy NumPy views owned by Enzo, while NumPy
// allocates and owns the derived 3D Temperature field (K). container[0..10] records grid
// dimensions, start/end indices, code-unit edges, level, Time/OldTime, rank, particle count,
// and ParentID across all ranks.
//
// Algorithm:
//   Step 1: On the owning rank, bring all fields host-resident and locate hydro/species fields.
//   Step 2: Wrap current and old BaryonField slabs as zero-copy 3D NumPy views in dicts.
//   Step 3: Allocate a NumPy-owned 3D Temperature array (K) via ComputeTemperatureField.
//   Step 4: Wrap 1D particle arrays as zero-copy NumPy views and register dicts at GridID.
//   Step 5: Fill per-grid hierarchy geometry and scalar metadata in container[0..10].
//
// Residency and invariants: Python field/particle dicts are populated only when
// ProcessorNumber == MyProcessorNumber after RequireOnHost(kAllFields, kReadWrite); hierarchy
// metadata in container[] is written on every rank. Py_DECREF balances PyDict_SetItem*.
void grid::ConvertToNumpy(int GridID, PyArrayObject *container[], int ParentID, int level,
                          FLOAT WriteTime) {
  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif

  this->DebugCheck("Converting to NumPy arrays");

  PyObject *grid_data, *old_grid_data, *field_name, *grid_id;

  // Step 1: On the owning rank, bring all fields host-resident and verify field indices.

  if (ProcessorNumber == MyProcessorNumber) {
    this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadWrite);
    int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
    int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
        HDINum;
    int field, dim;
    FLOAT a = 1.0, dadt;

    /* Find fields: density, total energy, velocity1-3. */

    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
        FAIL) {
      enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
      return;
    }

    /* Find Multi-species fields. */

    if (MultiSpecies)
      if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                H2IINum, DINum, DIINum, HDINum) == FAIL) {
        enzo::print(stderr, "Error in grid->IdentifySpeciesFields.\n");
        return;
      }

    // Step 2: Wrap current and old BaryonField slabs as zero-copy 3D NumPy views.
    grid_data = PyDict_New();
    old_grid_data = PyDict_New();
    PyArrayObject *dataset;
    int nd = 3;
    npy_intp dims[3];
    dims[0] = GridDimension[2];
    dims[1] = GridDimension[1];
    dims[2] = GridDimension[0];

    for (field = 0; field < NumberOfBaryonFields; field++) {
      /* This gives back a new reference 
               So we need to decref it after we add it to the dict */
      dataset = (PyArrayObject *)PyArray_SimpleNewFromData(3, dims, enzo::numpy_type<Real>(),
                                                           BaryonField[field]);
      PyDict_SetItemString(grid_data, DataLabel[field], (PyObject *)dataset);
      Py_DECREF(dataset);

      /* Now the old grid data */
      dataset = (PyArrayObject *)PyArray_SimpleNewFromData(3, dims, enzo::numpy_type<Real>(),
                                                           OldBaryonField[field]);
      PyDict_SetItemString(old_grid_data, DataLabel[field], (PyObject *)dataset);
      Py_DECREF(dataset);
    }

    // Step 3: Allocate a NumPy-owned 3D Temperature array (K) via ComputeTemperatureField.
    dataset = (PyArrayObject *)PyArray_SimpleNew(3, dims, enzo::numpy_type<Real>());
    if (dataset == NULL) {
      ENZO_FAIL("Error allocating NumPy Temperature array.\n");
    }
    Real *YT_TemperatureField = (Real *)PyArray_DATA(dataset);
    if (this->ComputeTemperatureField(YT_TemperatureField) == FAIL) {
      Py_DECREF(dataset);
      ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
    }
    PyDict_SetItemString(grid_data, "Temperature", (PyObject *)dataset);
    Py_DECREF(dataset);

    // Step 4: Wrap 1D particle arrays as zero-copy NumPy views and register grid dicts.

    if (this->NumberOfParticles > 0) {
      dims[0] = this->NumberOfParticles;
      for (dim = 0; dim < this->GridRank; dim++) {
        /* Position */
        dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Coord>(),
                                                             ParticlePosition[dim]);
        PyDict_SetItemString(grid_data, ParticlePositionLabel[dim], (PyObject *)dataset);
        Py_DECREF(dataset);

        /* Velocity */
        dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Real>(),
                                                             ParticleVelocity[dim]);
        PyDict_SetItemString(grid_data, ParticleVelocityLabel[dim], (PyObject *)dataset);
        Py_DECREF(dataset);
      }
      /* Mass */
      dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Real>(),
                                                           ParticleMass);
      PyDict_SetItemString(grid_data, "particle_mass", (PyObject *)dataset);
      Py_DECREF(dataset);

      /* Number */
      dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<PINT>(),
                                                           ParticleNumber);
      PyDict_SetItemString(grid_data, "particle_index", (PyObject *)dataset);
      Py_DECREF(dataset);

      /* Star particle attributes */
      if (StarParticleCreation > 0) {
        /* Type */
        dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<int>(),
                                                             ParticleType);
        PyDict_SetItemString(grid_data, "particle_type", (PyObject *)dataset);
        Py_DECREF(dataset);

        /* creation time */
        if (NumberOfParticleAttributes > 0 && ParticleAttribute[0] != NULL) {
          dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Real>(),
                                                               ParticleAttribute[0]);
          PyDict_SetItemString(grid_data, "creation_time", (PyObject *)dataset);
          Py_DECREF(dataset);
        }

        /* dynamical time */
        if (NumberOfParticleAttributes > 1 && ParticleAttribute[1] != NULL) {
          dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Real>(),
                                                               ParticleAttribute[1]);
          PyDict_SetItemString(grid_data, "dynamical_time", (PyObject *)dataset);
          Py_DECREF(dataset);
        }

        /* metallicity fraction */
        if (NumberOfParticleAttributes > 2 && ParticleAttribute[2] != NULL) {
          dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Real>(),
                                                               ParticleAttribute[2]);
          PyDict_SetItemString(grid_data, "metallicity_fraction", (PyObject *)dataset);
          Py_DECREF(dataset);
        }
      }
    }

    grid_id = PyLong_FromLong((long)GridID);
    PyDict_SetItem(grid_dictionary, grid_id, grid_data);
    PyDict_SetItem(old_grid_dictionary, grid_id, old_grid_data);
    /* New reference from setting, so we decref */
    Py_DECREF(grid_data);
    Py_DECREF(old_grid_data);
    Py_DECREF(grid_id); /* Decref our grid_id */
  }
  int j = 0;
  // Step 5: Populate per-grid hierarchy geometry and scalar metadata in container[0..10].
  for (int i = 0; i < 3; i++) {
    *(int *)PyArray_GETPTR2(container[j], GridID - 1, i) = (int)this->GridDimension[i];
  }
  j++;

  for (int i = 0; i < 3; i++) {
    *(int *)PyArray_GETPTR2(container[j], GridID - 1, i) = (int)this->GridStartIndex[i];
  }
  j++;

  for (int i = 0; i < 3; i++) {
    *(int *)PyArray_GETPTR2(container[j], GridID - 1, i) = (int)this->GridEndIndex[i];
  }
  j++;

  for (int i = 0; i < 3; i++) {
    *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Coord)this->GridLeftEdge[i];
  }
  j++;

  for (int i = 0; i < 3; i++) {
    *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Coord)this->GridRightEdge[i];
  }
  j++;

  // Scalar grid metadata: level, current/old code Time, rank, particle count, ParentID.
  *(int *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (int)level;
  j++;

  *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Coord)this->Time;
  j++;

  *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Coord)this->OldTime;
  j++;

  *(int *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (int)this->ProcessorNumber;
  j++;

  *(int *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (int)this->ReturnNumberOfParticles();
  j++;

  *(int *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (int)ParentID;
  j++;
}
#endif
