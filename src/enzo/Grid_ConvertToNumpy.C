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

void grid::ConvertToNumpy(Eint GridID, PyArrayObject *container[], Eint ParentID, Eint level,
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

  /* Declarations */

  /* Only set up baryonfields if it's on our proc */

  if (ProcessorNumber == MyProcessorNumber) {
    this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadWrite);
    Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
    Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
        HDINum;
    Eint field, dim;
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

    grid_data = PyDict_New();
    old_grid_data = PyDict_New();
    PyArrayObject *dataset;
    Eint nd = 3;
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

    /* Get grid temperature field. */
    /* NumPy allocates and owns this memory */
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

    /* Now we do our particle fields */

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
        dataset = (PyArrayObject *)PyArray_SimpleNewFromData(1, dims, enzo::numpy_type<Eint>(),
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
  Eint j = 0;
  /* Fill our hierarchy information */
  for (Eint i = 0; i < 3; i++) {
    *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Eint)this->GridDimension[i];
  }
  j++;

  for (Eint i = 0; i < 3; i++) {
    *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Eint)this->GridStartIndex[i];
  }
  j++;

  for (Eint i = 0; i < 3; i++) {
    *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Eint)this->GridEndIndex[i];
  }
  j++;

  for (Eint i = 0; i < 3; i++) {
    *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Coord)this->GridLeftEdge[i];
  }
  j++;

  for (Eint i = 0; i < 3; i++) {
    *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, i) = (Coord)this->GridRightEdge[i];
  }
  j++;

  *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Eint)level;
  j++;

  *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Coord)this->Time;
  j++;

  *(Coord *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Coord)this->OldTime;
  j++;

  *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Eint)this->ProcessorNumber;
  j++;

  *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Eint)this->ReturnNumberOfParticles();
  j++;

  *(Eint *)PyArray_GETPTR2(container[j], GridID - 1, 0) = (Eint)ParentID;
  j++;
}
#endif
