#ifdef USE_PYTHON
/***********************************************************************
/
/  INITIALIZE PYTHON INTERFACE AND START INTERPRETER
/
/  written by: Matthew Turk
/  date:       September, 2008
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#ifndef ENZO_PYTHON_IMPORTED
#define PY_ARRAY_UNIQUE_SYMBOL enzo_ARRAY_API
#define ENZO_PYTHON_IMPORTED
#endif

#include <Python.h>
#include "numpy/arrayobject.h"

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "TopGridData.h"

int ExposeDataHierarchy(TopGridData *MetaData, HierarchyEntry *Grid, int &GridID, FLOAT WriteTime,
                        int reset, int ParentID, int level);
void ExposeGridHierarchy(int NumberOfGrids);

static PyObject *_parameterFindingError = NULL;

/* Python C-API callback for enzo.get_parameter(name): look up a global Enzo
   parameter via InitializePythonInterface_finderfunctions.inc and return its
   Python value, or Py_None if unmatched. */
static PyObject *PyGetEnzoParameter(PyObject *obj, PyObject *args) {
  const char *parameter_name;

  if (!PyArg_ParseTuple(args, "s", &parameter_name))
    return PyErr_Format(_parameterFindingError, "FindBindingEnergy: Invalid parameters.");

  enzo::print(stderr, "Looking for {}\n", parameter_name);
#include "InitializePythonInterface_finderfunctions.inc"

  return Py_None;
}

static PyMethodDef _EnzoModuleMethods[] = {
    {"get_parameter", PyGetEnzoParameter, METH_VARARGS, NULL}, {NULL, NULL, 0, NULL}};

static struct PyModuleDef _EnzoModuleDef = {
    PyModuleDef_HEAD_INIT, "enzo", NULL, -1, _EnzoModuleMethods, NULL, NULL, NULL, NULL};

int enzo_import_numpy() {
  import_array1(FAIL);
  return SUCCESS;
}

/* Initialize the embedded Python interpreter, NumPy C-API, and the in-memory
   `enzo` module (exposing grid, hierarchy, parameter, and conversion dicts),
   then import `user_script` once per MPI process (all ranks; returns SUCCESS
   or calls ENZO_FAIL on initialization error). */
int InitializePythonInterface(int argc, char *argv[]) {
#undef int
  static int PythonInterpreterInitialized = 0;
  if (PythonInterpreterInitialized == 0) {
    /* Initialize Python interpreter once without installing signal handlers. */
#if PY_VERSION_HEX >= 0x03080000
    PyConfig config;
    PyConfig_InitPythonConfig(&config);
    config.install_signal_handlers = 0;
    PyStatus status = PyConfig_SetBytesString(&config, &config.program_name, "embed_enzo");
    if (!PyStatus_Exception(status)) {
      status = PyConfig_SetBytesArgv(&config, argc, argv);
    }
    if (!PyStatus_Exception(status)) {
      status = Py_InitializeFromConfig(&config);
    }
    PyConfig_Clear(&config);
    if (PyStatus_Exception(status) || !Py_IsInitialized())
      ENZO_FAIL("Couldn't initialize Python!");
#else
    wchar_t *program = Py_DecodeLocale("embed_enzo", NULL);
    if (program != NULL) {
      Py_SetProgramName(program);
    }
    Py_InitializeEx(0);
    if (program != NULL) {
      PyMem_RawFree(program);
    }
    if (!Py_IsInitialized())
      ENZO_FAIL("Couldn't initialize Python!");
    /* Forward CLI arguments to sys.argv on legacy Python < 3.8 builds. */
    if (argc > 0 && argv != NULL) {
      wchar_t **wargv = new wchar_t *[argc];
      for (int i = 0; i < argc; i++) {
        wargv[i] = Py_DecodeLocale(argv[i], NULL);
      }
      PySys_SetArgv(static_cast<int>(argc), wargv);
      for (int i = 0; i < argc; i++) {
        if (wargv[i] != NULL) {
          PyMem_RawFree(wargv[i]);
        }
      }
      delete[] wargv;
    }
#endif
    /* Import NumPy C-API and prepend '.' to sys.path for inline user scripts. */
    int rv = enzo_import_numpy();
    if (rv == FAIL) {
      _import_array();
      PyErr_PrintEx(0);
      ENZO_FAIL("Couldn't import numpy.  Dying!");
    }
    PyRun_SimpleString("import sys\nsys.path.insert(0,'.')\nsys._parallel = True\n");
    PyRun_SimpleString("import gc\n");
    PythonInterpreterInitialized = 1;
  }
  /* Create and populate the embedded enzo Python module and import user_script. */
  static int PythonEnzoModuleInitialized = 0;
  if (PythonEnzoModuleInitialized == 0) {
    PyObject *enzo_module, *enzo_module_dict;
    enzo_module = PyModule_Create(&_EnzoModuleDef);
    if (enzo_module == NULL)
      ENZO_FAIL("Failed on Enzo Module!");
    enzo_module_dict = PyModule_GetDict(enzo_module);
    if (enzo_module_dict == NULL)
      ENZO_FAIL("Failed on Dict!");
    _parameterFindingError = PyErr_NewException("enzo.ParameterFindingError", NULL, NULL);
    if (_parameterFindingError == NULL)
      ENZO_FAIL("Failed on ParameterFindingError!");
    PyDict_SetItemString(enzo_module_dict, "ParameterFindingError", _parameterFindingError);
    PyDict_SetItemString(enzo_module_dict, "grid_data", grid_dictionary);
    PyDict_SetItemString(enzo_module_dict, "old_grid_data", old_grid_dictionary);
    PyDict_SetItemString(enzo_module_dict, "hierarchy_information", hierarchy_information);
    PyDict_SetItemString(enzo_module_dict, "yt_parameter_file", yt_parameter_file);
    PyDict_SetItemString(enzo_module_dict, "conversion_factors", conversion_factors);
    PyDict_SetItemString(enzo_module_dict, "my_processor", my_processor);
    PyDict_SetItemString(PyImport_GetModuleDict(), "enzo", enzo_module);
    Py_DECREF(enzo_module);
    if (PyRun_SimpleString("import user_script\n"))
      ENZO_FAIL("Importing user_script failed!");
    if (debug)
      enzo::print(stdout, "Completed Python interpreter initialization\n");
    PythonEnzoModuleInitialized = 1;
  }
  return SUCCESS;
}

int FinalizePythonInterface() {
  Py_Finalize();
  if (debug)
    enzo::print(stdout, "Completed Python interpreter finalization.\n");
  return SUCCESS;
}

#define TEMP_PYINT(A)   \
  Py_XDECREF(temp_int); \
  temp_int = PyLong_FromLong((long)A);
#define TEMP_PYFLOAT(A)   \
  Py_XDECREF(temp_float); \
  temp_float = PyFloat_FromDouble((double)A);
#define TEMP_PYSTRING(A)   \
  Py_XDECREF(temp_string); \
  temp_string = PyUnicode_FromString(A);

/*
 * Export simulation metadata, cosmological state, and CGS unit conversion
 * factors into the embedded Python `enzo.yt_parameter_file` and
 * `enzo.conversion_factors` dictionaries prior to inline analysis.
 *
 * Units and Cosmology:
 *   Code-to-CGS conversions (DensityUnits, LengthUnits, TemperatureUnits,
 *   TimeUnits, VelocityUnits) are evaluated at CurrentTime via GetUnits().
 *   When ComovingCoordinates is enabled, redshifts follow z = (1 + z_init)/a - 1
 *   from CosmologyComputeExpansionFactor(). Scalar times (CurrentTime,
 *   OldTime, dtFixed, StopTime) are exported in code units.
 *
 * Algorithm Steps:
 *   // Step 1: Compute CGS unit factors at CurrentTime and initialize PyObjects.
 *   // Step 2: Export comoving cosmology parameters and CurrentRedshift.
 *   // Step 3: Populate scalar hydro, runtime counter, and output parameters.
 *   // Step 4: Pack 3D domain edge, top-grid, and boundary tuples.
 *   // Step 5: Map active baryon field labels to CGS conversion factors.
 *
 * Concurrency & Ownership:
 *   Called collectively on each MPI rank owning a Python interpreter; temporary
 *   PyObject references are owned locally and released via Py_XDECREF.
 */
void ExportParameterFile(TopGridData *MetaData, FLOAT CurrentTime, FLOAT OldTime, Real dtFixed) {
  // Step 1: Compute CGS unit factors at CurrentTime and initialize PyObjects.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, CurrentTime);

  PyObject *temp_int = NULL;
  PyObject *temp_float = NULL;
  PyObject *temp_string = NULL;

  // Step 2: Export comoving cosmology parameters and CurrentRedshift.
  if (ComovingCoordinates) {
    FLOAT a, dadt, FinalRedshift, CurrentRedshift;
    CosmologyComputeExpansionFactor(MetaData->StopTime, &a, &dadt);

    FinalRedshift = (1 + InitialRedshift) / a - 1;

    /* Compute the current redshift (for information only). */

    CosmologyComputeExpansionFactor(CurrentTime, &a, &dadt);
    CurrentRedshift = (1 + InitialRedshift) / a - 1;

    TEMP_PYFLOAT(CurrentRedshift);
    PyDict_SetItemString(yt_parameter_file, "CosmologyCurrentRedshift", temp_float);

    TEMP_PYFLOAT(ComovingBoxSize);
    PyDict_SetItemString(yt_parameter_file, "CosmologyComovingBoxSize", temp_float);

    TEMP_PYFLOAT(OmegaMatterNow);
    PyDict_SetItemString(yt_parameter_file, "CosmologyOmegaMatterNow", temp_float);

    TEMP_PYFLOAT(OmegaLambdaNow);
    PyDict_SetItemString(yt_parameter_file, "CosmologyOmegaLambdaNow", temp_float);

    TEMP_PYFLOAT(HubbleConstantNow);
    PyDict_SetItemString(yt_parameter_file, "CosmologyHubbleConstantNow", temp_float);

    TEMP_PYFLOAT(InitialRedshift);
    PyDict_SetItemString(yt_parameter_file, "CosmologyInitialRedshift", temp_float);
  }

  // Step 3: Populate scalar hydro, runtime counter, and output parameters.
  TEMP_PYFLOAT(DensityUnits);
  PyDict_SetItemString(yt_parameter_file, "DensityUnits", temp_float);

  TEMP_PYFLOAT(LengthUnits);
  PyDict_SetItemString(yt_parameter_file, "LengthUnits", temp_float);

  TEMP_PYFLOAT(TemperatureUnits);
  PyDict_SetItemString(yt_parameter_file, "TemperatureUnits", temp_float);

  TEMP_PYFLOAT(TimeUnits);
  PyDict_SetItemString(yt_parameter_file, "TimeUnits", temp_float);

  /*TEMP_PYSTRING(MetaData->MetaDataString);
  PyDict_SetItemString(yt_parameter_file, "MetaDataString", temp_string);*/

  TEMP_PYINT(HydroMethod);
  PyDict_SetItemString(yt_parameter_file, "HydroMethod", temp_int);

  TEMP_PYINT(DualEnergyFormalism);
  PyDict_SetItemString(yt_parameter_file, "DualEnergyFormalism", temp_int);

  TEMP_PYFLOAT(CurrentTime);
  PyDict_SetItemString(yt_parameter_file, "InitialTime", temp_float);

  TEMP_PYFLOAT(MetaData->StopTime);
  PyDict_SetItemString(yt_parameter_file, "StopTime", temp_float);

  TEMP_PYFLOAT(OldTime);
  PyDict_SetItemString(yt_parameter_file, "OldTime", temp_float);

  TEMP_PYFLOAT(dtFixed);
  PyDict_SetItemString(yt_parameter_file, "dtFixed", temp_float);

  TEMP_PYINT(ComovingCoordinates);
  PyDict_SetItemString(yt_parameter_file, "ComovingCoordinates", temp_int);

  TEMP_PYINT(MultiSpecies);
  PyDict_SetItemString(yt_parameter_file, "MultiSpecies", temp_int);

  /* Export AMR hierarchy metadata, Python call counters, and dump cadence. */
  TEMP_PYINT(MetaData->TopGridRank);
  PyDict_SetItemString(yt_parameter_file, "TopGridRank", temp_int);

  TEMP_PYINT(RefineBy);
  PyDict_SetItemString(yt_parameter_file, "RefineBy", temp_int);

  TEMP_PYINT(NumberOfPythonCalls);
  PyDict_SetItemString(yt_parameter_file, "NumberOfPythonCalls", temp_int);

  TEMP_PYINT(NumberOfPythonSubcycleCalls);
  PyDict_SetItemString(yt_parameter_file, "NumberOfPythonSubcycleCalls", temp_int);

  TEMP_PYINT(NumberOfPythonTopGridCalls);
  PyDict_SetItemString(yt_parameter_file, "NumberOfPythonTopGridCalls", temp_int);

  TEMP_PYFLOAT(CurrentMaximumDensity);
  PyDict_SetItemString(yt_parameter_file, "CurrentMaximumDensity", temp_float);

  TEMP_PYFLOAT(AngularVelocity);
  PyDict_SetItemString(yt_parameter_file, "AngularVelocity", temp_float);

  TEMP_PYFLOAT(VelocityGradient);
  PyDict_SetItemString(yt_parameter_file, "VelocityGradient", temp_float);

  TEMP_PYFLOAT(MetaData->dtDataDump);
  PyDict_SetItemString(yt_parameter_file, "dtDataDump", temp_float);

  TEMP_PYFLOAT(MetaData->TimeLastDataDump);
  PyDict_SetItemString(yt_parameter_file, "TimeLastDataDump", temp_float);

  TEMP_PYINT(MetaData->WroteData);
  PyDict_SetItemString(yt_parameter_file, "WroteData", temp_int);

  // Step 4: Pack 3D domain edge, top-grid, and boundary tuples.
  PyObject *tgd_tuple, *tgd0, *tgd1, *tgd2;

  tgd0 = PyFloat_FromDouble((double)DomainLeftEdge[0]);
  tgd1 = PyFloat_FromDouble((double)DomainLeftEdge[1]);
  tgd2 = PyFloat_FromDouble((double)DomainLeftEdge[2]);
  tgd_tuple = PyTuple_Pack(3, tgd0, tgd1, tgd2);
  PyDict_SetItemString(yt_parameter_file, "DomainLeftEdge", tgd_tuple);
  Py_XDECREF(tgd_tuple);
  Py_XDECREF(tgd0);
  Py_XDECREF(tgd1);
  Py_XDECREF(tgd2);

  tgd0 = PyFloat_FromDouble((double)DomainRightEdge[0]);
  tgd1 = PyFloat_FromDouble((double)DomainRightEdge[1]);
  tgd2 = PyFloat_FromDouble((double)DomainRightEdge[2]);
  tgd_tuple = PyTuple_Pack(3, tgd0, tgd1, tgd2);
  PyDict_SetItemString(yt_parameter_file, "DomainRightEdge", tgd_tuple);
  Py_XDECREF(tgd_tuple);
  Py_XDECREF(tgd0);
  Py_XDECREF(tgd1);
  Py_XDECREF(tgd2);

  tgd0 = PyLong_FromLong((long)MetaData->TopGridDims[0]);
  tgd1 = PyLong_FromLong((long)MetaData->TopGridDims[1]);
  tgd2 = PyLong_FromLong((long)MetaData->TopGridDims[2]);
  tgd_tuple = PyTuple_Pack(3, tgd0, tgd1, tgd2);
  PyDict_SetItemString(yt_parameter_file, "TopGridDimensions", tgd_tuple);
  Py_XDECREF(tgd_tuple);
  Py_XDECREF(tgd0);
  Py_XDECREF(tgd1);
  Py_XDECREF(tgd2);

  tgd0 = PyLong_FromLong((long)MetaData->LeftFaceBoundaryCondition[0]);
  tgd1 = PyLong_FromLong((long)MetaData->LeftFaceBoundaryCondition[1]);
  tgd2 = PyLong_FromLong((long)MetaData->LeftFaceBoundaryCondition[2]);
  tgd_tuple = PyTuple_Pack(3, tgd0, tgd1, tgd2);
  PyDict_SetItemString(yt_parameter_file, "LeftFaceBoundaryCondition", tgd_tuple);
  Py_XDECREF(tgd_tuple);
  Py_XDECREF(tgd0);
  Py_XDECREF(tgd1);
  Py_XDECREF(tgd2);

  // Step 5: Map active baryon field labels to CGS conversion factors.
  for (int dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
    if (DataLabel[dim]) {
      if (strstr(DataLabel[dim], "Density") != NULL) {
        // Step 3: Populate scalar hydro, runtime counter, and output parameters.
        TEMP_PYFLOAT(DensityUnits);
        PyDict_SetItemString(conversion_factors, DataLabel[dim], temp_float);
      }
      if (strstr(DataLabel[dim], "velocity") != NULL) {
        TEMP_PYFLOAT(VelocityUnits);
        PyDict_SetItemString(conversion_factors, DataLabel[dim], temp_float);
      }
      if (strstr(DataLabel[dim], "_kph") != NULL) {
        TEMP_PYFLOAT(1. / TimeUnits);
        PyDict_SetItemString(conversion_factors, DataLabel[dim], temp_float);
      }
    }
  }

  Py_XDECREF(temp_int);
  Py_XDECREF(temp_float);
  Py_XDECREF(temp_string);
  return;
}

#endif
