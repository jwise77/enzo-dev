/***********************************************************************
/
/  INITS MAIN CODE
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness (for 64-bit precision)
/  date:       November, 2003
/
/  PURPOSE:
/    This code generates a gaussian (random phase) realization of a
/    large, discrete field, given the power spectrum of perturbations.
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>

#include "macros_and_parameters.h"
#define DEFINE_STORAGE
#include "global_data.h"
#include "CosmologyParameters.h"
#include "PowerSpectrumParameters.h"
#undef DEFINE_STORAGE
#include "Parameters.h"

// function prototypes

int InterpretCommandLine(int argc, char *argv[], char *myname, char *ParameterFile[],
                         char *SubGridParameterFile[]);
int SetParameterDefaults(parmstruct *Parameters);
int ReadParameterFile(FILE *fptr, parmstruct *Parameters);
int InitializePowerSpectrum();
//int MakePowerSpectrumLookUpTable();
int MakePowerSpectrumLookUpTable(char *);
int GenerateRealization(parmstruct *Parameters, parmstruct *SubGridParameters);
int AutomaticSubgridGeneration(parmstruct *Parameters);
int CosmologyReadParameters(FILE *fptr);
int ReadPowerSpectrumParameters(FILE *fptr);

/* Entry point for the serial Enzo initial-conditions generator (inits).
 * Parses CLI paths for ParameterFile and optional SubGridParameterFile, loads
 * base, cosmology, power-spectrum, and optional subgrid parameters, normalizes
 * the power spectrum to sigma8 at z = 0, writes PowerSpectrum_z=0.out and
 * PowerSpectrum_z=<int(InitialRedshift)>.out (leaving the initial-redshift
 * table active), and dispatches GenerateRealization or
 * AutomaticSubgridGeneration. Returns FAIL on parameter-order/read errors or
 * terminates via exit(EXIT_SUCCESS / EXIT_FAILURE). */
int main(int argc, char *argv[]) {
  // Initialize

  debug = FALSE;
  char *myname = argv[0];
  parmstruct Parameters, *SubGridParameters = NULL;

  char *ParameterFile = NULL, *SubGridParameterFile = NULL;
  FILE *fptr;

  int int_argc;
  int_argc = argc;

  // Interpret command-line arguments

  enzo::print("ENZO Inits V64.0 - April 3rd 2006\n\n");

  InterpretCommandLine(int_argc, argv, myname, &ParameterFile, &SubGridParameterFile);

  // Set Parameter defaults

  SetParameterDefaults(&Parameters);

  // Open parameter file

  if ((fptr = fopen(ParameterFile, "r")) == NULL) {
    enzo::print(stderr, "{}: error opening ParameterFile {}\n", myname, ParameterFile);
    exit(EXIT_FAILURE);
  }

  // Read parameters from ParameterFile

  if (ReadParameterFile(fptr, &Parameters) == FAIL) {
    enzo::print(stderr, "Error while reading ParameterFile {}\n", ParameterFile);
    exit(EXIT_FAILURE);
  }

  // Read cosmology parameters

  rewind(fptr);

  if (CosmologyReadParameters(fptr) == FAIL) {
    enzo::print(stderr, "Error in ReadCosmologyParameters.\n");
    ;
    return FAIL;
  }

  // Read power spectrum parameters

  rewind(fptr);

  if (ReadPowerSpectrumParameters(fptr) == FAIL) {
    enzo::print(stderr, "Error in ReadCosmologyParameters.\n");
    ;
    return FAIL;
  }

  // Close parameter file

  fclose(fptr);

  // Read parameters from SubGridParameter file

  if (SubGridParameterFile != NULL) {
    if (Parameters.MaximumInitialRefinementLevel != INT_UNDEFINED) {
      enzo::print(stderr, "Do not specify a subgrid if using MaximumInitialRefinementLevel.\n");
      return FAIL;
    }
    if ((fptr = fopen(SubGridParameterFile, "r")) == NULL) {
      enzo::print(stderr, "{}: error opening SubGridParameterFile {}\n", myname,
                  SubGridParameterFile);
      exit(EXIT_FAILURE);
    }
    SubGridParameters = new parmstruct;
    SetParameterDefaults(SubGridParameters);
    ReadParameterFile(fptr, SubGridParameters);
    fclose(fptr);
  }

  // Initialize the power spectrum (and set amplitude) at z=0

  Redshift = 0.0;
  InitializePowerSpectrum();

  // mqk: Output z=0 power spectrum as well, by calling
  //      MakePowerSpectrumLookUpTable with Redshift=0.0. The
  //      resulting z=0 look-up table will be overwritten below by the
  //      call to MakePowerSpectrumLookUpTable with
  //      Redshift=InitialRedshift.
  char PowerSpectrumFilename[100];
  enzo::format_to_buf(PowerSpectrumFilename, "PowerSpectrum_z={}.out", (int)Redshift);
  MakePowerSpectrumLookUpTable(PowerSpectrumFilename);

  // Generate a look-up table at the initial redshift

  Redshift = InitialRedshift;
  enzo::format_to_buf(PowerSpectrumFilename, "PowerSpectrum_z={}.out", (int)Redshift);
  MakePowerSpectrumLookUpTable(PowerSpectrumFilename);

  // Generate the fields and particles

  if (Parameters.MaximumInitialRefinementLevel == INT_UNDEFINED)
    GenerateRealization(&Parameters, SubGridParameters);
  else
    AutomaticSubgridGeneration(&Parameters);

  enzo::print("successful completion.\n");
  exit(EXIT_SUCCESS);
}
