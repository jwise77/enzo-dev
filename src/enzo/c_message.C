//======================================================================
//
// File:        c_message.C
//
// Description: Display warning and error messages
//
//----------------------------------------------------------------------
//
// James Bordner
// UCSD
//
//======================================================================

#ifdef USE_MPI
#include <mpi.h>
#ifdef USE_MPE
#include <mpe.h>
#endif /* USE_MPE */
#endif /* USE_MPI */

#include <cstddef>
#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

//----------------------------------------------------------------------

int static warning_count = 0;

//----------------------------------------------------------------------

void c_error(const char *sourcefile, int linenumber) {
#ifdef USE_MPI
#endif
  int error_code;

#ifdef USE_MPI
  int id;
  MPI_Comm_rank(MPI_COMM_WORLD, &id);
#else
  std::int32_t id = 0;
#endif

  enzo::print("==================\n");
  enzo::print("=== ENZO ERROR ===   {}: {}   node {}\n", sourcefile, linenumber, id);
  enzo::print("==================\n");
  fflush(stdout);

  error_code = -1;
#ifdef USE_MPI
  MPI_Abort(MPI_COMM_WORLD, error_code);
#else
  exit(error_code);
#endif
}

//----------------------------------------------------------------------

void c_warning(const char *sourcefile, int linenumber) {
#ifdef USE_MPI
#endif

  ++warning_count;

#ifdef USE_MPI
  int id;
  MPI_Comm_rank(MPI_COMM_WORLD, &id);
#else
  std::int32_t id = 0;
#endif

  enzo::print("--- ENZO WARNING #{} ---   {}: {}   node {}\n", warning_count, sourcefile,
              linenumber, id);
  fflush(stdout);
}

//----------------------------------------------------------------------
extern "C" {
void FORTRAN_NAME(fc_error)(char *sourcefile, int *linenumber, std::size_t sourcefile_len) {
  c_error(sourcefile, *linenumber);
}
}

//----------------------------------------------------------------------

extern "C" {
void FORTRAN_NAME(fc_warning)(char *sourcefile, int *linenumber, std::size_t sourcefile_len) {
  c_warning(sourcefile, *linenumber);
}
}
