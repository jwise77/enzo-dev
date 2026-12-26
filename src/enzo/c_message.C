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
#include "macros_and_parameters.h"

//----------------------------------------------------------------------

int static warning_count = 0;

// Report a fatal Enzo error with source file, line number, and MPI rank (0 in
// serial) to stdout, flush output, and abort via MPI_Abort or exit(-1).
void c_error(const char *sourcefile, int linenumber) {
  std::int32_t id = 0;
#ifdef USE_MPI
  int mpi_init = 0;
  int mpi_final = 0;
  MPI_Initialized(&mpi_init);
  MPI_Finalized(&mpi_final);
  if (mpi_init && !mpi_final) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    id = rank;
  }
#endif

  enzo::print("==================\n");
  enzo::print("=== ENZO ERROR ===   {}: {}   node {}\n", sourcefile, linenumber, id);
  enzo::print("==================\n");
  fflush(stdout);

  int error_code = -1;
#ifdef USE_MPI
  if (mpi_init && !mpi_final) {
    MPI_Abort(MPI_COMM_WORLD, error_code);
  }
#endif
  exit(error_code);
}

// Increment warning_count and print a non-fatal warning line with source file,
// line number, and MPI rank (0 in serial) to stdout, then flush output.
void c_warning(const char *sourcefile, int linenumber) {
  ++warning_count;

  std::int32_t id = 0;
#ifdef USE_MPI
  int mpi_init = 0;
  int mpi_final = 0;
  MPI_Initialized(&mpi_init);
  MPI_Finalized(&mpi_final);
  if (mpi_init && !mpi_final) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    id = rank;
  }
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
