/***********************************************************************
/
/  INTERPRET COMMAND-LINE OPTIONS
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <ctype.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDebugFlag.h"
#include "EnzoParamIO.h"

/* function prototypes */

void PrintUsage(char *myname);
void my_exit(int status);
void WriteConfigure(FILE *fp);

int hide_isdigit(int c);

// Purpose: Parse command-line flags and the positional parameter file name at startup in
//   enzo.C, selecting run modes (restart -r, info -i, projections -p/-P/-m, particle dump -o,
//   subregion bounds -s/-e/-b/-f/-l, and single-quantity post-processing -C/-D/-F/-g/-M/-v)
//   and global debug output (-d).
//
// Inputs/outputs: argc/argv and myname (program name) on input; populates mode flags,
//   RegionStart/RegionEnd (cell indices, default INT_UNDEFINED), RegionStartCoordinate/
//   RegionEndCoordinate (code length units, default FLOAT_UNDEFINED), RegionLevel,
//   ProjectionDimension, and *ParameterFile. Exits immediately on -h, -V, or bad argc.
//
// Algorithm steps:
//   Step 1: Initialize subregion index/coordinate bounds and level to sentinel values.
//   Step 2: Scan '-' option flags, consuming multi-argument region bounds and mode toggles.
//   Step 3: Verify one positional parameter-file argument remains and bind *ParameterFile.
//
// MPI/residency invariants: Executed identically across all MPI ranks on the host. Option -d
//   enables debug across all ranks via enzo::set_debug_all_ranks(true), while setting the
//   local debug flag and emitting usage/error messages (PrintUsage, WriteConfigure,
//   ENZO_VFAIL) only on MyProcessorNumber == ROOT_PROCESSOR.
int InterpretCommandLine(int argc, char *argv[], char *myname, int &restart, int &debug,
                         int &InformationOutput, int &OutputAsParticleData, int &project,
                         int &ProjectionDimension, int &ProjectionSmooth, int &velanyl,
                         char *ParameterFile[], int RegionStart[], int RegionEnd[],
                         FLOAT RegionStartCoordinate[], FLOAT RegionEndCoordinate[],
                         int &RegionLevel, int &HaloFinderOnly, int &WritePotentialOnly,
                         int &SmoothedDarkMatterOnly, int &WriteCoolingTimeOnly,
                         int &WriteDustTemperatureOnly, int MyProcessorNumber) {
  int dim;

  // Step 1: Initialize subregion index/coordinate bounds and level to sentinel values.

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    RegionStart[dim] = INT_UNDEFINED;
    RegionEnd[dim] = INT_UNDEFINED;
    RegionStartCoordinate[dim] = FLOAT_UNDEFINED;
    RegionEndCoordinate[dim] = FLOAT_UNDEFINED;
  }
  RegionLevel = INT_UNDEFINED;

  // Step 2: Scan '-' option flags, consuming multi-argument region bounds and mode toggles.

  char c;

  while (--argc > 0 && (*++argv)[0] == '-')
    while ((c = *++argv[0]))
      switch (c) {
          /* get beginning of region selection (float coordinate). */

        case 'b':
          dim = 0;
          while (dim < MAX_DIMENSION && argc > 1 && hide_isdigit(*argv[1])) {
            argc--;
            if (enzo::scan_values((*++argv), RegionStartCoordinate[dim]) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading Begin coordinates\n", myname)
            }
            dim++;
            while (*(argv[0] + 1))
              ++argv[0];
          }
          break;

          /* Add cooling time to data */

        case 'C':
          WriteCoolingTimeOnly = TRUE;
          break;

          /* Add dust temperature to data */

        case 'D':
          WriteDustTemperatureOnly = TRUE;
          break;

          /* debug */

        case 'd':
          enzo::set_debug_all_ranks(true);
          if (MyProcessorNumber == ROOT_PROCESSOR)
            debug = TRUE;
          break;

          /* get end of region selection (integer index). */

        case 'e':
          dim = 0;
          while (dim < MAX_DIMENSION && argc > 1 && hide_isdigit(*argv[1])) {
            argc--;
            if (enzo::scan_values((*++argv), RegionEnd[dim]) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading End indexes.\n", myname)
            }
            dim++;
            while (*(argv[0] + 1))
              ++argv[0];
          }
          break;

          /* get finish of region selection (float coordinate). */

        case 'f':
          dim = 0;
          while (dim < MAX_DIMENSION && argc > 1 && hide_isdigit(*argv[1])) {
            argc--;
            if (enzo::scan_values((*++argv), RegionEndCoordinate[dim]) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading Finish coordinates\n", myname)
            }
            dim++;
            while (*(argv[0] + 1))
              ++argv[0];
          }
          break;

          /* FOF halo finder only */

        case 'F':
          HaloFinderOnly = TRUE;
          break;

        case 'g':
          WritePotentialOnly = TRUE;
          break;

          /* help */

        case 'h':
          if (MyProcessorNumber == ROOT_PROCESSOR)
            PrintUsage(myname);
          my_exit(EXIT_SUCCESS);
          break;

          /* Show compiler build configuration and exit. */

        case 'V':
          if (MyProcessorNumber == ROOT_PROCESSOR) {
            WriteConfigure(stdout);
          }
          my_exit(EXIT_SUCCESS);
          break;

          /* Information output */

        case 'i':
          InformationOutput = TRUE;
          break;

          /* level of region selection. */

        case 'l':
          if (--argc > 0) {
            if (enzo::scan_values((*++argv), RegionLevel) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading level.\n", myname)
            }
            while (*(argv[0] + 1))
              ++argv[0];
          } else {
            if (MyProcessorNumber == ROOT_PROCESSOR)
              ENZO_VFAIL("{}: Need to specify level.\n", myname)
          }
          break;

          /* Smooth projection */

        case 'm':
          ProjectionSmooth = TRUE;
          break;

          /* Write smoothed dark matter field */

        case 'M':
          SmoothedDarkMatterOnly = TRUE;
          break;

          /* Output as particle data */

        case 'o':
          OutputAsParticleData = TRUE;
          break;

          /* Project to a plane. */

        case 'p':
          if (--argc > 0) {
            if (enzo::scan_values((*++argv), ProjectionDimension) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading ProjectionDimension.\n", myname)
            }
            while (*(argv[0] + 1))
              ++argv[0];
          } else {
            if (MyProcessorNumber == ROOT_PROCESSOR)
              ENZO_VFAIL("{}: Need to specify dimension.\n", myname)
          }
          project = 1;
          break;

        case 'P':
          if (--argc > 0) {
            if (enzo::scan_values((*++argv), ProjectionDimension) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading ProjectionDimension.\n", myname)
            }
            while (*(argv[0] + 1))
              ++argv[0];
          } else {
            if (MyProcessorNumber == ROOT_PROCESSOR)
              ENZO_VFAIL("{}: Need to specify dimension.\n", myname)
          }
          project = 2;
          break;

          /* restart file. */

        case 'r':
          restart = TRUE;
          break;

          /* get start of region selection. */

        case 's':
          dim = 0;
          while (dim < MAX_DIMENSION && argc > 1 && hide_isdigit(*argv[1])) {
            argc--;
            if (enzo::scan_values((*++argv), RegionStart[dim]) != 1) {
              if (MyProcessorNumber == ROOT_PROCESSOR)
                ENZO_VFAIL("{}: error reading Start indexes.\n", myname)
            }
            dim++;
            while (*(argv[0] + 1))
              ++argv[0];
          }
          break;

        case 'v':
          velanyl = TRUE;
          break;

          /* Unknown */

        default:
          if (MyProcessorNumber == ROOT_PROCESSOR)
            ENZO_VFAIL("{}: unknown command-line option: -{}.\n", myname, &c)

      }  // end of switch(c)

  // Step 3: Verify one positional parameter-file argument remains and bind *ParameterFile.

  if (argc != 1) {
    if (MyProcessorNumber == ROOT_PROCESSOR)

      PrintUsage(myname);
    my_exit(EXIT_SUCCESS);
  }
  *ParameterFile = argv[0];

  return SUCCESS;
}

// Print CLI option synopsis and positional parameter-file usage to stderr.
void PrintUsage(char *myname) {
  enzo::print(
      stderr,
      "usage: {} [options] param_file\n   options are:\n      -d(ebug)\n      -r(estart)\n      "
      "-l(evel_of_region) level\n      -p(roject_to_plane) dimension\n      "
      "-P(roject_to_plane version 2) dimension\n         -m(smooth projection)\n      -o(utput as "
      "particle data)\n      -g (Write Potential field only)\n      -M (Write smoothed DM field "
      "only)\n      -F(riends-of-friends halo finder only)\n      -C(ooling time write only)\n     "
      " -D(ust temperature write only)\n      -h(elp)\n      -i(nformation output for saved "
      "restart dump)\n      -V (show "
      "compiler options and flags)\n      -s(tart  index region) dim0 [dim1] [dim2]\n      -e(nd   "
      " index region) dim0 [dim1] [dim2]\n      -b(egin  coordinate region) dim0 [dim1] [dim2]\n   "
      "   -f(inish coordinate region) dim0 [dim1] [dim2]\n",
      myname);
}
