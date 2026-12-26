/***********************************************************************
/
/  INTERPRET COMMAND-LINE OPTIONS
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness
/  date:       November, 2003
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "macros_and_parameters.h"
#include "global_data.h"

// function prototypes

void PrintUsage(char *myname);

/*
 * Parses command-line options and the input parameter file path for inits.
 * Handles -d (enables global debug) and -s <file> (heap-allocates
 * *SubGridParameterFile), then sets *ParameterFile to the sole remaining
 * positional argument. Returns SUCCESS or FAIL on bad flags; exits on bad argc.
 */
int InterpretCommandLine(int argc, char *argv[], char *myname, char *ParameterFile[],
                         char *SubGridParameterFile[]) {
  char c;

  while (--argc > 0 && (*++argv)[0] == '-')
    while ((c = *++argv[0]))
      switch (c) {
          // debug

        case 'd':
          debug = TRUE;
          break;

          // Subgrid parameter file

        case 's':
          if (--argc > 0) {
            const char *sub_arg = *++argv;
            const std::size_t sub_cap = std::strlen(sub_arg) + 1;
            *SubGridParameterFile = new char[sub_cap];
            enzo::copy_str(*SubGridParameterFile, sub_cap, sub_arg);
            while (*(argv[0] + 1))
              ++argv[0];
          } else {
            enzo::print(stderr, "{}: must specify subgrid parameter file\n", myname);
            return FAIL;
          }
          break;

          // Unknown

        default:
          enzo::print(stderr, "{}: unknown command-line option: -{}.\n", myname, c);
          return FAIL;

      }  // end of switch(c)

  // Error check for number of parameters, and set parameter file

  if (argc != 1) {
    PrintUsage(myname);
    exit(FAIL);
  }

  *ParameterFile = argv[0];

  return SUCCESS;
}

// Explain how to run the program

void PrintUsage(char *myname) {
  enzo::print(stderr,
              "usage: {} [options] param_file\n   options are:\n      -d(ebug)\n      -s(ubgrid) "
              "param_file\n",
              myname);
}
