/***********************************************************************
/
/  INTERPRET COMMAND-LINE OPTIONS
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness
/  date:       November, 2003
/  modified2:  Stephen Skory
/  date        July, 2007
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "EnzoFormat.h"

// function prototypes

void PrintUsage(char *myname);

/*
 * Parses command-line flags and positional arguments for enzohop.
 * Reads -d (debug), -s (include stars, clearing *nostars), and -p (packed HDF,
 * clearing *nopacked), followed by HopDensityThreshold (overdensity threshold)
 * and *inputfilename (borrowed from argv). Returns 0 on success, 1 on an
 * unknown flag, or exits via PrintUsage if argc != 2.
 */
int InterpretCommandLine(int argc, char *argv[], char *myname, int *debug, int *nostars,
                         int *nopacked, char *inputfilename[], float *HopDensityThreshold) {
  char c;

  while (--argc > 0 && (*++argv)[0] == '-')
    while ((c = *++argv[0]))
      switch (c) {
          // debug

        case 'd':
          *debug = 1;
          break;

          // Include star particles

        case 's':
          *nostars = 0;
          enzo::print(stderr, "yes to stars set\n");
          break;

        case 'p':
          *nopacked = 0;
          enzo::print(stderr, "packed HDF set\n");
          break;

          // Unknown

        default:
          enzo::print(stderr, "{}: unknown command-line option: -{}.\n", myname, c);
          return 1;

      }  // end of switch(c)

  // Error check for number of parameters, and set parameter file

  if (argc != 2) {
    PrintUsage(myname);
    exit(1);
  }

  *HopDensityThreshold = atof(argv[0]);
  *inputfilename = argv[1];

  return 0;
}

// Explain how to run the program

void PrintUsage(char *myname) {
  enzo::print(stderr,
              "usage: {} [options] HopDensityThreshold enzo_restart_file\nexample: {} -p 80.0 "
              "data0100\n   options are:\n      -d(ebug)\n      -s (include stars, default is "
              "dm-only grouping)\n      -p (for packed HDF enzo files)\n",
              myname, myname);
}
