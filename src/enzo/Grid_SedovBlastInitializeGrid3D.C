/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR SEDOV BLAST WAVE TEST in 3D) 
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, March 2005.
/
/  PURPOSE: Sets the total energy in the initial explosion region
/           based on precomputed analytical 1D-spherical solution at 
/           time SedovBlastInitialTime. 
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <string>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoTableBroadcast.h"
#include "SedovBlastGlobalData.h"

/*
 * Initializes the 3D Sedov-Taylor blast wave grid from a precomputed 1D
 * spherical analytical profile file (SedovBlastFileName).
 *
 * Rank 0 reads the radial profile table and broadcasts it to all MPI ranks
 * before checking grid ownership; tabulated pressure and velocity are scaled
 * (2.0259759e-16 and 1.4233680e-8) to simulation code units, converted to
 * specific internal energy via Gamma - 1, and projected radially around the
 * origin (or active grid center if SedovBlastFullBox is set).
 * Residency: Collective MPI_Bcast requires all ranks to enter; host-only
 * field assignment after ownership check; requires GridRank == 3.
 */
int grid::SedovBlastInitializeGrid3D(const char *SedovBlastFileName) {
  if (GridRank != 3)
    ENZO_FAIL("GridRank != 3!\n");

  /* Read initial data file on rank 0 and broadcast to all ranks. */

  std::string file_text;
  if (!enzo::read_text_file_rank0_bcast(SedovBlastFileName, file_text)) {
    ENZO_VFAIL("Cannot open SedovBlast Initial Data File {}\n", SedovBlastFileName)
  }

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  enzo::MemoryLineReader reader(file_text);
  int nl = 0, nlines = 0;
  char line[MAX_LINE_LENGTH];
  if (!reader.getline(line, sizeof(line)))
    ERROR_MESSAGE;
  enzo::scan_values(line, nlines);
  if (debug)
    enzo::print("GSBIG: {} lines\n", nlines);
  if (!reader.getline(line, sizeof(line)))  // skip variable names
    ERROR_MESSAGE;
  Real *rad = new Real[nlines];
  Real *den = new Real[nlines];
  Real *pre = new Real[nlines];
  Real *vel = new Real[nlines];
  Real dummy;
  int idummy;
  while (reader.getline(line, sizeof(line))) {
    if (nl >= nlines)
      ERROR_MESSAGE;
    enzo::scan_values(line, idummy, idummy, idummy, rad[nl], vel[nl], den[nl], dummy, pre[nl]);

    /* Normalization corrections for Explosion Energy != 1.
       P ~ E, V ~ sqrt(E)
    */

    pre[nl] *= 2.0259759e-16;
    vel[nl] *= 1.4233680e-8;
    if (debug)
      enzo::print("{:g} {:g} {:g} {:g}\n", rad[nl], den[nl], pre[nl], vel[nl]);
    nl++;
  }

  if (nl != nlines)
    ERROR_MESSAGE;

  /* get prepared to "interpolate" */

  Real r0 = rad[0];
  Real dr = (rad[nlines - 1] - r0) / (nlines - 1);

  /* Set fields as a function of radius: x^2+y^2+z^2 = r^2. 
     To avoid interpolation here, provide as detailed initial data
     table as needed for the highest resolution subgrid.
   */

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  int index, jndex, kndex, i;
  Real zonex, zoney, zonez, radius;
  for (i = 0; i < size; i++) {
    index = i % GridDimension[0];
    jndex = (i - index) % (GridDimension[0] * GridDimension[1]);
    kndex = (i - index - jndex) / (GridDimension[0] * GridDimension[1]);
    jndex /= GridDimension[0];
    zonex = *(CellLeftEdge[0] + index) + 0.5 * (*(CellWidth[0] + index));
    zoney = *(CellLeftEdge[1] + jndex) + 0.5 * (*(CellWidth[1] + jndex));
    zonez = *(CellLeftEdge[2] + kndex) + 0.5 * (*(CellWidth[2] + kndex));
    if (SedovBlastFullBox) {
      zonex -= 0.5 * CellWidth[0][0] * (GridEndIndex[0] - GridStartIndex[0] + 1) + GridLeftEdge[0];
      zoney -= 0.5 * CellWidth[1][0] * (GridEndIndex[1] - GridStartIndex[1] + 1) + GridLeftEdge[1];
      zonez -= 0.5 * CellWidth[2][0] * (GridEndIndex[2] - GridStartIndex[2] + 1) + GridLeftEdge[2];
    }
    radius = sqrt(zonex * zonex + zoney * zoney + zonez * zonez);

    int num = enzo::nint((radius - r0) / dr);
    if (num >= 0 && num < nlines) {
      const Real inv_r = (radius > Real(0)) ? (Real(1) / radius) : Real(0);
      const Real e_int = pre[num] / den[num] / (Gamma - Real(1.0));
      enzo::init::WriteCellHydroMHDState(*this, hf, i, den[num], e_int, vel[num] * zonex * inv_r,
                                         vel[num] * zoney * inv_r, vel[num] * zonez * inv_r);
    }
  }

  /* clean up */

  delete[] rad;
  delete[] den;
  delete[] pre;
  delete[] vel;

  return SUCCESS;
}
