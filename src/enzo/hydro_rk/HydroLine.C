/***********************************************************************
/
/  CALL 1D HYDRO SOLVER
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

Eint HLL_PLM(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik);
Eint HLL_PPM(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik);
Eint HLLC_PLM(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
              Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik);
Eint LLF_PLM(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik);
Eint LLF_Zero(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
              Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik);
double ReturnWallTime();

Eint HydroLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
               Real **FluxLine, Eint ActiveSize, Real dtdx, char direc, Eint ij, Eint ik,
               Eint fallback) {
  if (fallback > 0) {
    if (LLF_Zero(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, ij, ik) ==
        FAIL) {
      enzo::print("HydroLine: LLF_Zero failed\n");
      return FAIL;
    }
    return SUCCESS;
  }

  if (RiemannSolver == HLL && ReconstructionMethod == PLM) {
    if (HLL_PLM(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, ij, ik) == FAIL) {
      enzo::print("HydroLine: HLL_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == LLF && ReconstructionMethod == PLM) {
    if (LLF_PLM(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, ij, ik) == FAIL) {
      enzo::print("HydroLine: LLF_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLLC && ReconstructionMethod == PLM) {
    if (HLLC_PLM(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, ij, ik) ==
        FAIL) {
      enzo::print("HydroLine: HLLC_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLL && ReconstructionMethod == PPM) {
    if (HLL_PPM(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, ij, ik) == FAIL) {
      enzo::print("HydroLine: HLL_PPM failed\n");
      return FAIL;
    }
  } else {
    enzo::print("Hydro solver undefined\n");
    return FAIL;
  }

  return SUCCESS;
}
