/***********************************************************************
/
/  COMPUTE 1D MHD FLUX
/
/  written by: Peng Wang
/  date:       June, 2007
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

Eint HLL_PLM_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                 Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk);
Eint LLF_PLM_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                 Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk);
Eint HLL_PPM_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                 Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk);
Eint HLLD_Zero_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                   Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk);
Eint HLLD_PLM_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                  Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk);
Eint LLF_Zero_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                  Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik);
double ReturnWallTime();

Eint MHDLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, Real dtdx, char direc, Eint jj, Eint kk,
             Eint fallback) {
  if (fallback > 0) {
    if (LLF_Zero_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLine: LLF_Zero failed\n");
      return FAIL;
    }
    return SUCCESS;
  }

  if (RiemannSolver == HLL && ReconstructionMethod == PLM) {
    if (HLL_PLM_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLineMHD: HLL_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == LLF && ReconstructionMethod == PLM) {
    if (LLF_PLM_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLineMHD: HLL_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLL && ReconstructionMethod == PPM) {
    if (HLL_PPM_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLineMHD: HLL_PPM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLLD && ReconstructionMethod == ZERO) {
    if (HLLD_Zero_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLineMHD: HLLD_Zero failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLLD && ReconstructionMethod == PLM) {
    if (HLLD_PLM_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLineMHD: HLLD_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == LLF && ReconstructionMethod == ZERO) {
    if (LLF_Zero_MHD(Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, jj, kk) ==
        FAIL) {
      enzo::print("HydroLine: LLF_Zero failed\n");
      return FAIL;
    }
  }

  else {
    enzo::print("MHD solver undefined\n");
    return FAIL;
    //throw(EnzoFatalException("MHD solver undefined.: " __FILE__));
  }

  return SUCCESS;
}
