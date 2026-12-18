/***********************************************************************
/
/  CALL 1D HYDRO & MHD RIEMANN LINE SOLVERS
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Unified HydroLine and MHDLine via HydroMHDLineTemplates.h
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "HydroMHDLineTemplates.h"

namespace {

inline Eint HydroHLLAdapter(Real **FluxLine, Real **priml, Real **primr, Real ** /*prim*/,
                            Eint ActiveSize) {
  return hll(FluxLine, priml, primr, ActiveSize);
}

inline Eint HydroHLLCAdapter(Real **FluxLine, Real **priml, Real **primr, Real ** /*prim*/,
                             Eint ActiveSize) {
  return hllc(FluxLine, priml, primr, ActiveSize);
}

inline Eint HydroLLFAdapter(Real **FluxLine, Real **priml, Real **primr, Real ** /*prim*/,
                            Eint ActiveSize) {
  return llf(FluxLine, priml, primr, ActiveSize);
}

}  // namespace

Eint HydroLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
               Real **FluxLine, Eint ActiveSize, Real /*dtdx*/, char direc, Eint /*ij*/,
               Eint /*ik*/, Eint fallback) {
  using enzo::rk::ReconKind;
  using enzo::rk::ReconstructAndSolveLine;

  if (fallback > 0) {
    if (ReconstructAndSolveLine<false, ReconKind::kZero, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, HydroLLFAdapter) ==
        FAIL) {
      enzo::print("HydroLine: LLF_Zero failed\n");
      return FAIL;
    }
    return SUCCESS;
  }

  if (RiemannSolver == HLL && ReconstructionMethod == PLM) {
    if (ReconstructAndSolveLine<false, ReconKind::kPLM, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, HydroHLLAdapter) ==
        FAIL) {
      enzo::print("HydroLine: HLL_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == LLF && ReconstructionMethod == PLM) {
    if (ReconstructAndSolveLine<false, ReconKind::kPLM, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, HydroLLFAdapter) ==
        FAIL) {
      enzo::print("HydroLine: LLF_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLLC && ReconstructionMethod == PLM) {
    if (ReconstructAndSolveLine<false, ReconKind::kPLM, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, HydroHLLCAdapter) ==
        FAIL) {
      enzo::print("HydroLine: HLLC_PLM failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLL && ReconstructionMethod == PPM) {
    if (ReconstructAndSolveLine<false, ReconKind::kPPM, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, HydroHLLAdapter) ==
        FAIL) {
      enzo::print("HydroLine: HLL_PPM failed\n");
      return FAIL;
    }
  } else {
    enzo::print("Hydro solver undefined\n");
    return FAIL;
  }

  return SUCCESS;
}

Eint MHDLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, Real /*dtdx*/, char direc, Eint /*jj*/, Eint /*kk*/,
             Eint fallback) {
  using enzo::rk::ReconKind;
  using enzo::rk::ReconstructAndSolveLine;

  if (fallback > 0) {
    if (ReconstructAndSolveLine<true, ReconKind::kZero, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, llf_mhd) == FAIL) {
      enzo::print("MHDLine: LLF_Zero_MHD failed\n");
      return FAIL;
    }
    return SUCCESS;
  }

  if (RiemannSolver == HLL && ReconstructionMethod == PLM) {
    if (ReconstructAndSolveLine<true, ReconKind::kPLM, true, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, hll_mhd) == FAIL) {
      enzo::print("MHDLine: HLL_PLM_MHD failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == LLF && ReconstructionMethod == PLM) {
    if (ReconstructAndSolveLine<true, ReconKind::kPLM, false, true>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, llf_mhd) == FAIL) {
      enzo::print("MHDLine: LLF_PLM_MHD failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLL && ReconstructionMethod == PPM) {
    if (ReconstructAndSolveLine<true, ReconKind::kPPM, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, hll_mhd) == FAIL) {
      enzo::print("MHDLine: HLL_PPM_MHD failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLLD && ReconstructionMethod == ZERO) {
    if (ReconstructAndSolveLine<true, ReconKind::kZero, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, hlld_mhd) == FAIL) {
      enzo::print("MHDLine: HLLD_Zero_MHD failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == HLLD && ReconstructionMethod == PLM) {
    if (ReconstructAndSolveLine<true, ReconKind::kPLM, true, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, hlld_mhd) == FAIL) {
      enzo::print("MHDLine: HLLD_PLM_MHD failed\n");
      return FAIL;
    }
  } else if (RiemannSolver == LLF && ReconstructionMethod == ZERO) {
    if (ReconstructAndSolveLine<true, ReconKind::kZero, false, false>(
            Prim, priml, primr, species, colors, FluxLine, ActiveSize, direc, llf_mhd) == FAIL) {
      enzo::print("MHDLine: LLF_Zero_MHD failed\n");
      return FAIL;
    }
  } else {
    enzo::print("MHD solver undefined\n");
    return FAIL;
  }

  return SUCCESS;
}
