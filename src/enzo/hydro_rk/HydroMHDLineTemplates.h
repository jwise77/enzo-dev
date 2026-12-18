#ifndef ENZO_HYDRO_RK_HYDRO_MHD_LINE_TEMPLATES_H_
#define ENZO_HYDRO_RK_HYDRO_MHD_LINE_TEMPLATES_H_

#include <cstdint>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

Eint plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq);
Eint cons_plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq, char direc);
Eint ppm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq);
Eint plm_species(Real **prim, Eint is, Real **species, Real *flux0, Eint ActiveSize);
Eint plm_color(Real **prim, Eint is, Real **color, Real *flux0, Eint ActiveSize);

#ifdef ECUDA
void cuda_plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq,
              Real Theta_Limiter);
#endif

Eint hll(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize);
Eint hllc(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize);
Eint llf(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize);
Eint hll_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);
Eint hlld_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);
Eint llf_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);

namespace enzo {
namespace rk {

enum class ReconKind : std::uint8_t {
  kZero,
  kPLM,
  kPPM,
};

template <bool IsMHD, ReconKind Recon, bool AllowConsPLM, bool AllowCudaPLM, typename SolverFn>
Eint ReconstructAndSolveLine(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                             Real **FluxLine, Eint ActiveSize, char direc, SolverFn solver_fn) {
  const Eint neq = IsMHD ? NEQ_MHD : NEQ_HYDRO;
  const Eint idual = (DualEnergyFormalism) ? 1 : 0;
  const Eint neq_prim = neq - idual;

  if constexpr (Recon == ReconKind::kZero) {
    for (Eint field = 0; field < neq_prim; ++field) {
      for (Eint i = 0; i < ActiveSize + 1; ++i) {
        const Eint iprim = i + NumberOfGhostZones - 1;
        priml[field][i] = prim[field][iprim];
        primr[field][i] = prim[field][iprim + 1];
      }
    }
  } else if constexpr (Recon == ReconKind::kPLM) {
    bool did_cuda_plm = false;
#ifdef ECUDA
    if constexpr (AllowCudaPLM) {
      if (UseCUDA) {
        cuda_plm(prim, priml, primr, ActiveSize, 9, Theta_Limiter);
        did_cuda_plm = true;
      }
    }
#endif
    if (!did_cuda_plm) {
      if constexpr (AllowConsPLM) {
        if (ConservativeReconstruction == 1) {
          cons_plm(prim, priml, primr, ActiveSize, neq_prim, direc);
        } else {
          plm(prim, priml, primr, ActiveSize, neq_prim);
        }
      } else {
        if (plm(prim, priml, primr, ActiveSize, neq_prim) == FAIL) {
          return FAIL;
        }
      }
    }
  } else {
    if (ppm(prim, priml, primr, ActiveSize, neq_prim) == FAIL) {
      return FAIL;
    }
    for (Eint field = 0; field < neq_prim; ++field) {
      for (Eint i = 0; i < ActiveSize + 1; ++i) {
        priml[field][i] = priml[field][i + 1];
        primr[field][i] = primr[field][i + 1];
      }
    }
  }

  if (solver_fn(FluxLine, priml, primr, prim, ActiveSize) == FAIL) {
    return FAIL;
  }

  if constexpr (Recon == ReconKind::kZero) {
    if (NSpecies > 0) {
      for (Eint i = 0; i < ActiveSize + 1; ++i) {
        const Eint iprim = i + NumberOfGhostZones - 1;
        for (Eint field = 0; field < NSpecies; ++field) {
          species[field][i] = (FluxLine[iD][i] >= 0) ? prim[field + neq_prim][iprim]
                                                     : prim[field + neq_prim][iprim + 1];
        }
        Real sum = 0.0;
        for (Eint field = 0; field < NSpecies; ++field) {
          sum += species[field][i];
        }
        for (Eint field = 0; field < NSpecies; ++field) {
          species[field][i] /= sum;
        }
        for (Eint field = 0; field < NSpecies; ++field) {
          FluxLine[field + neq][i] = FluxLine[iD][i] * species[field][i];
        }
      }
    }
    if (NColor > 0) {
      for (Eint i = 0; i < ActiveSize + 1; ++i) {
        const Eint iprim = i + NumberOfGhostZones - 1;
        for (Eint field = 0; field < NColor; ++field) {
          colors[field][i] = (FluxLine[iD][i] >= 0) ? prim[field + neq_prim + NSpecies][iprim]
                                                    : prim[field + neq_prim + NSpecies][iprim + 1];
        }
        for (Eint field = 0; field < NColor; ++field) {
          FluxLine[field + neq + NSpecies][i] = FluxLine[iD][i] * colors[field][i];
        }
      }
    }
  } else {
    if (NSpecies > 0) {
      plm_species(prim, neq_prim, species, FluxLine[iD], ActiveSize);
      for (Eint field = neq; field < neq + NSpecies; ++field) {
        for (Eint i = 0; i < ActiveSize + 1; ++i) {
          FluxLine[field][i] = FluxLine[iD][i] * species[field - neq][i];
        }
      }
    }
    if (NColor > 0) {
      plm_color(prim, neq_prim, colors, FluxLine[iD], ActiveSize);
      for (Eint field = neq + NSpecies; field < neq + NSpecies + NColor; ++field) {
        for (Eint i = 0; i < ActiveSize + 1; ++i) {
          FluxLine[field][i] = FluxLine[iD][i] * colors[field - neq - NSpecies][i];
        }
      }
    }
  }

  return SUCCESS;
}

}  // namespace rk
}  // namespace enzo

#endif  // ENZO_HYDRO_RK_HYDRO_MHD_LINE_TEMPLATES_H_
