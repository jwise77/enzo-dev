#ifndef ENZO_HYDRO_RK_HYDRO_MHD_RK2_COMMON_H_
#define ENZO_HYDRO_RK_HYDRO_MHD_RK2_COMMON_H_

#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "EOS.h"
#include "EnzoScratchPool.h"
#include "EnzoHydroStageCommon.h"

namespace enzo {
namespace rk {

// Shared CPU RK2 stage orchestration for RungeKutta2_{1st,2nd}Step and MHDRK2_{1st,2nd}Step.
// Allocates dU from ScratchScope, runs the 3D sweep + source terms + primitive update,
// falls back to zero-order LLF on failure, and updates max-density diagnostics on stage 2.
template <bool IsMHD, bool IsSecondStep, typename GridT>
Eint RunRK2StageCPU(GridT *g, Real *BaryonField[], Eint FieldType[], Eint NumberOfBaryonFields,
                    Eint GridRank, const Eint GridDimension[], Real dtFixed,
                    fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level, Real **Prim,
                    const char *stage_tag) {
  const Eint neq = IsMHD ? NEQ_MHD : NEQ_HYDRO;
  const Eint ntotal = neq + NSpecies + NColor;

  Eint size = 1;
  Eint activesize = 1;
  for (Eint dim = 0; dim < GridRank; ++dim) {
    size *= GridDimension[dim];
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);
  }

  enzo::ScratchScope scratch;
  Real **dU = scratch.alloc<Real *>(static_cast<std::size_t>(ntotal));
  Real *dU_buf = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(ntotal) *
                                            static_cast<std::size_t>(activesize));
  for (Eint field = 0; field < ntotal; ++field) {
    dU[field] = dU_buf + static_cast<std::size_t>(field) * static_cast<std::size_t>(activesize);
  }

  g->ReturnHydroRKPointers(Prim, true);

  Real MinimumSupportEnergyCoefficient = 0;
  if (UseMinimumPressureSupport && level == MaximumRefinementLevel) {
    if (g->SetMinimumSupport(MinimumSupportEnergyCoefficient) == FAIL) {
      ENZO_FAIL("Error in grid->SetMinimumSupport");
    }
  }

  const Real c1 = IsSecondStep ? static_cast<Real>(0.5) : static_cast<Real>(1.0);
  const Real c2 = IsSecondStep ? static_cast<Real>(0.5) : static_cast<Real>(1.0);

  auto eval_step = [&](Eint fallback) -> Eint {
    if constexpr (IsMHD) {
      if (g->MHD3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                   MinimumSupportEnergyCoefficient, fallback) == FAIL) {
        return FAIL;
      }
      g->MHDSourceTerms(dU, MinimumSupportEnergyCoefficient);
    } else {
      if (g->Hydro3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                     MinimumSupportEnergyCoefficient, fallback) == FAIL) {
        return FAIL;
      }
      g->SourceTerms(dU, MinimumSupportEnergyCoefficient);
    }
    return SUCCESS;
  };

  auto update_prim = [&]() -> Eint {
    if constexpr (IsMHD) {
      return g->UpdateMHDPrim(dU, c1, c2);
    } else {
      return g->UpdatePrim(dU, c1, c2);
    }
  };

  if (eval_step(0) == FAIL) {
    return FAIL;
  }

  if (update_prim() == FAIL) {
    enzo::print(stderr, "{}: Falling back to zero order\n", stage_tag);
    g->CopyOldBaryonFieldToBaryonField();
    for (Eint ns = neq; ns < ntotal; ++ns) {
      for (Eint n = 0; n < size; ++n) {
        Prim[ns][n] /= Prim[iden][n];
      }
    }
    g->ZeroFluxes(SubgridFluxes, NumberOfSubgrids);
    if (eval_step(1) == FAIL) {
      return FAIL;
    }
    if (update_prim() == FAIL) {
      enzo::print(stderr, "{}: Fallback failed, give up...\n", stage_tag);
      return FAIL;
    }
  }

  if constexpr (IsSecondStep) {
    enzo::hydro::UpdateMaxDensityDiagnostics(g, BaryonField, FieldType, NumberOfBaryonFields, size,
                                             scratch);
  }
  return SUCCESS;
}

inline Eint ComputeSpeciesRenormCount() noexcept {
  if (MixSpeciesAndColors) {
    return NSpecies + NColor;
  }
  if (NoMultiSpeciesButColors) {
    return NSpecies;
  }
  switch (MultiSpecies) {
    case 1:
      return 5;
    case 2:
      return 8;
    case 3:
      return 11;
    default:
      return 0;
  }
}

inline void UpdateAndRenormalizeSpecies(Real **Prim, Real **OldPrim, Real **dU, Eint neq,
                                        Eint activesize, const Eint GridDimension[],
                                        const Eint GridStartIndex[], const Eint GridEndIndex[],
                                        Real c1, Real c2, enzo::ScratchScope &scratch) {
  const Eint nspecies_renorm = ComputeSpeciesRenormCount();
  Real *D = nullptr;
  Real *sum = nullptr;
  const Real SmallX = 1e-20;

  if ((NSpecies + NColor) > 0) {
    D = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(activesize));
    sum = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(activesize));
  }

  for (Eint field = neq; field < neq + nspecies_renorm; ++field) {
    Eint n = 0;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
        Eint igrid = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n, ++igrid) {
          Prim[field][igrid] = c1 * OldPrim[field][igrid] +
                               (1 - c1) * Prim[field][igrid] * Prim[iden][igrid] +
                               c2 * dU[field][n];
          if (NoMultiSpeciesButColors != 1) {
            D[n] += Prim[field][igrid];
          }
        }
      }
    }
  }

  if (NoMultiSpeciesButColors != 1) {
    for (Eint field = neq; field < neq + nspecies_renorm; ++field) {
      Eint n = 0;
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
          Eint igrid = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n, ++igrid) {
            const Real val = (D[n] > Real(0.0)) ? (Prim[field][igrid] / D[n]) : SmallX;
            Prim[field][igrid] = enzo::min(Real(1.0), enzo::max(val, SmallX));
            sum[n] += Prim[field][igrid];
          }
        }
      }
    }

    for (Eint field = neq; field < neq + nspecies_renorm; ++field) {
      Eint n = 0;
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
          Eint igrid = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n, ++igrid) {
            if (sum[n] > Real(0.0)) {
              Prim[field][igrid] /= sum[n];
            }
          }
        }
      }
    }
  }
}

inline void ConvertSpeciesMassFractionsToDensity(Real **Prim, Eint neq, Eint size) {
  if (NoMultiSpeciesButColors == 1) {
    return;
  }
  for (Eint field = neq; field < neq + NSpecies + NColor; ++field) {
    for (Eint n = 0; n < size; ++n) {
      Prim[field][n] *= Prim[iden][n];
    }
  }
}

inline void AddCartesianDualEnergyPdV(Real *BaryonField[], Real **dU, Eint DensNum, Eint GENum,
                                      Eint Vel1Num, Eint Vel2Num, Eint Vel3Num, Eint GridRank,
                                      const Eint GridDimension[], const Eint GridStartIndex[],
                                      const Eint GridEndIndex[], FLOAT *CellWidth[], Real dtFixed,
                                      FLOAT a, Real min_coeff) {
  const FLOAT dtdx = 0.5 * dtFixed / CellWidth[0][0] / a;
  const FLOAT dtdy = (GridRank > 1) ? 0.5 * dtFixed / CellWidth[1][0] / a : 0.0;
  const FLOAT dtdz = (GridRank > 2) ? 0.5 * dtFixed / CellWidth[2][0] / a : 0.0;
  Real p = 0.0, h, cs, dpdrho, dpde;
  Eint n = 0;
  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n) {
        const Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        const Eint ip1 = igrid + 1;
        const Eint im1 = igrid - 1;
        const Eint jp1 = (GridRank > 1) ? i + GridDimension[0] * (j + 1 + k * GridDimension[1]) : 0;
        const Eint jm1 = (GridRank > 1) ? i + GridDimension[0] * (j - 1 + k * GridDimension[1]) : 0;
        const Eint kp1 =
            (GridRank > 2) ? i + GridDimension[0] * (j + (k + 1) * GridDimension[1]) : 0;
        const Eint km1 =
            (GridRank > 2) ? i + GridDimension[0] * (j + (k - 1) * GridDimension[1]) : 0;
        const Real divVdt = dtdx * (BaryonField[Vel1Num][ip1] - BaryonField[Vel1Num][im1]) +
                            dtdy * (BaryonField[Vel2Num][jp1] - BaryonField[Vel2Num][jm1]) +
                            dtdz * (BaryonField[Vel3Num][kp1] - BaryonField[Vel3Num][km1]);
        Real rho = BaryonField[DensNum][igrid];
        Real eint = enzo::max(BaryonField[GENum][igrid], min_coeff * rho);
        EOS(p, rho, eint, h, cs, dpdrho, dpde, EOSType, 2);
        dU[iEint][n] -= p * divVdt;
      }
    }
  }
}

inline void AddGravitySourceTerms(Real *BaryonField[], Real *AccelerationField[], Real **dU,
                                  Eint DensNum, Eint Vel1Num, Eint Vel2Num, Eint Vel3Num,
                                  Eint GridRank, const Eint GridDimension[],
                                  const Eint GridStartIndex[], const Eint GridEndIndex[],
                                  Real dtFixed) {
  Eint n = 0;
  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n) {
        const Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        const Real rho = BaryonField[DensNum][igrid];
        const Real gx = AccelerationField[0][igrid];
        const Real gy = (GridRank > 1) ? AccelerationField[1][igrid] : static_cast<Real>(0);
        const Real gz = (GridRank > 2) ? AccelerationField[2][igrid] : static_cast<Real>(0);
        const Real vx = BaryonField[Vel1Num][igrid];
        const Real vy = BaryonField[Vel2Num][igrid];
        const Real vz = BaryonField[Vel3Num][igrid];
        dU[iS1][n] += dtFixed * gx * rho;
        dU[iS2][n] += dtFixed * gy * rho;
        dU[iS3][n] += dtFixed * gz * rho;
        dU[iEtot][n] += dtFixed * rho * (gx * vx + gy * vy + gz * vz);
      }
    }
  }
}

inline void AddDrivingSourceTerms(Real *BaryonField[], Real **dU, Eint DensNum, Eint Vel1Num,
                                  Eint Vel2Num, Eint Vel3Num, Eint Drive1Num, Eint Drive2Num,
                                  Eint Drive3Num, const Eint GridDimension[],
                                  const Eint GridStartIndex[], const Eint GridEndIndex[],
                                  Real dtFixed) {
  Eint n = 0;
  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n) {
        const Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        const Real rho = BaryonField[DensNum][igrid];
        const Real drivex = BaryonField[Drive1Num][igrid];
        const Real drivey = BaryonField[Drive2Num][igrid];
        const Real drivez = BaryonField[Drive3Num][igrid];
        const Real vx = BaryonField[Vel1Num][igrid];
        const Real vy = BaryonField[Vel2Num][igrid];
        const Real vz = BaryonField[Vel3Num][igrid];

        dU[iS1][n] += dtFixed * rho * drivex * DrivingEfficiency;
        dU[iS2][n] += dtFixed * rho * drivey * DrivingEfficiency;
        dU[iS3][n] += dtFixed * rho * drivez * DrivingEfficiency;
        dU[iEtot][n] += dtFixed * rho *
                        (drivex * vx + drivey * vy + drivez * vz +
                         0.5 * dtFixed * (drivex * drivex + drivey * drivey + drivez * drivez)) *
                        DrivingEfficiency;
      }
    }
  }
}

inline void AddShearingBoxSourceTerms(Real *BaryonField[], Eint FieldType[],
                                      Eint NumberOfBaryonFields, Real **dU, Eint GridRank,
                                      const Eint GridDimension[], const Eint GridStartIndex[],
                                      const Eint GridEndIndex[], FLOAT *CellLeftEdge[],
                                      FLOAT *CellWidth[], Real dtFixed) {
  const Eint iden_field = FindField(Density, FieldType, NumberOfBaryonFields);
  const Eint ivx_field = FindField(Velocity1, FieldType, NumberOfBaryonFields);
  const Eint ivy_field = FindField(Velocity2, FieldType, NumberOfBaryonFields);
  const Eint ivz_field =
      (GridRank == 3) ? FindField(Velocity3, FieldType, NumberOfBaryonFields) : 0;

  const Eint indexNumbers[3] = {iS1, iS2, iS3};
  Real A[3] = {0, 0, 0};
  A[ShearingOtherDirection] = AngularVelocity;

  const Real lengthx = DomainRightEdge[0] - DomainLeftEdge[0];
  const Real lengthy = DomainRightEdge[1] - DomainLeftEdge[1];
  const Real lengthz =
      (GridRank == 3) ? (DomainRightEdge[2] - DomainLeftEdge[2]) : static_cast<Real>(0.0);

  Eint n = 0;
  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i, ++n) {
        const Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
        const Real rho = BaryonField[iden_field][igrid];
        FLOAT xPos[3];
        xPos[0] = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - lengthx / 2.0;
        xPos[1] = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - lengthy / 2.0;
        xPos[2] = (GridRank == 3) ? (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - lengthz / 2.0)
                                  : static_cast<FLOAT>(0);

        Real vels[3];
        vels[0] = BaryonField[ivx_field][igrid];
        vels[1] = BaryonField[ivy_field][igrid];
        vels[2] = (GridRank == 3) ? BaryonField[ivz_field][igrid] : static_cast<Real>(0);

        dU[indexNumbers[0]][n] -= dtFixed * 2.0 * rho * (A[1] * vels[2] - A[2] * vels[1]);
        dU[indexNumbers[1]][n] -= dtFixed * 2.0 * rho * (A[2] * vels[0] - A[0] * vels[2]);
        if (GridRank == 3) {
          dU[indexNumbers[2]][n] -= dtFixed * 2.0 * rho * (A[0] * vels[1] - A[1] * vels[0]);
        }

        dU[indexNumbers[ShearingBoundaryDirection]][n] += dtFixed * 2.0 * rho * VelocityGradient *
                                                          AngularVelocity * AngularVelocity *
                                                          xPos[ShearingBoundaryDirection];

        dU[iEtot][n] += dtFixed * 2.0 * rho * VelocityGradient * AngularVelocity * AngularVelocity *
                        xPos[ShearingBoundaryDirection] * vels[ShearingBoundaryDirection];
      }
    }
  }
}

template <bool IsMHD, typename GridT>
Eint AddSGSSourceTerms(GridT *g, Real *BaryonField[], Real **dU, Eint Vel1Num, Eint Vel2Num,
                       Eint Vel3Num, Eint B1Num, Eint B2Num, Eint B3Num, const char *caller) {
  if (SGSFilterWidth > 1.0) {
    if (g->SGSUtil_FilterFields() == FAIL) {
      enzo::print(stderr, "{}: Error in SGSUtil_FilterFields.\n", caller);
      return FAIL;
    }
    if (SGSNeedJacobians) {
      if (g->SGSUtil_ComputeJacobian(g->JacVel, g->FilteredFields[1], g->FilteredFields[2],
                                     g->FilteredFields[3]) == FAIL) {
        enzo::print(stderr, "{}: Error in SGSUtil_ComputeJacobian(Vel).\n", caller);
        return FAIL;
      }
      if constexpr (IsMHD) {
        if (g->SGSUtil_ComputeJacobian(g->JacB, g->FilteredFields[4], g->FilteredFields[5],
                                       g->FilteredFields[6]) == FAIL) {
          enzo::print(stderr, "{}: Error in SGSUtil_ComputeJacobian(B).\n", caller);
          return FAIL;
        }
      }
    }
    if (SGSNeedMixedFilteredQuantities) {
      if (g->SGSUtil_ComputeMixedFilteredQuantities() == FAIL) {
        enzo::print(stderr, "{}: Error in SGSUtil_ComputeMixedFilteredQuantities().\n", caller);
        return FAIL;
      }
    }
  } else {
    if (g->SGSUtil_ComputeJacobian(g->JacVel, BaryonField[Vel1Num], BaryonField[Vel2Num],
                                   BaryonField[Vel3Num]) == FAIL) {
      enzo::print(stderr, "{}: Error in SGSUtil_ComputeJacobian(Vel).\n", caller);
      return FAIL;
    }
    if constexpr (IsMHD) {
      if (g->SGSUtil_ComputeJacobian(g->JacB, BaryonField[B1Num], BaryonField[B2Num],
                                     BaryonField[B3Num]) == FAIL) {
        enzo::print(stderr, "{}: Error in SGSUtil_ComputeJacobian(B).\n", caller);
        return FAIL;
      }
    }
  }

  if (g->SGS_AddMomentumTerms(dU) == FAIL) {
    enzo::print(stderr, "{}: Error in SGS_AddMomentumTerms(dU).\n", caller);
    return FAIL;
  }
  if constexpr (IsMHD) {
    if (g->SGS_AddEMFTerms(dU) == FAIL) {
      enzo::print(stderr, "{}: Error in SGS_AddEMFTerms(dU).\n", caller);
      return FAIL;
    }
  }
  return SUCCESS;
}

inline Real EvalBarotropicTotalEnergy(Real rho, Real v2, Real b2_over_rho, Eint eos_type) {
  Real p = 0.0, eint = 0.0, h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0;
  EOS(p, rho, eint, h, cs, dpdrho, dpde, eos_type, 0);
  return eint + static_cast<Real>(0.5) * v2 + static_cast<Real>(0.5) * b2_over_rho;
}

inline void SyncDualEnergyPrimitive(Real rho, Real etot, Real eint_advected, Real v2,
                                    Real b2_over_rho, bool is_mhd, Real &eint_out, Real &etot_out,
                                    Real &eint1_out, Real &p_out, Real &cs_out) {
  Real h = 0.0, dpdrho = 0.0, dpde = 0.0;
  p_out = static_cast<Real>(0.0);
  cs_out = static_cast<Real>(0.0);
  const Real emin = (Gamma > static_cast<Real>(1.0))
                        ? (SmallT / (Mu * (Gamma - static_cast<Real>(1.0))))
                        : static_cast<Real>(0.0);
  eint1_out = etot - static_cast<Real>(0.5) * v2 - static_cast<Real>(0.5) * b2_over_rho;
  if (eint1_out > static_cast<Real>(0.0)) {
    EOS(p_out, rho, eint1_out, h, cs_out, dpdrho, dpde, EOSType, 2);
  }
  Real eint = eint_advected;
  const Real cs2 = cs_out * cs_out;
  if (cs2 > DualEnergyFormalismEta1 * v2 &&
      (!is_mhd || cs2 > DualEnergyFormalismEta1 * b2_over_rho) &&
      eint1_out > static_cast<Real>(0.5) * eint) {
    eint = eint1_out;
  }
  eint = enzo::max(eint, emin);
  eint_out = eint;
  etot_out = eint + static_cast<Real>(0.5) * v2 + static_cast<Real>(0.5) * b2_over_rho;
}

}  // namespace rk
}  // namespace enzo

#endif  // ENZO_HYDRO_RK_HYDRO_MHD_RK2_COMMON_H_
