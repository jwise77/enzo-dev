/***********************************************************************
/
/  PER-GRID HOST ENTRYPOINTS FOR RK2 HYDRO/MHD SOLVER & FLUX HELPERS
/
/  PURPOSE:
/    Pure host TU delegating RungeKutta2_{1st,2nd}Step and
/    MHDRK2_{1st,2nd}Step to grid::SolveRK2_Batch, and implementing
/    ReturnHydroRKPointers, ReturnOldHydroRKPointers, and ZeroFluxes
/    (device-slab-aware).
/
************************************************************************/

#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoDevicePool.h"
#include "EnzoGridContext.h"
#include "EnzoHydroStageCommon.h"
#include "EnzoTiming.h"
#include "rk/RkTypes.h"

namespace {

int ReturnHydroRKPointersImpl(grid &g, Real *const *Fields, Real **Prim, bool ReturnMassFractions) {
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = (HydroMethod == MHD_RK);
  opts.require_phi_for_mhd_rk = (HydroMethod == MHD_RK);
  opts.include_cr = true;
  opts.include_species = true;
  opts.include_colours = true;
  opts.include_units = false;

  const auto ctx = g.BuildPhysicsContext(opts);

  const bool is_mhd = (HydroMethod == MHD_RK);
  const auto eq = enzo::rk::make_rk_eq_layout(is_mhd, DualEnergyFormalism != 0, CRModel != 0);
  int nfield = eq.neq;

  Prim[eq.iden] = Fields[ctx.hydro.Dens];
  Prim[eq.ivx] = Fields[ctx.hydro.Vel1];
  Prim[eq.ivy] = (ctx.hydro.Vel2 >= 0) ? Fields[ctx.hydro.Vel2] : NULL;
  Prim[eq.ivz] = (ctx.hydro.Vel3 >= 0) ? Fields[ctx.hydro.Vel3] : NULL;
  Prim[eq.ietot] = Fields[ctx.hydro.TE];
  if (DualEnergyFormalism) {
    Prim[eq.ieint] = Fields[ctx.hydro.GE];
  }

  if (is_mhd) {
    Prim[eq.iBx] = Fields[ctx.mhd.B1];
    Prim[eq.iBy] = Fields[ctx.mhd.B2];
    Prim[eq.iBz] = Fields[ctx.mhd.B3];
    Prim[eq.iPhi] = Fields[ctx.mhd.Phi];
    if (CRModel && eq.iCR >= 0) {
      Prim[eq.iCR] = Fields[ctx.hydro.CR];
    }
  }

  if (MultiSpecies) {
    Prim[nfield++] = Fields[ctx.species.HI];
    Prim[nfield++] = Fields[ctx.species.HII];
    Prim[nfield++] = Fields[ctx.species.HeI];
    Prim[nfield++] = Fields[ctx.species.HeII];
    Prim[nfield++] = Fields[ctx.species.HeIII];
    if (MultiSpecies > 1) {
      Prim[nfield++] = Fields[ctx.species.HM];
      Prim[nfield++] = Fields[ctx.species.H2I];
      Prim[nfield++] = Fields[ctx.species.H2II];
    }
    if (MultiSpecies > 2) {
      Prim[nfield++] = Fields[ctx.species.DI];
      Prim[nfield++] = Fields[ctx.species.DII];
      Prim[nfield++] = Fields[ctx.species.HDI];
    }
  }

  if (ctx.colours.Metal != -1) {
    Prim[nfield++] = Fields[ctx.colours.Metal];
    if (StarMakerTypeIaSNe) {
      Prim[nfield++] = Fields[ctx.colours.MetalIa];
    }
    if (StarMakerTypeIISNeMetalField) {
      Prim[nfield++] = Fields[ctx.colours.MetalII];
    }
    if (MultiMetals || TestProblemData.MultiMetals) {
      Prim[nfield++] = Fields[ctx.colours.Metal + 1];
      Prim[nfield++] = Fields[ctx.colours.Metal + 2];
    }
  }

  if (ctx.colours.SNColour != -1) {
    Prim[nfield++] = Fields[ctx.colours.SNColour];
  }

  if (ReturnMassFractions) {
    for (int n = eq.neq; n < nfield; ++n) {
      for (int i = 0; i < ctx.size; ++i) {
        Prim[n][i] /= Prim[eq.iden][i];
      }
    }
  }

  return SUCCESS;
}

}  // namespace

int grid::ReturnHydroRKPointers(Real **Prim, bool ReturnMassFractions) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  return ReturnHydroRKPointersImpl(*this, BaryonField, Prim, ReturnMassFractions);
}

int grid::ReturnOldHydroRKPointers(Real **Prim, bool ReturnMassFractions) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  this->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadWrite);
  return ReturnHydroRKPointersImpl(*this, OldBaryonField, Prim, ReturnMassFractions);
}

void grid::ZeroFluxes(fluxes *SubgridFluxes[], int NumberOfSubgrids) {
  if (ProcessorNumber != MyProcessorNumber || SubgridFluxes == nullptr) {
    return;
  }

  enzo::device_pool::ScopedBatchZero batch_zero;
  for (int subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
    fluxes *sf = SubgridFluxes[subgrid];
    if (sf == nullptr) {
      continue;
    }
    if (sf->FluxDeviceSlab != nullptr && sf->FluxSlabBytes > 0) {
      enzo::device_pool::zero_device_slab(sf->FluxDeviceSlab, sf->FluxSlabBytes);
      sf->FluxDeviceValid = true;
    }
    if (sf->LeftFluxes[0][0] == nullptr) {
      sf->FluxHostValid = false;
      continue;
    }
    for (int flux = 0; flux < GridRank; ++flux) {
      int fluxsize = 1;
      for (int j = 0; j < GridRank; ++j) {
        fluxsize *= sf->LeftFluxEndGlobalIndex[flux][j] - sf->LeftFluxStartGlobalIndex[flux][j] + 1;
      }
      for (int field = 0; field < NumberOfBaryonFields; ++field) {
        for (int n = 0; n < fluxsize; ++n) {
          sf->LeftFluxes[field][flux][n] = Real(0.0);
          sf->RightFluxes[field][flux][n] = Real(0.0);
        }
      }
    }
    sf->FluxHostValid = true;
  }
  batch_zero.flush();
}

int grid::RungeKutta2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                              ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;
  const bool prefer_dev = enzo::target::gpu_active() && (UseSGSModel == 0);
  enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                            NumberOfBaryonFields, prefer_dev);
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  return grid::SolveRK2_Batch(&self, 1, /*stage=*/0, level, &NumberOfSubgrids, &sf,
                              static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
}

int grid::RungeKutta2_2ndStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                              ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  return grid::SolveRK2_Batch(&self, 1, /*stage=*/1, level, &NumberOfSubgrids, &sf,
                              static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
}

int grid::MHDRK2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                         ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  TIMER_START("MHDRK2");
  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;
  const bool prefer_dev =
      enzo::target::gpu_active() && (UseSGSModel == 0) && (UseMagneticSupernovaFeedback == 0);
  enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                            NumberOfBaryonFields, prefer_dev);
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  const int ret =
      grid::SolveRK2_Batch(&self, 1, /*stage=*/0, level, &NumberOfSubgrids, &sf,
                           static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
  TIMER_STOP("MHDRK2");
  return ret;
}

int grid::MHDRK2_2ndStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                         ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  TIMER_START("MHDRK2");
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  const int ret =
      grid::SolveRK2_Batch(&self, 1, /*stage=*/1, level, &NumberOfSubgrids, &sf,
                           static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
  TIMER_STOP("MHDRK2");
  return ret;
}

void grid::UpdateMaxDensityDiagnosticsHost(enzo::ScratchScope &scratch) {
  enzo::hydro::UpdateMaxDensityDiagnostics(this, BaryonField, FieldType, NumberOfBaryonFields,
                                           this->GetGridSize(), scratch);
}
