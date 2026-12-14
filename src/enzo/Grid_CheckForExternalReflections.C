/***********************************************************************
/
/  GRID CLASS (COPY ZONES ALONG EXTERNAL BOUNDARY, IF REFLECTING BCs)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Alexei Kritsuk, September 2005
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

// This routine checks whether this grid touches external boundary(ies)
// and copies zones (if boundary conditions are reflecting).

#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

namespace {

struct ReflectFieldTable {
  Eint nfields = 0;
  Real sign[MAX_NUMBER_OF_BARYON_FIELDS];
};

}  // namespace

Eint grid::CheckForExternalReflections(boundary_type LeftFaceBoundaryCondition[],
                                       boundary_type RightFaceBoundaryCondition[]) {
  /* Return if this doesn't involve us. */

  if (MyProcessorNumber != ProcessorNumber || NumberOfBaryonFields <= 0)
    return SUCCESS;

  const Eint GhostZones = NumberOfGhostZones;
  Eint GridLeftOffset[MAX_DIMENSION] = {0, 0, 0};
  Eint GridRightOffset[MAX_DIMENSION] = {0, 0, 0};
  bool any_reflect = false;
  for (Eint dim = 0; dim < GridRank; dim++) {
    GridLeftOffset[dim] = enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
    GridRightOffset[dim] =
        enzo::nint((DomainRightEdge[dim] - GridRightEdge[dim]) / CellWidth[dim][0]);
    if ((LeftFaceBoundaryCondition[dim] == reflecting && GridLeftOffset[dim] < GhostZones) ||
        (RightFaceBoundaryCondition[dim] == reflecting && GridRightOffset[dim] < GhostZones)) {
      any_reflect = true;
    }
  }
  if (!any_reflect)
    return SUCCESS;

  const bool use_gpu = enzo::target::gpu_active() && (AccelerationHack == FALSE);
  Real *slab = nullptr;
  Eint field_stride = 0;
  if (AccelerationHack == FALSE) {
    if (use_gpu) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      slab = this->GetDeviceBaryonSlab();
      field_stride = this->GetBaryonFieldStride();
    } else {
      slab = this->GetBaryonSlabHost();
      field_stride = this->GetBaryonFieldStride();
    }
  }

  const Eint d0 = GridDimension[0];
  const Eint d1 = GridDimension[1];
  const Eint d2 = GridDimension[2];
  const Eint s0 = GridStartIndex[0];
  const Eint s1 = GridStartIndex[1];
  const Eint s2 = GridStartIndex[2];
  const Eint e0 = GridEndIndex[0];
  const Eint e1 = GridEndIndex[1];
  const Eint e2 = GridEndIndex[2];
  const Eint nbf = NumberOfBaryonFields;

  if (slab != nullptr && field_stride > 0) {
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = use_gpu;

    for (Eint dim = 0; dim < GridRank; dim++) {
      ReflectFieldTable tbl{};
      tbl.nfields = nbf;
      const Eint vel_field = (dim == 0) ? Velocity1 : ((dim == 1) ? Velocity2 : Velocity3);
      for (Eint f = 0; f < nbf; f++) {
        if (FieldType[f] == RaySegments) {
          tbl.sign[f] = Real(0.0);
        } else if (FieldType[f] == vel_field) {
          tbl.sign[f] = Real(-1.0);
        } else {
          tbl.sign[f] = Real(1.0);
        }
      }

      if (LeftFaceBoundaryCondition[dim] == reflecting && GridLeftOffset[dim] < GhostZones) {
        const Eint ng = GridStartIndex[dim] - GridLeftOffset[dim];
        if (ng > 0) {
          const Eint nface =
              (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
          const Eint total = nface * nbf;
          enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
            const Eint f = idx / nface;
            const Real sgn = tbl.sign[f];
            if (sgn == Real(0.0))
              return;
            const Eint rem = idx - f * nface;
            const std::size_t fbase =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(field_stride);
            if (dim == 0) {
              const Eint k = rem / (ng * d1);
              const Eint rem2 = rem - k * ng * d1;
              const Eint j = rem2 / ng;
              const Eint i = rem2 - j * ng;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst + static_cast<std::size_t>(2 * s0 - 1 - 2 * i);
              slab[dst] = sgn * slab[src];
            } else if (dim == 1) {
              const Eint k = rem / (d0 * ng);
              const Eint rem2 = rem - k * d0 * ng;
              const Eint j = rem2 / d0;
              const Eint i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst + static_cast<std::size_t>(2 * s1 - 1 - 2 * j) * d0;
              slab[dst] = sgn * slab[src];
            } else {
              const Eint k = rem / (d0 * d1);
              const Eint rem2 = rem - k * d0 * d1;
              const Eint j = rem2 / d0;
              const Eint i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst + static_cast<std::size_t>(2 * s2 - 1 - 2 * k) * d0 * d1;
              slab[dst] = sgn * slab[src];
            }
          });
        }
      }

      if (RightFaceBoundaryCondition[dim] == reflecting && GridRightOffset[dim] < GhostZones) {
        const Eint ng = GridDimension[dim] - GridEndIndex[dim] - 1 - GridRightOffset[dim];
        if (ng > 0) {
          const Eint nface =
              (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
          const Eint total = nface * nbf;
          enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
            const Eint f = idx / nface;
            const Real sgn = tbl.sign[f];
            if (sgn == Real(0.0))
              return;
            const Eint rem = idx - f * nface;
            const std::size_t fbase =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(field_stride);
            if (dim == 0) {
              const Eint k = rem / (ng * d1);
              const Eint rem2 = rem - k * ng * d1;
              const Eint j = rem2 / ng;
              const Eint i = rem2 - j * ng;
              const std::size_t dst = fbase + static_cast<std::size_t>(d0 - 1 - i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst - static_cast<std::size_t>(2 * (d0 - 1 - e0 - i) - 1);
              slab[dst] = sgn * slab[src];
            } else if (dim == 1) {
              const Eint k = rem / (d0 * ng);
              const Eint rem2 = rem - k * d0 * ng;
              const Eint j = rem2 / d0;
              const Eint i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(d1 - 1 - j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src =
                  dst - static_cast<std::size_t>(2 * (d1 - 1 - e1 - j) + 1) * d0;
              slab[dst] = sgn * slab[src];
            } else {
              const Eint k = rem / (d0 * d1);
              const Eint rem2 = rem - k * d0 * d1;
              const Eint j = rem2 / d0;
              const Eint i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(d2 - 1 - k) * d0 * d1;
              const std::size_t src =
                  dst - static_cast<std::size_t>(2 * (d2 - 1 - e2 - k) + 1) * d0 * d1;
              slab[dst] = sgn * slab[src];
            }
          });
        }
      }
    }
    return SUCCESS;
  }

  /* Fallback for non-slab legacy host grids */
  for (Eint dim = 0; dim < GridRank; dim++) {
    if (LeftFaceBoundaryCondition[dim] == reflecting && GridLeftOffset[dim] < GhostZones) {
      for (Eint field = 0; field < nbf; field++) {
        if (FieldType[field] == RaySegments)
          continue;
        Real Sign = Real(1.0);
        if ((dim == 0 && FieldType[field] == Velocity1) ||
            (dim == 1 && FieldType[field] == Velocity2) ||
            (dim == 2 && FieldType[field] == Velocity3)) {
          Sign = Real(-1.0);
        }
        if (dim == 0) {
          for (Eint i = 0; i < s0 - GridLeftOffset[0]; i++)
            for (Eint j = 0; j < d1; j++)
              for (Eint k = 0; k < d2; k++) {
                Real *idx = BaryonField[field] + i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx + (2 * s0 - 1 - 2 * i)));
              }
        } else if (dim == 1) {
          for (Eint j = 0; j < s1 - GridLeftOffset[1]; j++)
            for (Eint i = 0; i < d0; i++)
              for (Eint k = 0; k < d2; k++) {
                Real *idx = BaryonField[field] + i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx + (2 * s1 - 1 - 2 * j) * d0));
              }
        } else {
          for (Eint k = 0; k < s2 - GridLeftOffset[2]; k++)
            for (Eint i = 0; i < d0; i++)
              for (Eint j = 0; j < d1; j++) {
                Real *idx = BaryonField[field] + i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx + (2 * s2 - 1 - 2 * k) * d0 * d1));
              }
        }
      }
    }
    if (RightFaceBoundaryCondition[dim] == reflecting && GridRightOffset[dim] < GhostZones) {
      for (Eint field = 0; field < nbf; field++) {
        if (FieldType[field] == RaySegments)
          continue;
        Real Sign = Real(1.0);
        if ((dim == 0 && FieldType[field] == Velocity1) ||
            (dim == 1 && FieldType[field] == Velocity2) ||
            (dim == 2 && FieldType[field] == Velocity3)) {
          Sign = Real(-1.0);
        }
        if (dim == 0) {
          for (Eint i = 0; i < d0 - e0 - 1 - GridRightOffset[0]; i++)
            for (Eint j = 0; j < d1; j++)
              for (Eint k = 0; k < d2; k++) {
                Real *idx = BaryonField[field] + d0 - 1 - i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx - 2 * (d0 - 1 - e0 - i) + 1));
              }
        } else if (dim == 1) {
          for (Eint j = 0; j < d1 - e1 - 1 - GridRightOffset[1]; j++)
            for (Eint i = 0; i < d0; i++)
              for (Eint k = 0; k < d2; k++) {
                Real *idx = BaryonField[field] + i + (d1 - 1 - j) * d0 + k * d1 * d0;
                *idx = Sign * (*(idx - (2 * (d1 - 1 - e1 - j) + 1) * d0));
              }
        } else {
          for (Eint k = 0; k < d2 - e2 - 1 - GridRightOffset[2]; k++)
            for (Eint i = 0; i < d0; i++)
              for (Eint j = 0; j < d1; j++) {
                Real *idx = BaryonField[field] + i + j * d0 + (d2 - 1 - k) * d1 * d0;
                *idx = Sign * (*(idx - (2 * (d2 - 1 - e2 - k) + 1) * d0 * d1));
              }
        }
      }
    }
  }

  return SUCCESS;
}
