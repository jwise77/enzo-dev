/***********************************************************************
/
/  GRID CLASS (PROJECT SOLUTION IN CURRENT GRID TO PARENT GRID
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  NOTE: This routine assumes that the parent and current grids have the
/        same baryon fields.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "fortran.def"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                    Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                    Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                    Eint *dstart3, Eint *rstart1, Eint *rstart2, Eint *rstart3,
                                    Eint *rend1, Eint *rend2, Eint *rend3);
Eint MakeFieldConservative(field_type field);

namespace {

struct ProjFieldFlags {
  Eint nfields = 0;
  Eint no_interp[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_ray_seg[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_conservative[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint skip_x[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint skip_y[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint skip_z[MAX_NUMBER_OF_BARYON_FIELDS];
};

}  // namespace

Eint grid::ProjectSolutionToParentGrid(grid &ParentGrid) {
  /* Return if this doesn't involve us. */

  if (ParentGrid.CommunicationMethodShouldExit(this) || NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("ProjectSolutionToParentGrid (before)");

  /* declarations */

  Eint i, j, k, dim, field, One = 1, Zero = 0, skipi, skipj, skipk;
  Eint ParentStartIndex[MAX_DIMENSION], ParentDim[MAX_DIMENSION], ParentEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Dim[MAX_DIMENSION];

  /* compute size of current grid fields */

  Eint Size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    Size *= GridDimension[dim];
    ParentDim[dim] = ParentGrid.GridDimension[dim];
    Dim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
  }

  /* set values that are needed for triply-nested loops. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentDim[dim] = 1;
    ParentStartIndex[dim] = 0;
    ParentEndIndex[dim] = 0;
    Dim[dim] = 1;
  }

  /* compute refinement factor */

  ParentGrid.ComputeRefinementFactors(this, Refinement);

  /* compute the offset (in parent grid index units) from the edge of the
     parent grid to the beginning of the active region in this grid. */

  for (dim = 0; dim < GridRank; dim++) {
    if (GridLeftEdge[dim] >= ParentGrid.GridRightEdge[dim] ||
        GridRightEdge[dim] <= ParentGrid.GridLeftEdge[dim])
      return SUCCESS;
    ParentStartIndex[dim] = enzo::nint((GridLeftEdge[dim] - ParentGrid.GridLeftEdge[dim]) /
                                       (ParentGrid.CellWidth[dim][0])) +
                            ParentGrid.GridStartIndex[dim];
    ParentEndIndex[dim] = ParentStartIndex[dim] + Dim[dim] / Refinement[dim] - 1;
  }

  /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.\n");
  }

  /* Compute the ratio Volume[ThisGridCell]/Volume[ParentCell]. */

  Real RelativeVolume = 1.0;
  for (dim = 0; dim < GridRank; dim++)
    RelativeVolume /= Real(Refinement[dim]);

  if (enzo::target::gpu_active() && !UseMHDCT) {
    ProjFieldFlags pf{};
    pf.nfields = NumberOfBaryonFields;
    for (field = 0; field < NumberOfBaryonFields; field++) {
      pf.no_interp[field] = FieldTypeNoInterpolate(FieldType[field]) ? 1 : 0;
      pf.is_ray_seg[field] = (FieldType[field] == RaySegments) ? 1 : 0;
      pf.is_conservative[field] = MakeFieldConservative(FieldType[field]) ? 1 : 0;
      pf.skip_x[field] =
          (HydroMethod == Zeus_Hydro && FieldType[field] == Velocity1) ? Refinement[0] : 1;
      pf.skip_y[field] =
          (HydroMethod == Zeus_Hydro && FieldType[field] == Velocity2) ? Refinement[1] : 1;
      pf.skip_z[field] =
          (HydroMethod == Zeus_Hydro && FieldType[field] == Velocity3) ? Refinement[2] : 1;
    }

    const Eint pnx = ParentEndIndex[0] - ParentStartIndex[0] + 1;
    const Eint pny = ParentEndIndex[1] - ParentStartIndex[1] + 1;
    const Eint pnz = ParentEndIndex[2] - ParentStartIndex[2] + 1;
    const Eint pbox = pnx * pny * pnz;
    const Eint pplane = pnx * pny;
    const Eint r0 = (GridRank > 0) ? Refinement[0] : 1;
    const Eint r1 = (GridRank > 1) ? Refinement[1] : 1;
    const Eint r2 = (GridRank > 2) ? Refinement[2] : 1;
    const Eint gd0 = GridDimension[0];
    const Eint gd1 = GridDimension[1];
    const Eint gs0 = GridStartIndex[0];
    const Eint gs1 = GridStartIndex[1];
    const Eint gs2 = GridStartIndex[2];
    const Eint nbf = NumberOfBaryonFields;

    if (ProcessorNumber == MyProcessorNumber && ParentGrid.ProcessorNumber == MyProcessorNumber) {
      /* 100% D2D local projection: child stays kReadOnly! */
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      ParentGrid.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      const Real *d_child = this->GetDeviceBaryonSlab();
      Real *d_parent = ParentGrid.GetDeviceBaryonSlab();
      const Eint c_stride = this->GetBaryonFieldStride();
      const Eint p_stride = ParentGrid.GetBaryonFieldStride();
      const Eint pd0 = ParentDim[0];
      const Eint pd1 = ParentDim[1];
      const Eint ps0 = ParentStartIndex[0];
      const Eint ps1 = ParentStartIndex[1];
      const Eint ps2 = ParentStartIndex[2];
      const Eint dens_f = DensNum;
      const Real rel_vol = RelativeVolume;
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;

      /* Pass 1: accumulate conserved (rho*q on the fly) or primitive coarse cells. */
      enzo::exec::parallel_for_1d(nbf * pbox, pol, [=](Eint idx) {
        const Eint f = idx / pbox;
        if (pf.no_interp[f] && !pf.is_ray_seg[f])
          return;
        const Eint rem = idx - f * pbox;
        const Eint pk = rem / pplane;
        const Eint rem2 = rem - pk * pplane;
        const Eint pj = rem2 / pnx;
        const Eint p_i = rem2 - pj * pnx;
        const std::size_t pidx =
            static_cast<std::size_t>(f) * static_cast<std::size_t>(p_stride) +
            (static_cast<std::size_t>(pk + ps2) * static_cast<std::size_t>(pd1) +
             static_cast<std::size_t>(pj + ps1)) *
                static_cast<std::size_t>(pd0) +
            static_cast<std::size_t>(p_i + ps0);
        if (pf.is_ray_seg[f]) {
          d_parent[pidx] = Real(0.0);
          return;
        }
        const Eint sx = pf.skip_x[f];
        const Eint sy = pf.skip_y[f];
        const Eint sz = pf.skip_z[f];
        const Real w = rel_vol * static_cast<Real>(sx * sy * sz);
        const bool is_cons = (pf.is_conservative[f] != 0);
        const std::size_t cbase = static_cast<std::size_t>(f) * static_cast<std::size_t>(c_stride);
        const std::size_t rbase =
            static_cast<std::size_t>(dens_f) * static_cast<std::size_t>(c_stride);
        Real acc = Real(0.0);
        for (Eint kk = 0; kk < r2; kk += sz) {
          const Eint ck = gs2 + pk * r2 + kk;
          for (Eint jj = 0; jj < r1; jj += sy) {
            const Eint cj = gs1 + pj * r1 + jj;
            const std::size_t crow = (static_cast<std::size_t>(ck) * static_cast<std::size_t>(gd1) +
                                      static_cast<std::size_t>(cj)) *
                                     static_cast<std::size_t>(gd0);
            for (Eint ii = 0; ii < r0; ii += sx) {
              const std::size_t ci = crow + static_cast<std::size_t>(gs0 + p_i * r0 + ii);
              const Real val = d_child[cbase + ci];
              acc += is_cons ? (val * d_child[rbase + ci] * w) : (val * w);
            }
          }
        }
        d_parent[pidx] = acc;
      });

      /* Pass 2: divide conservative parent fields by projected density. */
      enzo::exec::parallel_for_1d(nbf * pbox, pol, [=](Eint idx) {
        const Eint f = idx / pbox;
        if (!pf.is_conservative[f])
          return;
        const Eint rem = idx - f * pbox;
        const Eint pk = rem / pplane;
        const Eint rem2 = rem - pk * pplane;
        const Eint pj = rem2 / pnx;
        const Eint p_i = rem2 - pj * pnx;
        const std::size_t cell =
            (static_cast<std::size_t>(pk + ps2) * static_cast<std::size_t>(pd1) +
             static_cast<std::size_t>(pj + ps1)) *
                static_cast<std::size_t>(pd0) +
            static_cast<std::size_t>(p_i + ps0);
        const Real rho_c =
            d_parent[static_cast<std::size_t>(dens_f) * static_cast<std::size_t>(p_stride) + cell];
        d_parent[static_cast<std::size_t>(f) * static_cast<std::size_t>(p_stride) + cell] /= rho_c;
      });

      /* Pass 3: restore DualEnergyFormalism consistency in projected parent box. */
      if (DualEnergyFormalism) {
        const Eint rank = GridRank;
        const bool use_mhd = (UseMHD != 0);
        const Eint ge_f = GENum;
        const Eint te_f = TENum;
        const Eint v1_f = Vel1Num;
        const Eint v2_f = Vel2Num;
        const Eint v3_f = Vel3Num;
        const Eint b1_f = B1Num;
        const Eint b2_f = B2Num;
        const Eint b3_f = B3Num;
        enzo::exec::parallel_for_1d(pbox, pol, [=](Eint rem) {
          const Eint pk = rem / pplane;
          const Eint rem2 = rem - pk * pplane;
          const Eint pj = rem2 / pnx;
          const Eint pi = rem2 - pj * pnx;
          const std::size_t cell =
              (static_cast<std::size_t>(pk + ps2) * static_cast<std::size_t>(pd1) +
               static_cast<std::size_t>(pj + ps1)) *
                  static_cast<std::size_t>(pd0) +
              static_cast<std::size_t>(pi + ps0);
          const Real rho = d_parent[static_cast<std::size_t>(dens_f) * p_stride + cell];
          const Real ge = d_parent[static_cast<std::size_t>(ge_f) * p_stride + cell];
          const Real vx = d_parent[static_cast<std::size_t>(v1_f) * p_stride + cell];
          const Real vy =
              (rank > 1) ? d_parent[static_cast<std::size_t>(v2_f) * p_stride + cell] : Real(0.0);
          const Real vz =
              (rank > 2) ? d_parent[static_cast<std::size_t>(v3_f) * p_stride + cell] : Real(0.0);
          const Real bx =
              use_mhd ? d_parent[static_cast<std::size_t>(b1_f) * p_stride + cell] : Real(0.0);
          const Real by =
              use_mhd ? d_parent[static_cast<std::size_t>(b2_f) * p_stride + cell] : Real(0.0);
          const Real bz =
              use_mhd ? d_parent[static_cast<std::size_t>(b3_f) * p_stride + cell] : Real(0.0);
          d_parent[static_cast<std::size_t>(te_f) * p_stride + cell] =
              enzo::eos::restore_total_energy(ge, rho, vx, vy, vz, bx, by, bz, rank, use_mhd);
        });
      }

#ifdef TRANSFER
      if (this->RTFieldsDirty || this->HasRadiation)
        ParentGrid.MarkRTFieldsDirty();
      if (this->kdissH2IDirty || this->kdissH2IActiveNonZero)
        ParentGrid.MarkKdissH2IDirty();
#endif
      ParentGrid.DebugCheck("ProjectSolutionToParentGrid (Parent, after)");
      return SUCCESS;
    }

    /* Cross-rank parent: ensure host coherency on whichever side we own. */
    if (ProcessorNumber == MyProcessorNumber) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    if (ParentGrid.ProcessorNumber == MyProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      ParentGrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
  } else if (enzo::target::gpu_active()) {
    if (ProcessorNumber == MyProcessorNumber) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    if (ParentGrid.ProcessorNumber == MyProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      ParentGrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
  }

  /* Multiply all fields by the density to get conserved quantities. */

  if (ProcessorNumber == MyProcessorNumber)
    for (field = 0; field < NumberOfBaryonFields; field++)
      if (MakeFieldConservative(FieldType[field]))
        FORTRAN_NAME(mult3d)(BaryonField[DensNum], BaryonField[field], &Size, &One, &One, &Size,
                             &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero);

  /* Allocate Parent temps if it is in another processor. */

  if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
    Eint ParentSize = 1;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      ParentStartIndex[dim] = 0;
      ParentDim[dim] = Dim[dim] / Refinement[dim];
      ParentEndIndex[dim] = ParentDim[dim] - 1;
      ParentSize *= ParentDim[dim];
    }
    for (field = 0; field < NumberOfBaryonFields; field++) {
      ParentGrid.FreeBaryonFieldSlot(field);
      ParentGrid.BaryonField[field] = new Real[ParentSize];
    }
  }

  /* For each field, zero the appropriate parental zones. */

  Eint i1, j1, k1, pindex, gindex;
  if (ProcessorNumber == MyProcessorNumber)
    for (field = 0; field < NumberOfBaryonFields; field++) {
      // Do not zero out fields that won't be projected to parent.
      if (FieldType[field] != RaySegments)
        if (FieldTypeNoInterpolate(FieldType[field]) == TRUE)
          continue;
      for (k = ParentStartIndex[2]; k <= ParentEndIndex[2]; k++)
        for (j = ParentStartIndex[1]; j <= ParentEndIndex[1]; j++) {
          pindex = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];
          for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, pindex++)
            ParentGrid.BaryonField[field][pindex] = 0.0;
        }
    }
  /* For each field, accumulate it's conserved quantities in the parent
     grid. */

  if (ProcessorNumber == MyProcessorNumber) {
    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (FieldTypeNoInterpolate(FieldType[field]) == TRUE)
        continue;
      skipi = skipj = skipk = 1;
      Real weight = RelativeVolume;
      if (HydroMethod == Zeus_Hydro) {
        if (FieldType[field] == Velocity1)
          skipi = Refinement[0];
        if (FieldType[field] == Velocity2)
          skipj = Refinement[1];
        if (FieldType[field] == Velocity3)
          skipk = Refinement[2];
      }
      if (skipi * skipj * skipk != 1)
        weight *= Real(skipi * skipj * skipk);
      for (k = 0; k < Dim[2]; k += skipk) {
        k1 = k / Refinement[2];
        for (j = 0; j < Dim[1]; j += skipj) {
          j1 = j / Refinement[1];

          pindex = (0 + ParentStartIndex[0]) + (j1 + ParentStartIndex[1]) * ParentDim[0] +
                   (k1 + ParentStartIndex[2]) * ParentDim[0] * ParentDim[1];

          gindex = 0 + GridStartIndex[0] + (j + GridStartIndex[1]) * GridDimension[0] +
                   (k + GridStartIndex[2]) * GridDimension[0] * GridDimension[1];

          for (i = 0; i < Dim[0]; i += skipi) {
            i1 = i / Refinement[0];
            ParentGrid.BaryonField[field][pindex + i1] += BaryonField[field][gindex + i] * weight;
          }
        }
      }
    }

    if (UseMHDCT == TRUE) {
      if (MHD_ProjectE == TRUE) {
        Eint MHDeDim[3][3], MHDeParentDim[3][3], MHDeParentSize[3] = {1, 1, 1};
        Real RefineInv;
        for (field = 0; field < 3; field++) {
          for (dim = 0; dim < 3; dim++) {
            MHDeDim[field][dim] = Dim[dim] + ((field == dim) ? 0 : 1);
            MHDeParentDim[field][dim] = ParentDim[dim] + ((field == dim) ? 0 : 1);
            MHDeParentSize[field] *= MHDeParentDim[field][dim];
          }

          if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
            if (ParentGrid.ElectricField[field] != NULL) {
              //             fprintf(stderr,"ProjectSolution: ElectricField not null where it should be.\n");
              //             fprintf(stderr,"Find out why, and where.\n");
              ParentGrid.FreeElectricFieldSlot(field);
            }
            ParentGrid.ElectricField[field] = new Real[MHDeParentSize[field]];
          }

          for (k = ParentStartIndex[2]; k <= ParentEndIndex[2] + ((field == 2) ? 0 : 1); k++)
            for (j = ParentStartIndex[1]; j <= ParentEndIndex[1] + ((field == 1) ? 0 : 1); j++)
              for (i = ParentStartIndex[0]; i <= ParentEndIndex[0] + ((field == 0) ? 0 : 1); i++) {
                pindex = i + MHDeParentDim[field][0] * (j + MHDeParentDim[field][1] * k);
                if (pindex >= MHDeParentSize[field])
                  ENZO_FAIL("ProjectSolutionToParentGrid: Memory Violation.\n");
                ParentGrid.ElectricField[field][pindex] = 0.0;
              }

        }  //field

        //Now do the actual projection
        //Since the Parent and Subgrid electric fields are co-located along one axis,
        //we skip the interspacing points when doing the projection.

        for (field = 0; field < 3; field++) {
          RefineInv = 1.0 / Refinement[field];
          for (k = 0; k < MHDeDim[field][2]; k += ((field == 2) ? 1 : Refinement[2])) {
            k1 = k / Refinement[2];
            for (j = 0; j < MHDeDim[field][1]; j += ((field == 1) ? 1 : Refinement[1])) {
              j1 = j / Refinement[1];

              pindex =
                  0 + ParentStartIndex[0] + (j1 + ParentStartIndex[1]) * MHDeParentDim[field][0] +
                  (k1 + ParentStartIndex[2]) * MHDeParentDim[field][1] * MHDeParentDim[field][0];

              gindex = 0 + GridStartIndex[0] + (j + GridStartIndex[1]) * ElectricDims[field][0] +
                       (k + GridStartIndex[2]) * ElectricDims[field][1] * ElectricDims[field][0];

              //Note that we use AvgElectricField on the subgrid, but ElectricField on the
              //Parent.  This is because Parent.ElectricField must reflect the time structure
              //of the subgrid advance.

              for (i = 0; i < MHDeDim[field][0]; i += ((field == 0) ? 1 : Refinement[0])) {
                i1 = i / Refinement[0];
                if (pindex + i1 >= MHDeParentSize[field])
                  ENZO_FAIL("ProjectSolutionToParentGrid: Memory Violation 2\n");
                ParentGrid.ElectricField[field][pindex + i1] +=
                    AvgElectricField[field][gindex + i] * RefineInv;
              }  //i

            }  //j
          }  //k
        }  //field

      }  //MHD_ProjectE

      if (MHD_ProjectB == TRUE) {
        enzo::print(stderr, "PROJB my proc {} parent proc {}\n", MyProcessorNumber,
                    ParentGrid.ReturnProcessorNumber());
        Eint MHDDim[3][3], MHDParentDim[3][3], MHDParentSize[3] = {1, 1, 1};

        for (field = 0; field < 3; field++) {
          for (dim = 0; dim < 3; dim++) {
            MHDDim[field][dim] = Dim[dim] + MHDAdd[field][dim];
            MHDParentDim[field][dim] = ParentDim[dim] + MHDAdd[field][dim];
            MHDParentSize[field] *= MHDParentDim[field][dim];
          }
          if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
            enzo::print(stderr, "allocating magnetic field\n");
            ParentGrid.FreeMagneticFieldSlot(field);
            ParentGrid.MagneticField[field] = new Real[MHDParentSize[field]];
          }

        }  //field

        for (field = 0; field < 3; field++)
          for (k = ParentStartIndex[2]; k <= ParentEndIndex[2] + MHDAdd[field][2]; k++)
            for (j = ParentStartIndex[1]; j <= ParentEndIndex[1] + MHDAdd[field][1]; j++)
              for (i = ParentStartIndex[0]; i <= ParentEndIndex[0] + MHDAdd[field][0]; i++) {
                pindex = i + (k * MHDParentDim[field][1] + j) * MHDParentDim[field][0];
                ParentGrid.MagneticField[field][pindex] = 0.0;
              }

        for (field = 0; field < 3; field++) {
          skipi = skipj = skipk = 1;
          Real weight = RelativeVolume;

          if (field == 0)
            skipi = Refinement[0];
          if (field == 1)
            skipj = Refinement[1];
          if (field == 2)
            skipk = Refinement[2];

          weight *= Real(skipi * skipj * skipk);

          for (k = 0; k < MHDDim[field][2]; k += skipk) {
            k1 = k / Refinement[2];
            for (j = 0; j < MHDDim[field][1]; j += skipj) {
              j1 = j / Refinement[1];

              pindex = (0 + ParentStartIndex[0]) +
                       (j1 + ParentStartIndex[1]) * MHDParentDim[field][0] +
                       (k1 + ParentStartIndex[2]) * MHDParentDim[field][0] * MHDParentDim[field][1];

              gindex = 0 + GridStartIndex[0] + (j + GridStartIndex[1]) * MagneticDims[field][0] +
                       (k + GridStartIndex[2]) * MagneticDims[field][0] * MagneticDims[field][1];

              for (i = 0; i < MHDDim[field][0]; i += skipi) {
                i1 = i / Refinement[0];
                ParentGrid.MagneticField[field][pindex + i1] +=
                    MagneticField[field][gindex + i] * weight;
              }
            }
          }

        }  //field
      }  //Proj B

    }  //UseMHDCT

  }  // if (ProcessorNumber == MyProcessorNumber)

  /* If necessary, copy the projected field from the 'fake' ParentGrid to
     the real one. */

  if (ProcessorNumber != ParentGrid.ProcessorNumber) {
    /* If posting a receive, then record details of call. */
    Eint FieldToSend = JUST_BARYONS;

    if (UseMHDCT == TRUE) {
      if (MHD_ProjectB == TRUE) {
        FieldToSend = BARYONS_MAGNETIC;
      }
      if (MHD_ProjectE == TRUE) {
        FieldToSend = BARYONS_ELECTRIC;
      }
    }

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = &ParentGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 12;
    }
#endif /* USE_MPI */

    Eint ParentRegionDim[MAX_DIMENSION];
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ParentRegionDim[dim] = ParentEndIndex[dim] - ParentStartIndex[dim] + 1;
    ParentGrid.CommunicationReceiveRegion(&ParentGrid, ProcessorNumber, FieldToSend, NEW_ONLY,
                                          ParentStartIndex, ParentRegionDim, TRUE);

    /* Return if only posting the receive, not actually getting the data. */

    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE)
      return SUCCESS;
  }

  /* Divide all fields by mass to return to original quantity. */

  for (field = 0; field < NumberOfBaryonFields; field++)
    if (MakeFieldConservative(FieldType[field])) {
      if (ProcessorNumber == MyProcessorNumber)
        FORTRAN_NAME(div3d)(BaryonField[DensNum], BaryonField[field], &Size, &One, &One, &Size,
                            &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                            &Zero, &Size, &Zero, &Zero);
      if (ParentGrid.ProcessorNumber == MyProcessorNumber)
        FORTRAN_NAME(div3d)(
            ParentGrid.BaryonField[DensNum], ParentGrid.BaryonField[field],
            ParentGrid.GridDimension, ParentGrid.GridDimension + 1, ParentGrid.GridDimension + 2,
            ParentGrid.GridDimension, ParentGrid.GridDimension + 1, ParentGrid.GridDimension + 2,
            &Zero, &Zero, &Zero, &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1,
            ParentStartIndex + 2, ParentEndIndex, ParentEndIndex + 1, ParentEndIndex + 2);
    }

  /* If appropriate, restore consistency between total and internal
     energy in projected regions. */

  if (ParentGrid.ProcessorNumber == MyProcessorNumber)
    if (DualEnergyFormalism)
      for (k = ParentStartIndex[2]; k <= ParentEndIndex[2]; k++)
        for (j = ParentStartIndex[1]; j <= ParentEndIndex[1]; j++) {
          i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];

          for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++)
            ParentGrid.BaryonField[TENum][i1] =
                ParentGrid.BaryonField[GENum][i1] +
                0.5 * ParentGrid.BaryonField[Vel1Num][i1] * ParentGrid.BaryonField[Vel1Num][i1];

          i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];

          if (GridRank > 1)
            for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++)
              ParentGrid.BaryonField[TENum][i1] +=
                  0.5 * ParentGrid.BaryonField[Vel2Num][i1] * ParentGrid.BaryonField[Vel2Num][i1];

          i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];

          if (GridRank > 2)
            for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++)
              ParentGrid.BaryonField[TENum][i1] +=
                  0.5 * ParentGrid.BaryonField[Vel3Num][i1] * ParentGrid.BaryonField[Vel3Num][i1];

          if (UseMHD) {
            Real B2;
            i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];
            for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++) {
              B2 = pow(ParentGrid.BaryonField[B1Num][i1], 2) +
                   pow(ParentGrid.BaryonField[B2Num][i1], 2) +
                   pow(ParentGrid.BaryonField[B3Num][i1], 2);
              ParentGrid.BaryonField[TENum][i1] += 0.5 * B2 / ParentGrid.BaryonField[DensNum][i1];
            }
          }

        }  // end: loop over faces

  /* Clean up the fake ParentGrid. */

  if (ParentGrid.ProcessorNumber != MyProcessorNumber)

    for (field = 0; field < NumberOfBaryonFields; field++) {
      ParentGrid.FreeBaryonFieldSlot(field);
    }

#ifdef TRANSFER
  if (this->RTFieldsDirty || this->HasRadiation || ParentGrid.ProcessorNumber != MyProcessorNumber)
    ParentGrid.MarkRTFieldsDirty();
  if (this->kdissH2IDirty || this->kdissH2IActiveNonZero ||
      ParentGrid.ProcessorNumber != MyProcessorNumber)
    ParentGrid.MarkKdissH2IDirty();
#endif

  ParentGrid.DebugCheck("ProjectSolutionToParentGrid (Parent, after)");

  return SUCCESS;
}
