/***********************************************************************
/
/  GRID CLASS (INTERPOLATE BOUNDARIES FROM PARENT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/    This function interpolates boundary values from the parent grid
/    (specified in the argument) to the current grid.  The interpolation
/    used should be monotonic and conservative (and preferably third-
/    order accurate).  The values are also interpolated linearly in time,
/    using the OldBaryonField and BaryonField of the parent.  Make sure
/    that both of these fields have intact boundary values.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, Eint parentdim[], Eint refine[], Real *childx,
    Real *childy, Real *childz, Eint childdim[], Eint childstart[], Eint refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, Eint otherdim[], Eint otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    Eint *DBxFlag, Eint *DByFlag, Eint *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey,
    FLOAT *cellsizez, Eint *face, Eint *step, Eint *counter);

extern "C" void FORTRAN_NAME(interpolate)(Eint *rank, Real *pfield, Eint pdim[], Eint pis[],
                                          Eint pie[], Eint r[], Real *field, Eint dim[], Eint is[],
                                          Real *work, interpolation_type *imethod, Eint *posflag,
                                          Eint *ierror);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                    Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                    Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                    Eint *dstart3, Eint *rstart1, Eint *rstart2, Eint *rstart3,
                                    Eint *rend1, Eint *rend2, Eint *rend3);
extern "C" void FORTRAN_NAME(combine3d)(Real *source1, Real *weight1, Real *source2, Real *weight2,
                                        Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                        Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                        Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                        Eint *dstart3, Eint *ivel_flag, Eint *irefine);

/* InterpolateBoundaryFromParent function */
Eint MakeFieldConservative(field_type field);

namespace {

struct InterpFieldFlags {
  Eint nfields = 0;
  Eint valid_ptr[MAX_NUMBER_OF_BARYON_FIELDS];
  Eint is_conservative[MAX_NUMBER_OF_BARYON_FIELDS];
};

void interp3d_second_order_a(const Real *parent, Real *work, Real *fine, Eint pdim0, Eint pdim1,
                             Eint pdim2, Eint cdim0, Eint cdim1, Eint cdim2, Eint pstart_c0,
                             Eint pstart_c1, Eint pstart_c2, Eint r0, Eint r1, Eint r2, Eint gdim0,
                             Eint gdim1, std::int32_t *err_flag, bool use_gpu) {
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = use_gpu;
  const Eint w0 = cdim0 + 1;
  const Eint w1 = cdim1 + 1;
  const Eint w2 = cdim2 + 1;
  const Eint ncorners = w0 * w1 * w2;
  const Eint wplane = w0 * w1;
  const std::size_t pplane = static_cast<std::size_t>(pdim0) * static_cast<std::size_t>(pdim1);

  enzo::exec::parallel_for_1d(ncorners, pol, [=](Eint idx) {
    const Eint k = idx / wplane;
    const Eint rem = idx - k * wplane;
    const Eint j = rem / w0;
    const Eint i = rem - j * w0;
    const Eint pi = pstart_c0 + i;
    const Eint pj = pstart_c1 + j;
    const Eint pk = pstart_c2 + k;
    auto at_p = [=](Eint x, Eint y, Eint z) -> Real {
      return parent[static_cast<std::size_t>(z) * pplane +
                    static_cast<std::size_t>(y) * static_cast<std::size_t>(pdim0) +
                    static_cast<std::size_t>(x)];
    };
    const Real p_ijk = at_p(pi, pj, pk);
    if (p_ijk != p_ijk) {
      enzo::exec::latch_device_error(err_flag, 1);
    }
    work[idx] =
        Real(0.125) * (at_p(pi - 1, pj - 1, pk - 1) + at_p(pi - 1, pj - 1, pk) +
                       at_p(pi - 1, pj, pk - 1) + at_p(pi - 1, pj, pk) + at_p(pi, pj - 1, pk - 1) +
                       at_p(pi, pj - 1, pk) + at_p(pi, pj, pk - 1) + p_ijk);
  });

  const Eint ncoarse = cdim0 * cdim1 * cdim2;
  const Eint cplane = cdim0 * cdim1;
  const Real tiny_val = static_cast<Real>(tiny_number);
  const Real eps_denom = static_cast<Real>(1.0e-35);
  enzo::exec::parallel_for_1d(ncoarse, pol, [=](Eint idx) {
    const Eint k = idx / cplane;
    const Eint rem = idx - k * cplane;
    const Eint j = rem / cdim0;
    const Eint i = rem - j * cdim0;

    const Real fbar =
        parent[static_cast<std::size_t>(pstart_c2 + k) * pplane +
               static_cast<std::size_t>(pstart_c1 + j) * static_cast<std::size_t>(pdim0) +
               static_cast<std::size_t>(pstart_c0 + i)];
    auto at_w = [=](Eint x, Eint y, Eint z) -> Real {
      return work[static_cast<std::size_t>(z) * static_cast<std::size_t>(wplane) +
                  static_cast<std::size_t>(y) * static_cast<std::size_t>(w0) +
                  static_cast<std::size_t>(x)];
    };
    const Real w000 = at_w(i, j, k);
    const Real w111 = at_w(i + 1, j + 1, k + 1);
    const Real w100 = at_w(i + 1, j, k);
    const Real w011 = at_w(i, j + 1, k + 1);
    const Real w010 = at_w(i, j + 1, k);
    const Real w101 = at_w(i + 1, j, k + 1);
    const Real w001 = at_w(i, j, k + 1);
    const Real w110 = at_w(i + 1, j + 1, k);

    Real delf0 = enzo::min(enzo::abs(fbar - w000), enzo::abs(fbar - w111)) *
                 ((fbar - w000 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
    if ((w111 - fbar) * (fbar - w000) <= Real(0.0))
      delf0 = Real(0.0);

    Real delf1 = enzo::min(enzo::abs(fbar - w100), enzo::abs(fbar - w011)) *
                 ((fbar - w100 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
    if ((w011 - fbar) * (fbar - w100) <= Real(0.0))
      delf1 = Real(0.0);

    Real delf2 = enzo::min(enzo::abs(fbar - w010), enzo::abs(fbar - w101)) *
                 ((fbar - w010 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
    if ((w101 - fbar) * (fbar - w010) <= Real(0.0))
      delf2 = Real(0.0);

    Real delf3 = enzo::min(enzo::abs(fbar - w001), enzo::abs(fbar - w110)) *
                 ((fbar - w001 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
    if ((w110 - fbar) * (fbar - w001) <= Real(0.0))
      delf3 = Real(0.0);

    Real sprime = Real(1.0);
    if (delf0 == Real(0.0)) {
      const Real dsum = delf1 + delf2 + delf3;
      delf0 = Real(1.0e-5) * ((dsum >= Real(0.0)) ? tiny_val : -tiny_val);
      sprime = Real(1.0);
    } else {
      const Real s = (delf1 + delf2 + delf3) / delf0;
      sprime = enzo::min(enzo::max(s, Real(0.0)), Real(1.0));
    }

    Real chi1 = (delf1 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
    Real chi2 = (delf2 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
    Real chi3 = (delf3 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);

    chi1 = (Real(1.0) - sprime) * chi1 + sprime * (Real(1.0) - chi1);
    chi2 = (Real(1.0) - sprime) * chi2 + sprime * (Real(1.0) - chi2);
    chi3 = (Real(1.0) - sprime) * chi3 + sprime * (Real(1.0) - chi3);

    if (sprime != Real(0.0) && sprime != Real(1.0)) {
      chi1 = Real(0.0);
      chi2 = Real(0.0);
      chi3 = Real(0.0);
    }

    Real frac = -((-delf0 * sprime) + (Real(1.0) - chi1) * delf1 + (Real(1.0) - chi2) * delf2 +
                  (Real(1.0) - chi3) * delf3) /
                (chi1 * delf1 + chi2 * delf2 + chi3 * delf3 + eps_denom);
    frac = enzo::min(frac, Real(1.0));
    if (chi1 + chi2 + chi3 == Real(0.0))
      frac = Real(0.0);
    frac = enzo::max(frac, Real(0.0));

    const Real delf1new = frac * chi1 * delf1 + (Real(1.0) - chi1) * delf1;
    const Real delf2new = frac * chi2 * delf2 + (Real(1.0) - chi2) * delf2;
    const Real delf3new = frac * chi3 * delf3 + (Real(1.0) - chi3) * delf3;
    const Real s = delf1new + delf2new + delf3new;
    if (s != s) {
      enzo::exec::latch_device_error(err_flag, 2);
    }

    const Real fx = delf2new + delf3new;
    const Real fy = delf1new + delf3new;
    const Real fz = delf1new + delf2new;
    const Real inv_r0 = Real(1.0) / static_cast<Real>(r0);
    const Real inv_r1 = Real(1.0) / static_cast<Real>(r1);
    const Real inv_r2 = Real(1.0) / static_cast<Real>(r2);
    const std::size_t gplane = static_cast<std::size_t>(gdim0) * static_cast<std::size_t>(gdim1);

    for (Eint k1 = 0; k1 < r2; ++k1) {
      const Real wz =
          (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(r2)) * inv_r2 * fz;
      const std::size_t zk = static_cast<std::size_t>(k * r2 + k1) * gplane;
      for (Eint j1 = 0; j1 < r1; ++j1) {
        const Real wy =
            (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(r1)) * inv_r1 * fy;
        const std::size_t yj =
            zk + static_cast<std::size_t>(j * r1 + j1) * static_cast<std::size_t>(gdim0);
        for (Eint i1 = 0; i1 < r0; ++i1) {
          const Real wx =
              (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(r0)) * inv_r0 * fx;
          fine[yj + static_cast<std::size_t>(i * r0 + i1)] = fbar + wx + wy + wz;
        }
      }
    }
  });
}

void interp3d_cic(const Real *parent, Real *fine, Eint pdim0, Eint pdim1, Eint pstart0,
                  Eint pstart1, Eint pstart2, Eint r0, Eint r1, Eint r2, Eint gdim0, Eint gdim1,
                  Eint gdim2, Eint ishift, bool use_gpu) {
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = use_gpu;
  const Real xshift = (ishift == 1) ? Real(1.0) : Real(0.5);
  const Real yshift = (ishift == 2) ? Real(1.0) : Real(0.5);
  const Real zshift = (ishift == 3) ? Real(1.0) : Real(0.5);
  const Eint gplane = gdim0 * gdim1;
  const Eint total = gplane * gdim2;
  const std::size_t pplane = static_cast<std::size_t>(pdim0) * static_cast<std::size_t>(pdim1);

  enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
    const Eint kf = idx / gplane;
    const Eint rem = idx - kf * gplane;
    const Eint jf = rem / gdim0;
    const Eint if_ = rem - jf * gdim0;

    const Real zpos =
        (static_cast<Real>(pstart2 + 1 + kf) - zshift) / static_cast<Real>(r2) + Real(1.0);
    const Eint kp1 = static_cast<Eint>(zpos - (Real(1.0) - zshift));
    const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
    const Eint kp = kp1 - 1;

    const Real ypos =
        (static_cast<Real>(pstart1 + 1 + jf) - yshift) / static_cast<Real>(r1) + Real(1.0);
    const Eint jp1 = static_cast<Eint>(ypos - (Real(1.0) - yshift));
    const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
    const Eint jp = jp1 - 1;

    const Real xpos =
        (static_cast<Real>(pstart0 + 1 + if_) - xshift) / static_cast<Real>(r0) + Real(1.0);
    const Eint ip1 = static_cast<Eint>(xpos - (Real(1.0) - xshift));
    const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
    const Eint ip = ip1 - 1;

    auto at_p = [=](Eint x, Eint y, Eint z) -> Real {
      return parent[static_cast<std::size_t>(z) * pplane +
                    static_cast<std::size_t>(y) * static_cast<std::size_t>(pdim0) +
                    static_cast<std::size_t>(x)];
    };
    const Real omx = Real(1.0) - dx;
    const Real omy = Real(1.0) - dy;
    const Real omz = Real(1.0) - dz;
    fine[idx] = dx * dy * dz * at_p(ip, jp, kp) + omx * dy * dz * at_p(ip + 1, jp, kp) +
                dx * omy * dz * at_p(ip, jp + 1, kp) + omx * omy * dz * at_p(ip + 1, jp + 1, kp) +
                dx * dy * omz * at_p(ip, jp, kp + 1) + omx * dy * omz * at_p(ip + 1, jp, kp + 1) +
                dx * omy * omz * at_p(ip, jp + 1, kp + 1) +
                omx * omy * omz * at_p(ip + 1, jp + 1, kp + 1);
  });
}

void interp3d_ngp(const Real *parent, Real *fine, Eint pdim0, Eint pdim1, Eint pstart0,
                  Eint pstart1, Eint pstart2, Eint r0, Eint r1, Eint r2, Eint gdim0, Eint gdim1,
                  Eint gdim2, bool use_gpu) {
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = use_gpu;
  const Eint gplane = gdim0 * gdim1;
  const Eint total = gplane * gdim2;
  const std::size_t pplane = static_cast<std::size_t>(pdim0) * static_cast<std::size_t>(pdim1);
  enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
    const Eint kf = idx / gplane;
    const Eint rem = idx - kf * gplane;
    const Eint jf = rem / gdim0;
    const Eint if_ = rem - jf * gdim0;
    const Eint kp = (pstart2 + kf) / r2;
    const Eint jp = (pstart1 + jf) / r1;
    const Eint ip = (pstart0 + if_) / r0;
    fine[idx] = parent[static_cast<std::size_t>(kp) * pplane +
                       static_cast<std::size_t>(jp) * static_cast<std::size_t>(pdim0) +
                       static_cast<std::size_t>(ip)];
  });
}

}  // namespace
Eint grid::InterpolateBoundaryFromParent(grid *ParentGrid) {
  /* Return if this doesn't involve us. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* declarations */

  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  Eint ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Eint ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  Eint ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  Eint ParentDim[MAX_DIMENSION];
  Eint ParentTempSize, WorkSize, TempSize, One = 1, Zero = 0;
  Eint i, j, k, dim, field, fieldindex, tempindex, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    Eint densfield = -1;

    if (AccelerationHack != TRUE) {  //this code is also used to set the acceleration field.
      if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
        ENZO_FAIL("No density field!\n");
      }
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    // Which interpolation method for AccelerationHack?

    Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];

    for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
      SecondOrderBFlag[i] = 0;
    }

    if (InterpolationMethod == SecondOrderB)
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] == TotalEnergy || FieldType[field] == Pressure ||
            FieldType[field] == InternalEnergy)
          SecondOrderBFlag[field] = 2;  // enforce monotonicity
        else
          SecondOrderBFlag[field] = 2;  // enforce only positivity
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3)
          SecondOrderBFlag[field] = 2;  //  no positivity for velocity
      }
    if (HydroMethod == Zeus_Hydro) {
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if ((FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3) ||
            (FieldType[field] >= Acceleration0 && FieldType[field] <= Acceleration2)) {
          SecondOrderBFlag[field] = FieldType[field] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[field] = 0;
        }
      }
    }

    /* Compute coefficient factors for linear interpolation in time.
       Note: interp = coef1*Old + coef2*New. */

    Real coef1 = 0, coef2 = 1;
    if (Time != ParentGrid->Time) {
      if (ParentGrid->Time <= ParentGrid->OldTime) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      coef1 = enzo::max((ParentGrid->Time - Time) / (ParentGrid->Time - ParentGrid->OldTime), 0.0);
      coef2 = (1.0 - coef1);
    }

    /* Compute the start and end indicies (in this grid units) of this grid
       within it's parent */
    /* StartIndex = cells from left edge of parent active region
	                      to left edge of grid total region
		  + boundary cells of parent grid (current grid units). */
    /*   EndIndex = cells from left  edge of parent active region
	                      to right edge of grid total region
		  + boundary cells of parent grid (current grid units). */
    /* Ee adjust StartIndex and EndIndex to start and end at a parental
       cell edge - this means interpolating a larger region than is
       necessary. */

    ParentTempSize = 1;
    TempSize = 1;
    WorkSize = 1;
    for (dim = 0; dim < GridRank; dim++) {
      StartIndex[dim] =
          enzo::nint((CellLeftEdge[dim][0] - ParentGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
      EndIndex[dim] =
          enzo::nint((CellLeftEdge[dim][GridDimension[dim] - 1] +
                      CellWidth[dim][GridDimension[dim] - 1] - ParentGrid->CellLeftEdge[dim][0]) /
                     CellWidth[dim][0]) -
          1;

      /* Record the offset between the real StartIndex and the one adjusted
	 to conform with the parent. */

      Offset[dim] = StartIndex[dim] - Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];

      /* Adjust Start/end index to conform with parental cell edges. */

      StartIndex[dim] = Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (Eint(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;

      /* Compute values for the ParentTemp fields. */

      ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
      ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
      ParentDim[dim] = ParentGrid->GridDimension[dim];

      /* Set the start and and end indicies to pass to interpolate. */

      ParentTempStartIndex[dim] = Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (ParentTempDim[dim] + 1) - 1;

      /* Add an extra cell to each side of the ParentTemp field since the
         interpolator will require it (and error check). */

      ParentStartIndex[dim] -= 1;
      ParentTempDim[dim] += 2;
      if (ParentStartIndex[dim] < 0 ||
          ParentStartIndex[dim] + ParentTempDim[dim] > ParentGrid->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, ParentStartIndex[dim], ParentTempDim[dim], ParentGrid->GridDimension[dim])
      }

      /* Compute the dimensions of the current grid temporary field. */

      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

      /* Compute size of current grid (in floats) for the temp fields. */

      ParentTempSize *= ParentTempDim[dim];
      TempSize *= TempDim[dim];
      WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
    }

    /* Fill out the rest if dim < MAX_DIMENSION. */

    for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
      ParentTempDim[dim] = 1;
      ParentStartIndex[dim] = 0;
      ParentTempEndIndex[dim] = 0;
      ParentDim[dim] = 1;
      TempDim[dim] = 1;
      Offset[dim] = 0;
    }

    /* If posting a receive, then record details of call. */

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ParentGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 1;
    }
#endif /* USE_MPI */

    /* Copy data from other processor if needed (modify ParentDim and
       ParentStartIndex to reflect the fact that we are only coping part of
       the grid. */

    Real *direct_recv_buf = NULL;
    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      Eint NewOrOld = (Time == ParentGrid->Time) ? NEW_ONLY : NEW_AND_OLD;
#ifdef USE_MPI
      if (!UseMHDCT && CommunicationDirection == COMMUNICATION_RECEIVE) {
        direct_recv_buf = CommunicationReceiveBuffer[CommunicationReceiveIndex];
        CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
      } else
#endif
      {
        ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NewOrOld,
                                            ParentStartIndex, ParentTempDim);
        if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
            CommunicationDirection == COMMUNICATION_SEND)
          return SUCCESS;
      }
      for (dim = 0; dim < GridRank; dim++) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    }

    /* Return if this is not our concern. */

    if (ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    bool can_run_gpu = (enzo::target::gpu_active() && !UseMHDCT && GridRank == 3 &&
                        AccelerationHack == FALSE && ParentGrid->AccelerationHack == FALSE);
    if (can_run_gpu) {
      for (Eint f = 0; f < NumberOfBaryonFields; f++) {
        interpolation_type lm = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro)
          lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
        if (FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
          lm = FirstOrderA;
          if (FieldType[f] == RaySegments)
            continue;
        }
        if (FieldType[f] == DebugField)
          continue;
        const bool ok_method = (lm == SecondOrderA) ||
                               (lm == SecondOrderB && SecondOrderBFlag[f] == 2) ||
                               (lm == SecondOrderC) || (lm == FirstOrderA);
        if (!ok_method) {
          can_run_gpu = false;
          break;
        }
      }
    }

    if (can_run_gpu) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Real *d_child_slab = this->GetDeviceBaryonSlab();
      const Eint child_stride = this->GetBaryonFieldStride();

      const Real *d_parent_new_slab = nullptr;
      const Real *d_parent_old_slab = nullptr;
      Eint pnew_stride = 0;
      Eint pold_stride = 0;
      Real *d_recv_buf = nullptr;
      std::size_t recv_bytes = 0;
      const bool same_time = (Time == ParentGrid->Time);

      if (direct_recv_buf != NULL) {
        const std::size_t recv_fields = same_time
                                            ? static_cast<std::size_t>(NumberOfBaryonFields)
                                            : static_cast<std::size_t>(2 * NumberOfBaryonFields);
        recv_bytes = recv_fields * static_cast<std::size_t>(ParentTempSize) * sizeof(Real);
        if (enzo::target::unified_memory_compiled()) {
          d_recv_buf = direct_recv_buf;
        } else {
          d_recv_buf = static_cast<Real *>(enzo::device_pool::alloc_device_slab(recv_bytes));
          enzo::device_pool::memcpy_h2d(d_recv_buf, direct_recv_buf, recv_bytes, 0,
                                        enzo::target::FieldGroupIndex::kBaryons);
        }
        d_parent_new_slab = d_recv_buf;
        d_parent_old_slab =
            same_time
                ? d_recv_buf
                : (d_recv_buf + static_cast<std::size_t>(NumberOfBaryonFields) * ParentTempSize);
        pnew_stride = ParentTempSize;
        pold_stride = ParentTempSize;
      } else {
        const std::uint32_t pmask = same_time
                                        ? enzo::target::kBaryons
                                        : (enzo::target::kBaryons | enzo::target::kOldBaryons);
        ParentGrid->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
        d_parent_new_slab = ParentGrid->GetDeviceBaryonSlab();
        pnew_stride = ParentGrid->GetBaryonFieldStride();
        d_parent_old_slab = same_time ? d_parent_new_slab : ParentGrid->GetDeviceOldBaryonSlab();
        pold_stride = same_time ? pnew_stride : ParentGrid->GetOldBaryonFieldStride();
        if (d_parent_old_slab == nullptr) {
          d_parent_old_slab = d_parent_new_slab;
          pold_stride = pnew_stride;
        }
      }

      InterpFieldFlags fflags{};
      fflags.nfields = NumberOfBaryonFields;
      for (Eint f = 0; f < NumberOfBaryonFields; f++) {
        const bool has_new = (direct_recv_buf != NULL) || (ParentGrid->BaryonField[f] != NULL);
        const bool has_old =
            same_time ? has_new
                      : ((direct_recv_buf != NULL) || (ParentGrid->OldBaryonField[f] != NULL));
        fflags.valid_ptr[f] = (has_new && has_old) ? 1 : 0;
        fflags.is_conservative[f] = MakeFieldConservative(FieldType[f]) ? 1 : 0;
      }

      const std::size_t ptemp_bytes = enzo::target::align_up_bytes(
          static_cast<std::size_t>(NumberOfBaryonFields) * ParentTempSize * sizeof(Real));
      const std::size_t tdens_bytes =
          enzo::target::align_up_bytes(static_cast<std::size_t>(TempSize) * sizeof(Real));
      const std::size_t tfield_bytes = tdens_bytes;
      const std::size_t work_bytes =
          enzo::target::align_up_bytes(static_cast<std::size_t>(WorkSize) * sizeof(Real));
      const std::size_t err_bytes = enzo::target::align_up_bytes(sizeof(std::int32_t));
      const std::size_t scratch_bytes =
          ptemp_bytes + tdens_bytes + tfield_bytes + work_bytes + err_bytes;

      std::uint8_t *d_scratch =
          static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(scratch_bytes));
      Real *d_parent_temp = reinterpret_cast<Real *>(d_scratch);
      Real *d_temp_dens = reinterpret_cast<Real *>(d_scratch + ptemp_bytes);
      Real *d_temp_field = reinterpret_cast<Real *>(d_scratch + ptemp_bytes + tdens_bytes);
      Real *d_work = reinterpret_cast<Real *>(d_scratch + ptemp_bytes + tdens_bytes + tfield_bytes);
      std::int32_t *d_err = reinterpret_cast<std::int32_t *>(d_scratch + ptemp_bytes + tdens_bytes +
                                                             tfield_bytes + work_bytes);
      enzo::device_pool::zero_device_slab(d_err, sizeof(std::int32_t));

      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;

      /* Step 1: combine3d for all fields in 1 launch. */
      const Eint nbf = NumberOfBaryonFields;
      const Eint ptd0 = ParentTempDim[0];
      const Eint ptd1 = ParentTempDim[1];
      const Eint ptd2 = ParentTempDim[2];
      const Eint ptplane = ptd0 * ptd1;
      const Eint ptsz = ParentTempSize;
      const Eint pd0 = ParentDim[0];
      const Eint pd1 = ParentDim[1];
      const Eint ps0 = ParentStartIndex[0];
      const Eint ps1 = ParentStartIndex[1];
      const Eint ps2 = ParentStartIndex[2];
      const Real c1 = coef1;
      const Real c2 = coef2;
      enzo::exec::parallel_for_1d(nbf * ptsz, pol, [=](Eint idx) {
        const Eint f = idx / ptsz;
        const Eint rem = idx - f * ptsz;
        if (!fflags.valid_ptr[f]) {
          d_parent_temp[idx] = Real(0.0);
          return;
        }
        const Eint k = rem / ptplane;
        const Eint rem2 = rem - k * ptplane;
        const Eint j = rem2 / ptd0;
        const Eint i = rem2 - j * ptd0;
        const std::size_t pidx =
            (static_cast<std::size_t>(k + ps2) * static_cast<std::size_t>(pd1) +
             static_cast<std::size_t>(j + ps1)) *
                static_cast<std::size_t>(pd0) +
            static_cast<std::size_t>(i + ps0);
        const Real pold = d_parent_old_slab[static_cast<std::size_t>(f) * pold_stride + pidx];
        const Real pnew = d_parent_new_slab[static_cast<std::size_t>(f) * pnew_stride + pidx];
        d_parent_temp[idx] = c1 * pold + c2 * pnew;
      });

      /* Step 2: conservative multiply by density on ParentTemp. */
      if (ConservativeInterpolation && densfield >= 0) {
        const Real *d_pdens = d_parent_temp + static_cast<std::size_t>(densfield) * ptsz;
        enzo::exec::parallel_for_1d(nbf * ptsz, pol, [=](Eint idx) {
          const Eint f = idx / ptsz;
          if (fflags.is_conservative[f]) {
            const Eint cell = idx - f * ptsz;
            d_parent_temp[idx] *= d_pdens[cell];
          }
        });
      }

      const Eint cdim0 = (ParentTempEndIndex[0] - ParentTempStartIndex[0] + 1) / Refinement[0];
      const Eint cdim1 = (ParentTempEndIndex[1] - ParentTempStartIndex[1] + 1) / Refinement[1];
      const Eint cdim2 = (ParentTempEndIndex[2] - ParentTempStartIndex[2] + 1) / Refinement[2];
      const Eint psc0 = ParentTempStartIndex[0] / Refinement[0];
      const Eint psc1 = ParentTempStartIndex[1] / Refinement[1];
      const Eint psc2 = ParentTempStartIndex[2] / Refinement[2];

      auto run_interp = [&](const Real *p_in, Real *f_out, interpolation_type im, Eint posflag) {
        if (im == SecondOrderA || (im == SecondOrderB && posflag == 2)) {
          interp3d_second_order_a(p_in, d_work, f_out, ptd0, ptd1, ptd2, cdim0, cdim1, cdim2, psc0,
                                  psc1, psc2, Refinement[0], Refinement[1], Refinement[2],
                                  TempDim[0], TempDim[1], d_err, true);
        } else if (im == SecondOrderC) {
          interp3d_cic(p_in, f_out, ptd0, ptd1, ParentTempStartIndex[0], ParentTempStartIndex[1],
                       ParentTempStartIndex[2], Refinement[0], Refinement[1], Refinement[2],
                       TempDim[0], TempDim[1], TempDim[2], posflag, true);
        } else {
          interp3d_ngp(p_in, f_out, ptd0, ptd1, ParentTempStartIndex[0], ParentTempStartIndex[1],
                       ParentTempStartIndex[2], Refinement[0], Refinement[1], Refinement[2],
                       TempDim[0], TempDim[1], TempDim[2], true);
        }
      };

      /* Step 3: interpolate density field. */
      if (AccelerationHack != TRUE) {
        interpolation_type DensMethod = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro)
          DensMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;
        run_interp(d_parent_temp + static_cast<std::size_t>(densfield) * ptsz, d_temp_dens,
                   DensMethod, SecondOrderBFlag[densfield]);
      }

      /* Step 4: interpolate each field, divide by density if conservative, and scatter shell. */
      const Eint gd0 = GridDimension[0];
      const Eint gd1 = GridDimension[1];
      const Eint gd2 = GridDimension[2];
      const Eint gs0 = GridStartIndex[0];
      const Eint gs1 = GridStartIndex[1];
      const Eint gs2 = GridStartIndex[2];
      const Eint ge0 = GridEndIndex[0];
      const Eint ge1 = GridEndIndex[1];
      const Eint ge2 = GridEndIndex[2];
      const Eint td0 = TempDim[0];
      const Eint td1 = TempDim[1];
      const Eint off0 = Offset[0];
      const Eint off1 = Offset[1];
      const Eint off2 = Offset[2];
      const Eint gplane = gd0 * gd1;
      const Eint gtotal = gplane * gd2;

      for (Eint f = 0; f < NumberOfBaryonFields; f++) {
        interpolation_type LocalInterpMethod = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro)
          LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
        if (FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
          LocalInterpMethod = FirstOrderA;
          if (FieldType[f] == RaySegments)
            continue;
        }

        const Real *src_fine = nullptr;
        if (FieldType[f] == Density) {
          src_fine = d_temp_dens;
        } else if (FieldType[f] == DebugField) {
          enzo::device_pool::zero_device_slab(d_temp_field,
                                              static_cast<std::size_t>(TempSize) * sizeof(Real));
          src_fine = d_temp_field;
        } else {
          run_interp(d_parent_temp + static_cast<std::size_t>(f) * ptsz, d_temp_field,
                     LocalInterpMethod, SecondOrderBFlag[f]);
          if (ConservativeInterpolation && fflags.is_conservative[f]) {
            enzo::exec::parallel_for_1d(TempSize, pol,
                                        [=](Eint n) { d_temp_field[n] /= d_temp_dens[n]; });
          }
          src_fine = d_temp_field;
        }

        Real *dst_f = d_child_slab + static_cast<std::size_t>(f) * child_stride;
        enzo::exec::parallel_for_1d(gtotal, pol, [=](Eint idx) {
          const Eint k = idx / gplane;
          const Eint rem = idx - k * gplane;
          const Eint j = rem / gd0;
          const Eint i = rem - j * gd0;
          if (i >= gs0 && i <= ge0 && j >= gs1 && j <= ge1 && k >= gs2 && k <= ge2)
            return;
          const std::size_t tidx =
              (static_cast<std::size_t>(k + off2) * static_cast<std::size_t>(td1) +
               static_cast<std::size_t>(j + off1)) *
                  static_cast<std::size_t>(td0) +
              static_cast<std::size_t>(i + off0);
          dst_f[idx] = src_fine[tidx];
        });
      }

      std::int32_t h_err = 0;
      if (enzo::target::unified_memory_compiled()) {
        h_err = *d_err;
      } else {
        enzo::device_pool::memcpy_d2h(&h_err, d_err, sizeof(std::int32_t), 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }

      enzo::device_pool::free_device_slab(d_scratch, scratch_bytes);
      if (d_recv_buf != nullptr && !enzo::target::unified_memory_compiled()) {
        enzo::device_pool::free_device_slab(d_recv_buf, recv_bytes);
      }
      delete[] direct_recv_buf;

      if (h_err != 0) {
        ENZO_VFAIL("P{}: Device error ({}) interpolating boundary for Grid ID {}.\n",
                   MyProcessorNumber, h_err, this->ID)
      }

#ifdef SAB
      if (AccelerationHack != TRUE)
#endif
        if (DualEnergyFormalism)
          if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
            ENZO_FAIL("Error in grid->RestoreEnergyConsisitency.\n");
          }

#ifdef TRANSFER
      if (ParentGrid->ReturnRTFieldsDirty() || ParentGrid->RadiationPresent() ||
          MyProcessorNumber != ParentGrid->ProcessorNumber)
        this->MarkRTFieldsDirty();
      if (ParentGrid->ReturnKdissH2IDirty() || MyProcessorNumber != ParentGrid->ProcessorNumber)
        this->MarkKdissH2IDirty();
#endif
      this->DebugCheck("InterpolateBoundaryFromParent (after)");
      return SUCCESS;
    }

    if (enzo::target::gpu_active()) {
      if (AccelerationHack == FALSE && ParentGrid->AccelerationHack == FALSE) {
        if (direct_recv_buf == NULL && ParentGrid->ProcessorNumber == MyProcessorNumber) {
          const std::uint32_t pmask = (Time == ParentGrid->Time)
                                          ? enzo::target::kBaryons
                                          : (enzo::target::kBaryons | enzo::target::kOldBaryons);
          ParentGrid->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      } else {
        if (direct_recv_buf == NULL && ParentGrid->ProcessorNumber == MyProcessorNumber) {
          ParentGrid->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      }
    }

    /* Reusable thread-local scratch space (eliminating tens of thousands of
       per-call heap allocations and zero-fill memsets). */

    thread_local std::vector<Real> ibfp_temp_field;
    thread_local std::vector<Real> ibfp_temp_dens;
    thread_local std::vector<Real> ibfp_work;
    thread_local std::vector<Real> ibfp_parent_temp;
    const std::size_t u_temp = static_cast<std::size_t>(TempSize);
    const std::size_t u_work = static_cast<std::size_t>(WorkSize);
    const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
    const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(NumberOfBaryonFields);
    if (ibfp_temp_field.size() < u_temp)
      ibfp_temp_field.resize(u_temp);
    if (ibfp_temp_dens.size() < u_temp)
      ibfp_temp_dens.resize(u_temp);
    if (ibfp_work.size() < u_work)
      ibfp_work.resize(u_work);
    if (ibfp_parent_temp.size() < u_all_ptemp)
      ibfp_parent_temp.resize(u_all_ptemp);
    TemporaryField = ibfp_temp_field.data();
    TemporaryDensityField = ibfp_temp_dens.data();
    Work = ibfp_work.data();
    for (field = 0; field < NumberOfBaryonFields; field++)
      ParentTemp[field] = ibfp_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;

    /* Copy just the required section from the parent fields to the temp
       space, doing the linear interpolation in time as we do it. */

    const int inner_nt = enzo_omp::inner_threads();
    const bool parallel_fields = (inner_nt > 1 && NumberOfBaryonFields > 1 && TempSize >= 32768);
    Eint failed_field = -1;
    interpolation_type DensInterpolationMethod = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro && AccelerationHack != TRUE)
      DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
    {
      /* Step 1: combine3d for every field in parallel. */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (Eint f = 0; f < NumberOfBaryonFields; f++) {
        Eint VelocityShiftFlag = 0;
        Real *ParentNew = (direct_recv_buf != NULL) ? &direct_recv_buf[f * ParentTempSize]
                                                    : ParentGrid->BaryonField[f];
        Real *ParentOld =
            (direct_recv_buf != NULL)
                ? ((Time == ParentGrid->Time)
                       ? ParentNew
                       : &direct_recv_buf[(NumberOfBaryonFields + f) * ParentTempSize])
                : ((Time == ParentGrid->Time) ? ParentGrid->BaryonField[f]
                                              : ParentGrid->OldBaryonField[f]);

        if (ParentOld != NULL && ParentNew != NULL) {
          FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentNew, &coef2, ParentTemp[f], ParentDim,
                                  ParentDim + 1, ParentDim + 2, ParentTempDim, ParentTempDim + 1,
                                  ParentTempDim + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                  ParentStartIndex + 1, ParentStartIndex + 2, &VelocityShiftFlag,
                                  Refinement);
        } else {
          std::fill_n(ParentTemp[f], u_ptemp, Real(0));
        }
      }

      /* Step 2: multiply non-density ParentTemp fields by ParentTemp[densfield] in parallel. */
      if (ConservativeInterpolation) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint f = 0; f < NumberOfBaryonFields; f++) {
          if (MakeFieldConservative(FieldType[f])) {
            FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One, &One,
                                 &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                                 &Zero);
          }
        }
      }

      /* Step 3: interpolate density field on one thread (must precede div3d on other fields). */
      if (AccelerationHack != TRUE) {
#ifdef _OPENMP
#pragma omp single
#endif
        {
          FORTRAN_NAME(interpolate)(
              &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
              ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
              &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
        }
      }

      if (!interp_error) {
        thread_local std::vector<Real> loc_temp_vec;
        thread_local std::vector<Real> loc_work_vec;
        Real *LocalTempField = TemporaryField;
        Real *LocalWork = Work;
        if (parallel_fields) {
          if (loc_temp_vec.size() < u_temp)
            loc_temp_vec.resize(u_temp);
          if (loc_work_vec.size() < u_work)
            loc_work_vec.resize(u_work);
          LocalTempField = loc_temp_vec.data();
          LocalWork = loc_work_vec.data();
        }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (Eint f = 0; f < NumberOfBaryonFields; f++) {
          interpolation_type LocalInterpMethod = InterpolationMethod;
          if (HydroMethod == Zeus_Hydro)
            LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
          if (FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
            LocalInterpMethod = FirstOrderA;
            if (FieldType[f] == RaySegments)
              continue;
          }

          Eint local_err = FALSE;
          if (FieldType[f] == DebugField) {
            std::fill_n(LocalTempField, u_temp, Real(0));
          } else if (FieldType[f] != Density) {
            FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim, ParentTempStartIndex,
                                      ParentTempEndIndex, Refinement, LocalTempField, TempDim,
                                      ZeroVector, LocalWork, &LocalInterpMethod,
                                      &SecondOrderBFlag[f], &local_err);
            if (local_err) {
#ifdef _OPENMP
#pragma omp critical(interp_boundary_err)
#endif
              {
                if (failed_field < 0 || f < failed_field)
                  failed_field = f;
              }
              continue;
            }
          }

          if (ConservativeInterpolation)
            if (MakeFieldConservative(FieldType[f]))
              FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                                  &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                                  &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);

          Real *LocalFieldPtr = (FieldType[f] == Density) ? TemporaryDensityField : LocalTempField;

          /* Copy needed portion of temp field to current grid. */

          /* a) j/k slices. */

          for (Eint kk = 0; kk < GridDimension[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridStartIndex[0]; ii++)
                BaryonField[f][fidx + ii] = LocalFieldPtr[tidx + ii];
              for (Eint ii = GridEndIndex[0] + 1; ii < GridDimension[0]; ii++)
                BaryonField[f][fidx + ii] = LocalFieldPtr[tidx + ii];
            }

          /* b) k/i slices. */

          for (Eint jj = 0; jj < GridStartIndex[1]; jj++)
            for (Eint kk = 0; kk < GridDimension[2]; kk++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
          for (Eint jj = GridEndIndex[1] + 1; jj < GridDimension[1]; jj++)
            for (Eint kk = 0; kk < GridDimension[2]; kk++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }

          /* c) i/j slices. */

          for (Eint kk = 0; kk < GridStartIndex[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
          for (Eint kk = GridEndIndex[2] + 1; kk < GridDimension[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
        }  // end loop over fields
      }
    }
    delete[] direct_recv_buf;

    if (interp_error) {
      enzo::print(
          "P{}: Error interpolating density.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, ParentGrid->ID, ParentGrid->GridLeftEdge[0],
          ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0],
          ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2], this->ID,
          this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("");
    }

    if (failed_field >= 0) {
      enzo::print(
          "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, failed_field, DataLabel[failed_field], ParentGrid->ID,
          ParentGrid->GridLeftEdge[0], ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2],
          ParentGrid->GridRightEdge[0], ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2],
          this->ID, this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("");
    }

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields.
       This is necessary because the interpolation introduces small
       descrepancies between the two fields which are normally kept in sync. */

#ifdef SAB
    if (AccelerationHack != TRUE)
#endif
      if (DualEnergyFormalism)
        if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
          ENZO_FAIL("Error in grid->RestoreEnergyConsisitency.\n");
        }

    if (UseMHDCT == TRUE) {
      Real *MHDChildTemp[3], *dummy = new Real;
      ;

      Eint MHDParentTempDims[3][3], MHDChildTempDims[3][3], MHDParentDims[3][3];

      Eint MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1};

      *dummy = 1;

      //These get saved for the call to CID
      ParentDx = ParentGrid->CellWidth[0][0];
      ParentDy = ParentGrid->CellWidth[1][0];
      ParentDz = ParentGrid->CellWidth[2][0];

      //
      // the field loop
      //

      for (field = 0; field < 3; field++) {
        for (dim = 0; dim < 3; dim++) {
          //Also saved for CID
          MHDParentTempPermanent[dim] = ParentTempDim[dim];
          MHDRefinementFactors[dim] = Refinement[dim];

          //Dimension of parent.  If it's off processor, it's only the dimension of the relevant
          //region.
          MHDParentDims[field][dim] = ParentDim[dim] + MHDAdd[field][dim];

          //Dimension of relevant region.
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];

          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }

        if (MHDParentTemp[field] != NULL)
          delete MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = -10000000.0;

        Real *ParentOld = ParentGrid->OldMagneticField[field];

        if (Time == ParentGrid->Time)
          ParentOld = ParentGrid->MagneticField[field];

        //Linear combination in time of the parent grid.

        FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentGrid->MagneticField[field], &coef2,
                                MHDParentTemp[field], MHDParentDims[field],
                                MHDParentDims[field] + 1, MHDParentDims[field] + 2,
                                MHDParentTempDims[field], MHDParentTempDims[field] + 1,
                                MHDParentTempDims[field] + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                ParentStartIndex + 1, ParentStartIndex + 2, &Zero, &Zero);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 0 == 1)
          enzo::print(stderr, "Parent StartIndex {} {} {} \n", ParentStartIndex[0],
                      ParentStartIndex[1], ParentStartIndex[2]);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 1 == 0)
          for (k = 0; k < MHDParentTempDims[field][2]; k++)
            for (j = 0; j < MHDParentTempDims[field][1]; j++)
              for (i = 0; i < MHDParentTempDims[field][0]; i++) {
                Eint index =
                    i + MHDParentTempDims[field][0] * (j + MHDParentTempDims[field][1] * k);
                enzo::print(stderr, "MHD: ({},{},{},{}) {:f}*{:f} + {:f}*{:f} = {:f}\n", field, i,
                            j, k, coef1, ParentOld[index], coef2,
                            ParentGrid->MagneticField[field][index], MHDParentTemp[field][index]);
              }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      MHD_ProlongAllocate(TempDim);
      Eint Step = 1;
      Eint mhd_interpolate_face = 0;

      //FILL
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz,
          DxyBz, DBxFlag, DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      Step = 2;

      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz,
          DxyBz, DBxFlag, DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      for (field = 0; field < 3; field++) {
        for (k = 0; k < MHDChildTempDims[field][2]; k++)
          for (j = 0; j < MHDChildTempDims[field][1]; j++)
            for (i = 0; i < MHDChildTempDims[field][0]; i++) {
              tempindex = ((i) + (j)*MHDChildTempDims[field][0] +
                           (k)*MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);

              //      if(  MHDChildTemp[field][tempindex] !=  MHDChildTemp[field][tempindex] ){
              //
              //	fprintf(stderr,"Error: Bad Child Temp. %" ISYM" (%" ISYM",%" ISYM",%" ISYM")\n",
              //		field,i,j,k);
              //      }

            }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      for (field = 0; field < 3; field++) {
        // i faces
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++) {
            tempindex = ((0 + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                         (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
            fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0];
            for (i = 0; i < MHDStartIndex[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }
            for (i = MHDEndIndex[field][0] + 1; i < MagneticDims[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }

          }  //i faces

        // Left j face

        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MHDStartIndex[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //left j face (i loop)

        // Right j face
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = MHDEndIndex[field][1] + 1; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //right j face (i loop)

        // Left k face

        for (k = 0; k < MHDStartIndex[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  // left k face ( i loop)

        // right k face

        for (k = MHDEndIndex[field][2] + 1; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;

              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];
              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }  // right k face ( i loop)
      }  //field

      for (field = 0; field < 3; field++) {
        delete MHDParentTemp[field];
        MHDParentTemp[field] = NULL;
        delete MHDChildTemp[field];

        if (ParentGrid->ProcessorNumber != MyProcessorNumber) {
          ParentGrid->FreeMagneticFieldSlot(field);
          ParentGrid->FreeOldMagneticFieldSlot(field);
          ParentGrid->FreeElectricFieldSlot(field);
        }  //ParentProc
      }  //field
      this->MHD_ProlongFree();
    }  //UseMHDCT
  }  // end: if (NumberOfBaryonFields > 0)

#ifdef TRANSFER
  if (ParentGrid->ReturnRTFieldsDirty() || ParentGrid->RadiationPresent() ||
      MyProcessorNumber != ParentGrid->ProcessorNumber)
    this->MarkRTFieldsDirty();
  if (ParentGrid->ReturnKdissH2IDirty() || MyProcessorNumber != ParentGrid->ProcessorNumber)
    this->MarkKdissH2IDirty();
#endif

  this->DebugCheck("InterpolateBoundaryFromParent (after)");

  /* Clean up if we have transfered data into ParentGrid. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && !UseMHDCT))
    ParentGrid->DeleteAllFields();

  return SUCCESS;
}
