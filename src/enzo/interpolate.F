#include "error.def"
c=======================================================================
c  SUBROUTINE INTERPOLATE (written by Greg Bryan, November 1994)
c
c  Purpose: Dispatch driver for 1D/2D/3D AMR prolongation from coarse
c    field `parent` onto fine `grid` subgrid block `[pstart, pend]`.
c
c  Schemes (imethod):
c    0 (ThirdOrderA):  Triangular-shaped-cloud (`tscint1d/2d/3d`)
c    1 (SecondOrderA): Second-order linear/quadratic (`interp1d/2d/3d`)
c    2 (SecondOrderB): Conservative positive linear (`int_lin3d` in 3D,
c                      or `interp*d` fallback when `iposflag == 2`)
c    3 (SecondOrderC): Cloud-in-cell interpolation (`cicinterp`)
c    4 (FirstOrderA):  Nearest-grid-point (`ngpinterp`)
c
c  Algorithm Steps:
c    Step 1: Validate dimensionality (1..3), scheme imethod (0..4),
c            1-cell parent halo bounds, and refine-aligned pstart.
c    Step 2: Dispatch to the selected 1D/2D/3D prolongation kernel,
c            adding +1 to convert 0-based C++ indices to 1-based Fortran.
c
c  Inputs/Preconditions:
c    pdims(ndim), gdims(ndim)     - parent and fine grid dimensions
c    pstart, pend, gstart(ndim)   - 0-based offsets in fine-grid units
c    refine(ndim)                 - integer refinement factors
c    work                         - scratch of size prod(gdims/refine+1)
c    iposflag                     - 0=none, 1=positivity, 2=monotonicity
c    ierror                       - error output from interp3d
c    Serial grid-local CPU routine; assumes block-aligned parent span.
c=======================================================================
      subroutine interpolate(ndim, parent, pdims, pstart, pend, refine,
     &                       grid, gdims, gstart, work, imethod,
     &                       iposflag, ierror)
        implicit NONE
#include "fortran_types.def"
c
c  arguements
c
        integer(kind=4) imethod, iposflag, ndim, ierror
        integer(kind=4) pdims(ndim), pstart(ndim), pend(ndim), refine(ndim),
     &          gdims(ndim), gstart(ndim)
        R_PREC    grid(1), parent(1), work(1)
c
c  locals
c
        integer(kind=4) i
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////////
c=======================================================================
c
c     Step 1: Validate dimensionality, scheme index, 1-cell parent halo
c     bounds, and refine-aligned pstart offsets.
        if (ndim .lt. 1 .or. ndim .gt. 3) then
          write (6,*) "INTERPOLATE: ERROR ndim =", ndim
          ERROR_MESSAGE
        endif
c
c  Error check for interpolation method
c
        if (imethod .lt. 0 .or. imethod .gt. 4) then
          write (6,*) "INTERPOLATE: ERROR imethod =", imethod
          ERROR_MESSAGE
        endif
c
c  Error check for bounds (must have one parent cell on each side)
c
        do i = 1, ndim
          if (pstart(i) .lt. refine(i) .or.
     &        pend(i) .ge. (pdims(i)-1)*refine(i)) then
            write(6,1030) pstart(i), pend(i), pdims(i), i
 1030       format("INTERPOLATE: ERROR pstart =", i5, "  pend =", i5,
     &             "  pdims =", i5, "  i =", i2)
            ERROR_MESSAGE
          endif
        enddo
c
c  Error check for self-consistent interpolation indexes
c
        do i = 1, ndim
          if (int(pstart(i)/refine(i),4)*refine(i) /= pstart(i)) then
            write(6,*) "INTERPOLATE: ERROR pstart(i) =", pstart(i),
     &                 " refine(i) =", refine(i), " i =", i
            ERROR_MESSAGE
          endif
        enddo
c
c     Step 2: Dispatch to the chosen prolongation scheme, adding +1 to
c     convert 0-based C++ indices to 1-based Fortran.
c     Scheme A (imethod=0): ThirdOrderA TSC interpolation.
        if (imethod .eq. 0) then
c
          if (ndim .eq. 1) call tscint1d(parent, pdims(1),
     &           pstart(1)+1, pend(1)+1, refine(1),
     &           grid, gdims(1), gstart(1)+1)
c
          if (ndim .eq. 2) call tscint2d(parent, pdims(1), pdims(2),
     &         pstart(1)+1, pstart(2)+1,
     &         pend(1)+1, pend(2)+1,
     &         refine(1), refine(2),
     &         grid, gdims(1), gdims(2),
     &         gstart(1)+1, gstart(2)+1)
c
          if (ndim .eq. 3) call tscint3d(parent,
     &         pdims(1), pdims(2), pdims(3),
     &         pstart(1)+1, pstart(2)+1, pstart(3)+1,
     &         pend(1)+1, pend(2)+1, pend(3)+1,
     &         refine(1), refine(2), refine(3),
     &         grid, gdims(1), gdims(2), gdims(3),
     &         gstart(1)+1, gstart(2)+1, gstart(3)+1)
c
        endif
c
c  B) SecondOrderA
c
        if (imethod .eq. 1 .or.
     &      (imethod .eq. 2 .and. iposflag .eq. 2)) then
c
          if (ndim .eq. 1) call interp1d(parent, work,
     &                             pdims(1),
     &                             pstart(1)+1,
     &                             pend(1)+1,
     &                             refine(1),
     &                             grid, gdims(1),
     &                             gstart(1)+1,
     &                             gdims(1)/refine(1)+1)
c
          if (ndim .eq. 2) call interp2d(parent, work,
     &                             pdims(1), pdims(2),
     &                             pstart(1)+1, pstart(2)+1,
     &                             pend(1)+1, pend(2)+1,
     &                             refine(1), refine(2),
     &                             grid, gdims(1), gdims(2),
     &                             gstart(1)+1, gstart(2)+1,
     &                             gdims(1)/refine(1)+1,
     &                             gdims(2)/refine(2)+1)
c
          if (ndim .eq. 3) call interp3d(parent, work,
     &         pdims(1), pdims(2), pdims(3),
     &         pstart(1)+1, pstart(2)+1, pstart(3)+1,
     &         pend(1)+1, pend(2)+1, pend(3)+1,
     &         refine(1), refine(2), refine(3),
     &         grid, gdims(1), gdims(2), gdims(3),
     &         gstart(1)+1, gstart(2)+1, gstart(3)+1,
     &         gdims(1)/refine(1)+1,
     &         gdims(2)/refine(2)+1,
     &         gdims(3)/refine(3)+1, ierror)
c
        endif
c
c  C) SecondOrderB
c
        if (imethod .eq. 2 .and. iposflag .ne. 2) then
c
#if 0
          if (ndim .eq. 1) call interp1d(parent, work,
     &         pdims(1),
     &         pstart(1)+1,
     &         pend(1)+1,
     &         refine(1),
     &         grid, gdims(1),
     &         gstart(1)+1,
     &         gdims(1)/refine(1)+1)
c
          if (ndim .eq. 2) call interp2d(parent, work,
     &         pdims(1), pdims(2),
     &         pstart(1)+1, pstart(2)+1,
     &         pend(1)+1, pend(2)+1,
     &         refine(1), refine(2),
     &         grid, gdims(1), gdims(2),
     &         gstart(1)+1, gstart(2)+1,
     &         gdims(1)/refine(1)+1,
     &         gdims(2)/refine(2)+1)
#endif
          if (ndim .ne. 3) then
            write(6,*) 'INTERPOLATE: imethod=2 only for 3d'
            ERROR_MESSAGE
          endif
c
          if (ndim .eq. 3) call int_lin3d(parent, work,
     &         pdims(1), pdims(2), pdims(3),
     &         pstart(1)+1, pstart(2)+1, pstart(3)+1,
     &         pend(1)+1, pend(2)+1, pend(3)+1,
     &         refine(1), refine(2), refine(3),
     &         grid, gdims(1), gdims(2), gdims(3),
     &         gstart(1)+1, gstart(2)+1, gstart(3)+1,
     &         gdims(1)/refine(1)+1,
     &         gdims(2)/refine(2)+1,
     &         gdims(3)/refine(3)+1, iposflag)
c
        endif
c
c  D) SecondOrderC
c
        if (imethod .eq. 3) then
c
          call cicinterp(parent, pdims(1), pdims(2), pdims(3), ndim,
     &         pstart(1)+1, pstart(2)+1, pstart(3)+1,
     &         pend(1)+1, pend(2)+1, pend(3)+1,
     &         refine(1), refine(2), refine(3),
     &         grid, gdims(1), gdims(2), gdims(3),
     &         gstart(1)+1, gstart(2)+1, gstart(3)+1,
     &         iposflag)
c
        endif
c
c  E) FirstOrderA
c
        if (imethod .eq. 4) then
c
          call ngpinterp(parent, pdims(1), pdims(2), pdims(3), ndim,
     &         pstart(1)+1, pstart(2)+1, pstart(3)+1,
     &         pend(1)+1, pend(2)+1, pend(3)+1,
     &         refine(1), refine(2), refine(3),
     &         grid, gdims(1), gdims(2), gdims(3),
     &         gstart(1)+1, gstart(2)+1, gstart(3)+1)
c
        endif
c
        return
      end
