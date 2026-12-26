#include "fortran.def"
#include "error.def"

c=======================================================================
c///////////////////////  SUBROUTINE TSCINT2D  \\\\\\\\\\\\\\\\\\\\\\\\\
c
c  PURPOSE:
c     Prolongates a 2D coarse `parent(dim1,dim2)` field onto a refined
c     child `grid(gdim1,gdim2)` over whole parent-cell blocks using a
c     conservative, monotonic 2D Triangular-Shaped-Cloud (TSC) stencil,
c     invoked by `interpolate.F`.
c
c  DISCRETIZATION & CONSTRAINTS:
c     Evaluates the 9-point tensor-product cubic TSC kernel
c     (`coefm, coef0, coefp` along each axis, normalized by subcell
c     volume `dV = 1/(refine1*refine2)`), restores exact parent-cell
c     volume integrals via additive block residuals, and enforces
c     monotonicity over `num_iter = 2` alternating i/j sweeps by
c     blending subcell profiles toward line averages (`temp`) when
c     end subcells overshoot neighbors. Assumes refine1 = refine2 <= 32.
c
c  INPUTS / OUTPUTS:
c     parent(dim1,dim2) - coarse parent field (input, code units)
c     start1..end2      - 1-based child-cell bounds (parent-aligned)
c     refine1, refine2  - integer(kind=4) refinement factors (<= 32)
c     grid(gdim1,gdim2) - refined child field (output)
c     gstart1, gstart2  - 1-based starting offsets in `grid`
c
c  ALGORITHM STEPS:
c     Step 1: Validate refinement factors and compute 1D TSC weights.
c     Step 2: Apply 9-point tensor-product TSC interpolation to `grid`.
c     Step 3: Apply per-parent-cell additive conservation correction.
c     Step 4: Run `num_iter` alternating i- and j-monotonicity sweeps.
c     Step 5: Rescale by `refine1 * refine2` to undo subcell volume factor.
c
c  RESIDENCY & INVARIANTS:
c     Pure serial Fortran kernel with no MPI or OpenMP calls. Uses 1D
c     work arrays `temp` and `fraction` sized to MAX_ANY_SINGLE_DIRECTION.
c-----------------------------------------------------------------------
c
      subroutine tscint2d(parent, dim1, dim2, start1, start2,
     &                    end1, end2, refine1, refine2, grid,
     &                    gdim1, gdim2, gstart1, gstart2)
c
        implicit NONE
#include "fortran_types.def"
c
        integer(kind=4) ijkn, MAX_REFINE, num_iter
        parameter (ijkn = MAX_ANY_SINGLE_DIRECTION, num_iter = 2)
        parameter (MAX_REFINE = 32)
c
c-----------------------------------------------------------------------
c
c  arguments
c
        integer(kind=4) dim1, dim2, start1, start2, end1, end2,
     &          refine1, refine2, gdim1, gdim2, gstart1, gstart2
        R_PREC    parent(dim1, dim2), grid(gdim1, gdim2)
c
c  locals
c
        integer(kind=4) i, icoef, igrid, iparent, isub, iter,
     &          j, jcoef, jgrid, jparent, jsub, k
        R_PREC coefm1(MAX_REFINE), coefp1(MAX_REFINE), coef01(MAX_REFINE),
     &         coefm2(MAX_REFINE), coefp2(MAX_REFINE), coef02(MAX_REFINE),
     &         del1left, del2left, del1right, del2right, dV, factor, sum
        R_PREC   temp(ijkn), fraction(ijkn)
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////////
c=======================================================================
c
c  Step 1: Validate refinement factors and compute 1D TSC weights.
c
        if (refine1 .gt. MAX_REFINE .or. refine2 .gt. MAX_REFINE) then
          write (6,*) "tscint2d: Error: refine1 or 2 > MAX_REFINE"
          ERROR_MESSAGE
        endif
c
c  Compute constants
c
        do i = 0, refine1-1
          coefm1(i+1) = REAL((refine1-i)**3 - (refine1-i-1)**3,RKIND)/
     &                  REAL(6*refine1**3                     ,RKIND)
          coefp1(i+1) = REAL(3*i**2 + 3*i + 1,RKIND)                 /
     &                  REAL(6*refine1**3                     ,RKIND)
          coef01(i+1) = 1._RKIND/refine1 - coefm1(i+1) - coefp1(i+1)
        enddo
c
        do i = 0, refine2-1
          coefm2(i+1) = REAL((refine2-i)**3 - (refine2-i-1)**3,RKIND)/
     &                  REAL(6*refine2**3                     ,RKIND)
          coefp2(i+1) = REAL(3*i**2 + 3*i + 1,RKIND)                 /
     &                  REAL(6*refine2**3                     ,RKIND)
          coef02(i+1) = 1._RKIND/refine2 - coefm2(i+1) - coefp2(i+1)
        enddo
c
c  Step 2: Apply 9-point tensor-product TSC interpolation to grid.
c
        do j = start2, end2
          jparent = (j-1)/refine2 + 1
          jcoef   = j - (jparent-1)*refine2
          do i = start1, end1
            iparent = (i-1)/refine1 + 1
            icoef   = i - (iparent-1)*refine1
            grid(i-start1+gstart1, j-start2+gstart2) =
     &       coefm1(icoef)*coefm2(jcoef)*parent(iparent-1, jparent-1) +
     &       coefm1(icoef)*coef02(jcoef)*parent(iparent-1, jparent  ) +
     &       coefm1(icoef)*coefp2(jcoef)*parent(iparent-1, jparent+1) +
     &       coef01(icoef)*coefm2(jcoef)*parent(iparent  , jparent-1) +
     &       coef01(icoef)*coef02(jcoef)*parent(iparent  , jparent  ) +
     &       coef01(icoef)*coefp2(jcoef)*parent(iparent  , jparent+1) +
     &       coefp1(icoef)*coefm2(jcoef)*parent(iparent+1, jparent-1) +
     &       coefp1(icoef)*coef02(jcoef)*parent(iparent+1, jparent  ) +
     &       coefp1(icoef)*coefp2(jcoef)*parent(iparent+1, jparent+1)
          enddo
        enddo
c
c  Step 3: Apply per-parent-cell additive conservation correction.
c
        do j = start2, end2, refine2
          do i = start1, end1, refine1
            sum = 0._RKIND
            do jsub = 0, refine2-1
              do isub = 0, refine1-1
                sum = sum + grid(i-start1+gstart1+isub,
     &                           j-start2+gstart2+jsub )
              enddo
            enddo
            factor = (parent((i-1)/refine1+1, (j-1)/refine2+1) - sum)/
     &                REAL(refine1*refine2,RKIND)
            do jsub = 0, refine2-1
              do isub = 0, refine1-1
c                  grid(i-start1+gstart1+isub, j-start2+gstart2+jsub) =
c     &             grid(i-start1+gstart1+isub, j-start2+gstart2+jsub)*
c     &             parent((i-1)/refine1+1, (j-1)/refine2+1)/
c     &             (sum + tiny)
                grid(i-start1+gstart1+isub, j-start2+gstart2+jsub) =
     &           grid(i-start1+gstart1+isub, j-start2+gstart2+jsub) +
     &           factor
              enddo
            enddo
          enddo
        enddo
c
c  Step 4: Run num_iter alternating i- and j-monotonicity sweeps.
c
        dV = 1.0/REAL(refine1*refine2,RKIND)
        do iter = 1, num_iter
c
c  1) Do it first in the i direction
c
          do j = start2, end2
            jparent = (j-1)/refine2+1
            jgrid   = j-start2+gstart2
c
c        Compute the average along a single line of the interpolated values
c           a) zero temp space
c           b) average over one line of the interpolated grid in i direction
c
            do i = 1, (end1-start1+1)/refine1
              temp(i) = 0._RKIND
            enddo
            do i = start1, end1
              temp((i-start1)/refine1 + 1) = temp((i-start1)/refine1 + 1)
     &           + grid(i-start1+gstart1, jgrid)/REAL(refine1,RKIND)
            enddo
c
c        Check to see if the end of the distribution is a local maxima
c         (compared to the nearest interpolated grid point to the left
c          and the mean value along this interpolated line -- computed above).
c
            do i = start1, end1, refine1
              if (i .eq. start1) then
                del1left = parent((i-1)/refine1, jparent)*dV -
     &                     grid(i-start1+gstart1  , jgrid)
              else
                del1left = grid(i-start1+gstart1-1, jgrid) -
     &                     grid(i-start1+gstart1  , jgrid)
              endif
              del2left = temp((i-start1)/refine1+1) -
     &                   grid(i-start1+gstart1, jgrid)
              if (abs(del2left) .lt. tiny)
     &             del2left = sign(REAL(tiny,RKIND), del2left)
              fraction((i-start1)/refine1 + 1) =
     &             min(max(del1left/del2left, 0._RKIND), 1._RKIND)
            enddo
c
c        repeat for right side of each distribution
c
            do i = start1, end1, refine1
              if (i .eq. end1-refine1+1) then
                del1right = parent((i-1)/refine1+2, jparent)*dV -
     &                      grid(i-start1+gstart1+refine1-1, jgrid)
              else
                del1right = grid(i-start1+gstart1+refine1  , jgrid) -
     &                      grid(i-start1+gstart1+refine1-1, jgrid)
              endif
              del2right = temp((i-start1)/refine1+1) -
     &             grid(i-start1+gstart1+refine1-1, jgrid)
              if (abs(del2right) .lt. tiny) del2right =
     &             sign(REAL(tiny,RKIND), del2right)
              fraction((i-start1)/refine1 + 1) = max(
     &                      min(max(del1right/del2right, 0._RKIND),
     &                      1._RKIND), fraction((i-start1)/refine1 + 1) )
            enddo
c
c        Modify distributions based on the computed fraction decrease
c
            do i = start1, end1
              grid(i-start1+gstart1, jgrid) =
     &           temp((i-start1)/refine1+1)
     &             *        fraction((i-start1)/refine1+1) +
     &           grid(i-start1+gstart1, jgrid)
     &             * (1._RKIND - fraction((i-start1)/refine1+1) )
            enddo
          enddo
c
c  2) Repeat for the j-direction
c
          do i = start1, end1
            iparent = (i-1)/refine1+1
            igrid   = i-start1+gstart1
c
c        Compute the average along a single line of the interpolated values
c
            do j = 1, (end2-start2+1)/refine2
              temp(j) = 0._RKIND
            enddo
            do j = start2, end2
              temp((j-start2)/refine2 + 1) = temp((j-start2)/refine2 + 1)
     &           + grid(igrid, j-start2+gstart2)/REAL(refine2,RKIND)
            enddo
c
c        Check to see if the end of the distribution is a local maxima
c         (compared to the nearest interpolated grid point to the left
c          and the mean value along this interpolated line -- computed above).
c
            do j = start2, end2, refine2
              if (j .eq. start2) then
                del1left = parent(iparent, (j-1)/refine2)*dV -
     &                     grid(igrid, j-start2+gstart2  )
              else
                del1left = grid(igrid, j-start2+gstart2-1) -
     &                     grid(igrid, j-start2+gstart2  )
              endif
              del2left = temp((j-start2)/refine2+1) -
     &                   grid(igrid, j-start2+gstart2)
              if (abs(del2left) .lt. tiny)
     &             del2left = sign(REAL(tiny,RKIND), del2left)
              fraction((j-start2)/refine2 + 1) =
     &             min(max(del1left/del2left, 0._RKIND), 1._RKIND)
            enddo
c
c        repeat for right side of each distribution
c
            do j = start2, end2, refine2
              if (j .eq. end2-refine2+1) then
                del1right = parent(iparent, (j-1)/refine2+2)*dV -
     &                      grid(igrid, j-start2+gstart2+refine2-1)
              else
                del1right = grid(igrid, j-start2+gstart2+refine2  ) -
     &                      grid(igrid, j-start2+gstart2+refine2-1)
              endif
              del2right = temp((j-start2)/refine2+1) -
     &             grid(igrid, j-start2+gstart2+refine2-1)
              if (abs(del2right) .lt. tiny) del2right =
     &             sign(REAL(tiny,RKIND), del2right)
              fraction((j-start2)/refine2 + 1) = max(
     &                      min(max(del1right/del2right, 0._RKIND),
     &                      1._RKIND), fraction((j-start2)/refine2 + 1) )
            enddo
c
c        Modify distributions based on the computed fraction decrease
c
            do j = start2, end2
              grid(igrid, j-start2+gstart2) =
     &           temp((j-start2)/refine2+1)
     &             *        fraction((j-start2)/refine2+1) +
     &           grid(igrid, j-start2+gstart2)
     &             * (1._RKIND - fraction((j-start2)/refine2+1))
            enddo
          enddo
c
c     Next iteration
c
        enddo
c
c  Step 5: Rescale by refine1 * refine2 to undo subcell volume factor.
c
        do j = gstart2, gstart2 + end2-start2
          do i = gstart1, gstart1 + end1-start1
            grid(i,j) = grid(i,j) * refine1*refine2
          enddo
        enddo
c
        return
      end
