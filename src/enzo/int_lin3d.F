#include "fortran.def"
#include "error.def"

c=======================================================================
c  SUBROUTINE INT_LIN3D (written by Greg Bryan, July 1995)
c
c  Purpose: Performs conservative, optionally positive-preserving 3D
c    trilinear AMR prolongation from coarse field `parent` onto a
c    block-aligned subgrid region of `grid`.
c
c  Discretization: Averages 2x2x2 parent cell centers to coarse cell
c    corners in `work`, computes four diagonal differences `delf0..3`
c    per coarse cell, enforces positivity (clamping excursions at
c    0.8*fbar when `iposflag == 1`), adjusts opposing diagonal slopes via
c    chi1..3 and frac so the trilinear interpolant preserves the coarse
c    cell mean `fbar`, and evaluates subcell values.
c
c  Algorithm Steps:
c    Step 1: Validate refinement factors and compute coarse block sizes
c            and zero-based parent start offsets.
c    Step 2: Average 2x2x2 parent cell centers onto coarse cell corners.
c    Step 3: Compute diagonal differences and apply positivity clamp.
c    Step 4: Adjust compatible diagonal slopes to bound extrema.
c    Step 5: Reconstruct linear slopes (fx, fy, fz) and prolong to
c            the refined subgrid, aborting if positivity fails.
c
c  Inputs/Preconditions:
c    parent(dim1..3)     - coarse source field (needs 1-cell halo)
c    work(wdim1..3)      - corner scratch of size (pdim1..3 + 1)
c    start1..3, end1..3  - 1-based fine-index bounds (block-aligned)
c    refine1..3          - integer refinement factors (<= MAX_REFINE=32)
c    gdim1..3, gstart1..3- destination array shape and 1-based offset
c    iposflag            - 1 to enforce positive subcell values
c    Serial grid-local CPU routine; conserves cell-averaged quantities.
c=======================================================================
      subroutine int_lin3d(parent, work, dim1, dim2, dim3,
     &                    start1, start2, start3,
     &                    end1, end2, end3,
     &                    refine1, refine2, refine3, grid,
     &                    gdim1, gdim2, gdim3,
     &                    gstart1, gstart2, gstart3,
     &                    wdim1, wdim2, wdim3, iposflag)
        implicit NONE
#include "fortran_types.def"
c
        integer(kind=4) MAX_REFINE
        parameter (MAX_REFINE = 32)
c
c-----------------------------------------------------------------------
c
c  arguments
c
        integer(kind=4) dim1, dim2, dim3, start1, start2, start3,
     &          end1, end2, end3, refine1, refine2, refine3,
     &          gdim1, gdim2, gdim3, gstart1, gstart2, gstart3,
     &          wdim1, wdim2, wdim3, iposflag
        R_PREC    parent(dim1, dim2, dim3), grid(gdim1, gdim2, gdim3),
     &          work(wdim1, wdim2, wdim3)
c
c  locals
c
        integer(kind=4) i, i1, j, j1, k, k1, pstart1, pstart2, pstart3,
     &          pdim1, pdim2, pdim3
        R_PREC    chi1, chi2, chi3,
     &          delf0, delf1, delf1new, delf2, delf2new, delf3, delf3new,
     &          fbar, frac, fx, fy, fz, s, sprime
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////////
c=======================================================================
c
c     Step 1: Validate refinement factors against MAX_REFINE, then
c     compute coarse block dimensions and zero-based parent offsets.
        if (refine1 .gt. MAX_REFINE .or. refine2 .gt. MAX_REFINE .or.
     &      refine2 .gt. MAX_REFINE) then
          write (6,*) "interp3d: Error: refine1,2 or 3 > MAX_REFINE"
          ERROR_MESSAGE
        endif

        pdim1 = (end1-start1+1)/refine1
        pdim2 = (end2-start2+1)/refine2
        pdim3 = (end3-start3+1)/refine3

        pstart1 = (start1-1)/refine1
        pstart2 = (start2-1)/refine2
        pstart3 = (start3-1)/refine3

c     Step 2: Average 2x2x2 parent cell centers to coarse cell corners.
        do k = 1, pdim3+1
          do j = 1, pdim2+1
            do i = 1, pdim1+1
              work(i, j, k) = 0.125_RKIND*(
     &                  parent(pstart1+i-1, pstart2+j-1, pstart3+k-1) +
     &                  parent(pstart1+i-1, pstart2+j-1, pstart3+k  ) +
     &                  parent(pstart1+i-1, pstart2+j  , pstart3+k-1) +
     &                  parent(pstart1+i-1, pstart2+j  , pstart3+k  ) +
     &                  parent(pstart1+i  , pstart2+j-1, pstart3+k-1) +
     &                  parent(pstart1+i  , pstart2+j-1, pstart3+k  ) +
     &                  parent(pstart1+i  , pstart2+j  , pstart3+k-1) +
     &                  parent(pstart1+i  , pstart2+j  , pstart3+k  )
     &                              )
            enddo
          enddo
        enddo
c
c     Step 3: Loop over coarse cells, compute diagonal differences,
c     and optionally clamp excursions at 0.8*fbar for positivity.
        do k = 1, pdim3
          do j = 1, pdim2
            do i = 1, pdim1
              fbar  = parent(pstart1+i, pstart2+j, pstart3+k)

              delf0=0.5_RKIND*(work(i+1, j+1, k+1)-work(i  , j  , k  ))
              delf1=0.5_RKIND*(work(i  , j+1, k+1)-work(i+1, j  , k  ))
              delf2=0.5_RKIND*(work(i+1, j  , k+1)-work(i  , j+1, k  ))
              delf3=0.5_RKIND*(work(i+1, j+1, k  )-work(i  , j  , k+1))

              if (iposflag .eq. 1) then
                if (fbar + delf0 .lt. 0.0) delf0 = -0.8_RKIND*fbar
                if (fbar - delf0 .lt. 0.0) delf0 =  0.8_RKIND*fbar

                if (fbar + delf1 .lt. 0.0) delf1 = -0.8_RKIND*fbar
                if (fbar - delf1 .lt. 0.0) delf1 =  0.8_RKIND*fbar

                if (fbar + delf2 .lt. 0.0) delf2 = -0.8_RKIND*fbar
                if (fbar - delf2 .lt. 0.0) delf2 =  0.8_RKIND*fbar

                if (fbar + delf3 .lt. 0.0) delf3 = -0.8_RKIND*fbar
                if (fbar - delf3 .lt. 0.0) delf3 =  0.8_RKIND*fbar
              endif

c     Step 4: Limit opposing diagonal slopes (s, sprime, chi1..3,
c     frac) so the reconstructed cell corners remain bounded.
              if (delf0 .eq. 0._RKIND)
     &             delf0 = sign(REAL(tiny,RKIND), delf0+delf1+delf2)
              s = (delf1 + delf2 + delf3) / delf0
              sprime = min(max(s, 0._RKIND), 1._RKIND)

              chi1 = 1._RKIND
              chi2 = 1._RKIND
              chi3 = 1._RKIND
              if (delf1/delf0 .ge. 0._RKIND) chi1 = 0._RKIND
              if (delf2/delf0 .ge. 0._RKIND) chi2 = 0._RKIND
              if (delf3/delf0 .ge. 0._RKIND) chi3 = 0._RKIND

              chi1 = (1._RKIND-sprime)*chi1 + sprime*(1._RKIND-chi1)
              chi2 = (1._RKIND-sprime)*chi2 + sprime*(1._RKIND-chi2)
              chi3 = (1._RKIND-sprime)*chi3 + sprime*(1._RKIND-chi3)

              if (sprime .ne. 0._RKIND .and. sprime .ne. 1._RKIND) then
                chi1 = 0._RKIND
                chi2 = 0._RKIND
                chi3 = 0._RKIND
              endif

              frac = - ( (-delf0*sprime) + (1._RKIND-chi1)*delf1
     &                                   + (1._RKIND-chi2)*delf2
     &                                   + (1._RKIND-chi3)*delf3 ) /
     &          (chi1*delf1 + chi2*delf2 + chi3*delf3 + tiny)

              frac = min(frac, 1._RKIND)

              delf1new = frac*chi1*delf1 + (1._RKIND-chi1)*delf1
              delf2new = frac*chi2*delf2 + (1._RKIND-chi2)*delf2
              delf3new = frac*chi3*delf3 + (1._RKIND-chi3)*delf3

c     Step 5: Compute linear gradients (fx, fy, fz) and prolong onto
c     fine subgrid cells, aborting on non-positive values if iposflag=1.
              fx = delf2new + delf3new
              fy = delf1new + delf3new
              fz = delf1new + delf2new

              do k1 = 0, refine3-1
                do j1 = 0, refine2-1
                  do i1 = 0, refine1-1
                    grid(gstart1+(i-1)*refine1+i1,
     &                   gstart2+(j-1)*refine2+j1,
     &                   gstart3+(k-1)*refine3+k1) = (fbar +
     &                   (REAL(i1,RKIND) + 0.5_RKIND -
     &                    0.5_RKIND*REAL(refine1,RKIND)) /
     &                    REAL(refine1,RKIND)*fx +
     &                   (REAL(j1,RKIND) + 0.5_RKIND -
     &                    0.5_RKIND*REAL(refine2,RKIND)) /
     &                    REAL(refine2,RKIND)*fy +
     &                   (REAL(k1,RKIND) + 0.5_RKIND -
     &                    0.5_RKIND*REAL(refine3,RKIND)) /
     &                    REAL(refine3,RKIND)*fz )
                    if (iposflag .eq. 1 .and.
     &                   grid(gstart1+(i-1)*refine1+i1,
     &                      gstart2+(j-1)*refine2+j1,
     &                      gstart3+(k-1)*refine3+k1) .le. 0.0) then
                      write(6,*) 'INTLIN3D:',fbar,i1,j1,k1
                      write(6,*) delf0,delf1,delf2,delf3
                      write(6,*) delf1new, delf2new, delf3new
                      write(6,*) fx,fy,fz
                      write(6,*) chi1,chi2,chi3
                      write(6,*) frac, s, sprime
                      ERROR_MESSAGE
                    endif
                  enddo
                enddo
              enddo
c
            enddo
          enddo
        enddo
c
        return
      end
