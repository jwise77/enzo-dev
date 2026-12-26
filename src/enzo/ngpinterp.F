#include "fortran.def"
c=======================================================================
c     SUBROUTINE NGPINTERP
c
c     written by: Greg Bryan (May, 1995)
c
c     PURPOSE: Prolongate parent field onto refined grid in 1D/2D/3D using
c     piecewise-constant nearest-grid-point (NGP) sampling:
c       grid(i - start + gstart) = parent((i - 1) / refine + 1)
c     NOTE: Interpolation must be done in blocks aligned with the parent
c     grid (1-based subgrid index ranges start1..end1).
c
c     INPUTS:
c       ndim        - spatial rank (1, 2, or 3)
c       parent      - coarse parent field (dim1, dim2, dim3)
c       dim1,2,3    - declared dimensions of parent
c       start1,2,3  - starting indices in refined coordinates (1-based)
c       end1,2,3    - ending indices in refined coordinates (1-based)
c       refine1,2,3 - integer(kind=4) refinement factors
c       gdim1,2,3   - declared dimensions of output grid
c       gstart1,2,3 - starting offsets of refined region in grid (1-based)
c     OUTPUTS:
c       grid        - prolonged refined field (gdim1, gdim2, gdim3)
c=======================================================================
      subroutine ngpinterp(parent, dim1, dim2, dim3, ndim,
     &                    start1, start2, start3,
     &                    end1, end2, end3,
     &                    refine1, refine2, refine3, grid,
     &                    gdim1, gdim2, gdim3,
     &                    gstart1, gstart2, gstart3)
        implicit NONE
#include "fortran_types.def"
c
c-----------------------------------------------------------------------
c
c  arguments
c
        integer(kind=4) dim1, dim2, dim3, start1, start2, start3, ndim,
     &          end1, end2, end3, refine1, refine2, refine3,
     &          gdim1, gdim2, gdim3, gstart1, gstart2, gstart3
        R_PREC    parent(dim1, dim2, dim3), grid(gdim1, gdim2, gdim3)
c
c  locals
c
        integer(kind=4) i, j, k, iparent, jparent, kparent
        R_PREC    dx, dy, dz, xpos, ypos, zpos
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////////
c=======================================================================
c
c  Loop over area to be refined and interpolate
c
c     1d)
c
        if (ndim .eq. 1) then
c
          do i = start1, end1
            iparent = (i-1)/refine1 + 1
            grid(i-start1+gstart1, 1, 1) = parent(iparent  , 1, 1)
          enddo
c
        endif
c
c     2d)
c
        if (ndim .eq. 2) then
c
          do j = start2, end2
            jparent = (j-1)/refine2 + 1
c
            do i = start1, end1
              iparent = (i-1)/refine1 + 1
c
              grid(i-start1+gstart1, j-start2+gstart2, 1) =
     &             parent(iparent  , jparent  , 1)
c
            enddo
          enddo
c
        endif
c
c     3d)
c
        if (ndim .eq. 3) then
          do k = start3, end3
            kparent = (k-1)/refine3 + 1
c
            do j = start2, end2
              jparent = (j-1)/refine2 + 1
c
              do i = start1, end1
                iparent = (i-1)/refine1 + 1
c
                grid(i-start1+gstart1, j-start2+gstart2, k-start3+gstart3) =
     &                             parent(iparent  , jparent  , kparent  )
c
              enddo
            enddo
          enddo
        endif
c
        return
      end
