#include "fortran.def"
c=======================================================================
c  PERFORMS A 3D CIC-LIKE INTERPOLATION FROM THE FIELD PARENT TO GRID
c
c     written by: Greg Bryan (May, 1995)
c
c  PURPOSE: Second-order linear/bilinear/trilinear CIC prolongation from
c     coarse parent onto refined grid (code field units). Restriction:
c     the target region [start*, end*] must span whole parent-grid blocks.
c     Runs on host for 1D, 2D, or 3D fields.
c
c  INPUTS:
c     ndim        - rank of fields (1, 2, or 3)
c     parent      - parent field array(dim1, dim2, dim3)
c     start1,2,3  - 1-based starting indices in units of refined grid
c     end1,2,3    - 1-based ending indices in units of refined grid
c     refine1,2,3 - integer refinement factors along each axis
c     gdim1,2,3   - declared dimensions of output grid
c     gstart1,2,3 - 1-based starting offset of refined region in grid
c     ishift      - staggering: 0 = cell-centered, 1/2/3 = x/y/z face
c
c  OUTPUTS:
c     grid        - refined grid array(gdim1, gdim2, gdim3)
c=======================================================================
      subroutine cicinterp(parent, dim1, dim2, dim3, ndim,
     &                    start1, start2, start3,
     &                    end1, end2, end3,
     &                    refine1, refine2, refine3, grid,
     &                    gdim1, gdim2, gdim3,
     &                    gstart1, gstart2, gstart3, ishift)
c-----------------------------------------------------------------------
        implicit NONE
#include "fortran_types.def"
c
c-----------------------------------------------------------------------
c
c  arguments
c
        integer(kind=4) dim1, dim2, dim3, start1, start2, start3, ndim,
     &          end1, end2, end3, refine1, refine2, refine3,
     &          gdim1, gdim2, gdim3, gstart1, gstart2, gstart3, ishift
        R_PREC    parent(dim1, dim2, dim3), grid(gdim1, gdim2, gdim3)
c
c  locals
c
        integer(kind=4) i, j, k, iparent, jparent, kparent
        R_PREC    dx, dy, dz, xpos, ypos, zpos, xshift, yshift, zshift
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////////
c=======================================================================
c
        xshift = 0.5_RKIND
        yshift = 0.5_RKIND
        zshift = 0.5_RKIND
        if (ishift .eq. 1) xshift = 1._RKIND
        if (ishift .eq. 2) yshift = 1._RKIND
        if (ishift .eq. 3) zshift = 1._RKIND
c
c  Loop over area to be refined and interpolate
c
c     1D linear CIC interpolation via staggered parent index and weight
c
        if (ndim .eq. 1) then
c
          do i = start1, end1
            xpos    = (REAL(i,RKIND)-xshift)/REAL(refine1,RKIND)
     &           + 1._RKIND
            iparent = int(xpos-(1._RKIND-xshift),4)
            dx      = REAL(iparent,RKIND) - xpos + 2._RKIND - xshift
c
            grid(i-start1+gstart1, 1, 1) =
     &                 dx  * parent(iparent  , 1, 1) +
     &           (1._RKIND-dx) * parent(iparent+1, 1, 1)
          enddo
c
        endif
c
c     2D bilinear CIC interpolation across four surrounding parent cells
c
        if (ndim .eq. 2) then
c
          do j = start2, end2
            ypos    = (REAL(j,RKIND)-yshift)/REAL(refine2,RKIND)
     &            + 1._RKIND
            jparent = int(ypos-(1._RKIND-yshift),4)
            dy      = REAL(jparent,RKIND) - ypos + 2._RKIND - yshift
c
            do i = start1, end1
              xpos = (REAL(i,RKIND)-xshift)/REAL(refine1,RKIND)
     &              + 1._RKIND
              iparent = int(xpos-(1._RKIND-xshift),4)
              dx      = REAL(iparent,RKIND) - xpos + 2._RKIND - xshift
c
              grid(i-start1+gstart1, j-start2+gstart2, 1) =
     &           dx *      dy * parent(iparent  , jparent  , 1) +
     &        (1._RKIND-dx)*      dy * parent(iparent+1, jparent  , 1) +
     &           dx *(1._RKIND-dy)* parent(iparent  , jparent+1, 1) +
     &        (1._RKIND-dx)*(1._RKIND-dy)* parent(iparent+1, jparent+1, 1)
c
            enddo
          enddo
c
        endif
c
c     3D trilinear CIC interpolation across eight surrounding parent cells
c
        if (ndim .eq. 3) then
          do k = start3, end3
            zpos    = (REAL(k,RKIND)-zshift)/REAL(refine3,RKIND) + 1._RKIND
            kparent = int(zpos-(1._RKIND-zshift),4)
            dz      = REAL(kparent,RKIND) - zpos + 2._RKIND - zshift
c
            do j = start2, end2
              ypos    = (REAL(j,RKIND)-yshift)/REAL(refine2,RKIND)
     &              + 1._RKIND
              jparent = int(ypos-(1._RKIND-yshift),4)
              dy      = REAL(jparent,RKIND) - ypos + 2._RKIND - yshift
c
              do i = start1, end1
                xpos    = (REAL(i,RKIND)-xshift)/REAL(refine1,RKIND)
     &                + 1._RKIND
                iparent = int(xpos-(1._RKIND-xshift),4)
                dx      = REAL(iparent,RKIND) - xpos + 2._RKIND - xshift
c
c               Sum trilinear weights over the 2x2x2 parent stencil
                grid(i-start1+gstart1, j-start2+gstart2, k-start3+gstart3) =
     &               dx *   dy *   dz *
     &               parent(iparent  , jparent  , kparent  ) +
     &               (1._RKIND-dx)*   dy *   dz *
     &               parent(iparent+1, jparent  , kparent  ) +
     &               dx *(1._RKIND-dy)*   dz *
     &               parent(iparent  , jparent+1, kparent  ) +
     &               (1._RKIND-dx)*(1._RKIND-dy)*   dz *
     &               parent(iparent+1, jparent+1, kparent  ) +
     &               dx *   dy *(1._RKIND-dz)*
     &               parent(iparent  , jparent  , kparent+1) +
     &               (1._RKIND-dx)*   dy *(1._RKIND-dz)*
     &               parent(iparent+1, jparent  , kparent+1) +
     &               dx *(1._RKIND-dy)*(1._RKIND-dz)*
     &               parent(iparent  , jparent+1, kparent+1) +
     &               (1._RKIND-dx)*(1._RKIND-dy)*(1._RKIND-dz)*
     &               parent(iparent+1, jparent+1, kparent+1)
c
              enddo
            enddo
          enddo
        endif
c
        return
      end
