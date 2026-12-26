c=======================================================================
c  Prolongate coarse field source(sdim1..3) onto fine subgrid
c  dest(ddim1..3) in ndim dimensions using cell-centered multilinear
c  interpolation (Greg Bryan, Jan 1998). Fine indices offset by start1..3
c  map to coarse coordinates via 1/refine1..3, clamped to [0.5001,
c  sdim - 0.5001] so 2^ndim interpolation stencils stay in bounds. Serial.
c-----------------------------------------------------------------------
c
      subroutine prolong(source, dest, ndim, sdim1, sdim2, sdim3,
     &                   ddim1, ddim2, ddim3, start1, start2, start3,
     &                   refine1, refine2, refine3)
c
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim,
     &          start1, start2, start3, refine1, refine2, refine3
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
c
c  locals
c
        integer(kind=4) i, j, k, i1, j1, k1
        R_PREC    fact1, fact2, fact3, x, y, z, dx, dy, dz,
     &          edge1, edge2, edge3, half
        parameter (half = 0.5001_RKIND)
c
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c
c     Compute inverse refinement step sizes and coarse-grid clamp bounds
c
c      fact1 = REAL(sdim1,RKIND)/REAL(ddim1,RKIND)
c      fact2 = REAL(sdim2,RKIND)/REAL(ddim2,RKIND)
c      fact3 = REAL(sdim3,RKIND)/REAL(ddim3,RKIND)
        fact1 = 1._RKIND/REAL(refine1,RKIND)
        fact2 = 1._RKIND/REAL(refine2,RKIND)
        fact3 = 1._RKIND/REAL(refine3,RKIND)
        edge1 = REAL(sdim1,RKIND) - half
        edge2 = REAL(sdim2,RKIND) - half
        edge3 = REAL(sdim3,RKIND) - half
c
c     Perform 1D linear prolongation from coarse source to fine dest
c
        if (ndim .eq. 1) then
          do i=1, ddim1
            x = min(max((REAL(i+start1,RKIND)-0.5_RKIND)*fact1, half),
     &              edge1)
            i1 = int(x + 0.5_RKIND,4)
            dx = REAL(i1,RKIND) + 0.5_RKIND - x
            dest(i,1,1) = source(i1,1,1)*dx +
     &           source(i1+1,1,1)*(1._RKIND-dx)
          enddo
        endif
c
c     Perform 2D bilinear prolongation across fine (i, j) cells
c
        if (ndim .eq. 2) then
          do j=1, ddim2
            y = min(max((REAL(j+start2,RKIND)-0.5_RKIND)*fact2, half),
     &              edge2)
            j1 = int(y + 0.5_RKIND,4)
            dy = REAL(j1,RKIND) + 0.5_RKIND - y
            do i=1, ddim1
              x = min(max((REAL(i+start1,RKIND)-0.5_RKIND)*fact1,half),
     &                edge1)
              i1 = int(x + 0.5_RKIND,4)
              dx = REAL(i1,RKIND) + 0.5_RKIND - x
              dest(i,j,1) = source(i1,j1,1)*dx*dy +
     &             source(i1+1,j1  ,1)*(1._RKIND-dx)*     dy  +
     &             source(i1  ,j1+1,1)*     dx *(1._RKIND-dy) +
     &             source(i1+1,j1+1,1)*(1._RKIND-dx)*(1._RKIND-dy)
            enddo
          enddo
        endif
c
c     Perform 3D trilinear prolongation across fine (i, j, k) cells
c
        if (ndim .eq. 3) then
          do k=1, ddim3
            z = min(max((REAL(k+start3,RKIND)-0.5_RKIND)*fact3, half),
     &              edge3)
            k1 = int(z + 0.5_RKIND,4)
            dz = REAL(k1,RKIND) + 0.5_RKIND - z
            do j=1, ddim2
              y = min(max((REAL(j+start2,RKIND)-0.5_RKIND)*fact2,half),
     &                edge2)
              j1 = int(y + 0.5_RKIND,4)
              dy = REAL(j1,RKIND) + 0.5_RKIND - y
              do i=1, ddim1
                x = min(max((REAL(i+start1,RKIND)-0.5_RKIND)*fact1,
     &                      half), edge1)
                i1 = int(x + 0.5_RKIND,4)
                dx = REAL(i1,RKIND) + 0.5_RKIND - x
c     Blend 8 surrounding coarse nodes using trilinear weights
                dest(i,j,k) =
     &               source(i1  ,j1  ,k1  )
     &                   *     dx *     dy *     dz   +
     &               source(i1+1,j1  ,k1  )
     &                   *(1._RKIND-dx)*     dy *     dz  +
     &               source(i1  ,j1+1,k1  )
     &                   *     dx *(1._RKIND-dy)*     dz  +
     &               source(i1+1,j1+1,k1  )
     &                   *(1._RKIND-dx)*(1._RKIND-dy)*     dz +
     &               source(i1  ,j1  ,k1+1)
     &                   *     dx *     dy *(1._RKIND-dz) +
     &               source(i1+1,j1  ,k1+1)
     &                   *(1._RKIND-dx)*     dy *(1._RKIND-dz)+
     &               source(i1  ,j1+1,k1+1)
     &                   *     dx *(1._RKIND-dy)*(1._RKIND-dz)+
     &               source(i1+1,j1+1,k1+1)
     &                   *(1._RKIND-dx)*(1._RKIND-dy)*(1._RKIND-dz)
              enddo
            enddo
          enddo
        endif
c
        return
      end
