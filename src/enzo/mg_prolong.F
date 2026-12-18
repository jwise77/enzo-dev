c=======================================================================
c/////////////////////  SUBROUTINE MG_PROLONG / 2  \\\\\\\\\\\\\\\\\\\\\
c
c  MULTIGRID: PROLONG FROM SOURCE TO DEST (VERTEX- AND CELL-CENTERED)
c
c  written by: Greg Bryan
c  date:       January, 1998
c  modified1:  Unified mg_prolong and mg_prolong2 into mg_prolong_common
c
c-----------------------------------------------------------------------

      subroutine mg_prolong(source, dest, ndim, sdim1, sdim2, sdim3,
     &                      ddim1, ddim2, ddim3)
        implicit NONE
#include "fortran_types.def"
        INTG_PREC ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
        INTG_PREC ivertex
        ivertex = 1_IKIND
        call mg_prolong_common(source, dest, ndim, sdim1, sdim2, sdim3,
     &                         ddim1, ddim2, ddim3, ivertex)
        return
      end

c=======================================================================

      subroutine mg_prolong2(source, dest, ndim, sdim1, sdim2, sdim3,
     &                       ddim1, ddim2, ddim3)
        implicit NONE
#include "fortran_types.def"
        INTG_PREC ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
        INTG_PREC ivertex
        ivertex = 0_IKIND
        call mg_prolong_common(source, dest, ndim, sdim1, sdim2, sdim3,
     &                         ddim1, ddim2, ddim3, ivertex)
        return
      end

c=======================================================================

      subroutine mg_prolong_common(source, dest, ndim, sdim1, sdim2,
     &                             sdim3, ddim1, ddim2, ddim3, ivertex)
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        INTG_PREC ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim,
     &            ivertex
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
c
c  locals
c
        INTG_PREC i, j, k, i1, j1, k1, nthreads
!$      INTG_PREC enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC    fact1, fact2, fact3, x, y, z, dx, dy, dz,
     &            edge1, edge2, edge3, half

        nthreads = 1_IKIND
        if (ndim .eq. 3 .and. ddim1*ddim2*ddim3 .ge. 32768_IKIND) then
!$        nthreads = enzo_omp_inner_threads()
        endif
c
c     Precompute scaling factors and domain clamp bounds
c
        fact2 = 0._RKIND
        fact3 = 0._RKIND
        if (ivertex .eq. 1_IKIND) then
          half = 0.5001_RKIND
          fact1 = REAL(sdim1-1,RKIND)/REAL(ddim1-1,RKIND)
          if (ndim .ge. 2) fact2 = REAL(sdim2-1,RKIND)/
     &         REAL(ddim2-1,RKIND)
          if (ndim .ge. 3) fact3 = REAL(sdim3-1,RKIND)/
     &         REAL(ddim3-1,RKIND)
        else
          half = 0.50001_RKIND
          fact1 = REAL(sdim1,RKIND)/REAL(ddim1,RKIND)
          fact2 = REAL(sdim2,RKIND)/REAL(ddim2,RKIND)
          fact3 = REAL(sdim3,RKIND)/REAL(ddim3,RKIND)
        endif
        edge1 = REAL(sdim1,RKIND) - half
        edge2 = REAL(sdim2,RKIND) - half
        edge3 = REAL(sdim3,RKIND) - half
c
c     a) 1D
c
        if (ndim .eq. 1) then
          do i=1, ddim1
            if (ivertex .eq. 1_IKIND) then
              x = min(max(REAL(i-1,RKIND)*fact1 + 0.5_RKIND, half),
     &             edge1)
            else
              x = min(max((REAL(i,RKIND)-0.5_RKIND)*fact1, half),
     &             edge1)
            endif
            i1 = int(x + 0.5_RKIND,IKIND)
            dx = REAL(i1,RKIND) + 0.5_RKIND - x
            dest(i,1,1) = source(i1,1,1)*dx +
     &           source(i1+1,1,1)*(1._RKIND-dx)
          enddo
        endif
c
c     b) 2D
c
        if (ndim .eq. 2) then
          do j=1, ddim2
            if (ivertex .eq. 1_IKIND) then
              y = min(max(REAL(j-1,RKIND)*fact2 + 0.5_RKIND, half),
     &             edge2)
            else
              y = min(max((REAL(j,RKIND)-0.5_RKIND)*fact2, half),
     &             edge2)
            endif
            j1 = int(y + 0.5_RKIND,IKIND)
            dy = REAL(j1,RKIND) + 0.5_RKIND - y
            do i=1, ddim1
              if (ivertex .eq. 1_IKIND) then
                x = min(max(REAL(i-1,RKIND)*fact1 + 0.5_RKIND, half),
     &               edge1)
              else
                x = min(max((REAL(i,RKIND)-0.5_RKIND)*fact1, half),
     &               edge1)
              endif
              i1 = int(x + 0.5_RKIND,IKIND)
              dx = REAL(i1,RKIND) + 0.5_RKIND - x
              dest(i,j,1) = source(i1  ,j1  ,1)*     dx *     dy  +
     &             source(i1+1,j1  ,1)*(1._RKIND-dx)*     dy  +
     &             source(i1  ,j1+1,1)*     dx *(1._RKIND-dy) +
     &             source(i1+1,j1+1,1)*(1._RKIND-dx)*(1._RKIND-dy)
            enddo
          enddo
        endif
c
c     c) 3D
c
        if (ndim .eq. 3) then
!$omp parallel do if (nthreads .gt. 1_IKIND .and.
!$omp& ddim1*ddim2*ddim3 .ge. 32768_IKIND) num_threads(nthreads)
!$omp& default(shared) private(k, j, i, k1, j1, i1, x, y, z,
!$omp& dx, dy, dz) schedule(static)
          do k=1, ddim3
            if (ivertex .eq. 1_IKIND) then
              z = min(max(REAL(k-1,RKIND)*fact3 + 0.5_RKIND, half),
     &             edge3)
            else
              z = min(max((REAL(k,RKIND)-0.5_RKIND)*fact3, half),
     &             edge3)
            endif
            k1 = int(z + 0.5_RKIND,IKIND)
            dz = REAL(k1,RKIND) + 0.5_RKIND - z
            do j=1, ddim2
              if (ivertex .eq. 1_IKIND) then
                y = min(max(REAL(j-1,RKIND)*fact2 + 0.5_RKIND, half),
     &               edge2)
              else
                y = min(max((REAL(j,RKIND)-0.5_RKIND)*fact2, half),
     &               edge2)
              endif
              j1 = int(y + 0.5_RKIND,IKIND)
              dy = REAL(j1,RKIND) + 0.5_RKIND - y
              do i=1, ddim1
                if (ivertex .eq. 1_IKIND) then
                  x = min(max(REAL(i-1,RKIND)*fact1 + 0.5_RKIND, half),
     &                 edge1)
                else
                  x = min(max((REAL(i,RKIND)-0.5_RKIND)*fact1, half),
     &                 edge1)
                endif
                i1 = int(x + 0.5_RKIND,IKIND)
                dx = REAL(i1,RKIND) + 0.5_RKIND - x
                dest(i,j,k) =
     &               source(i1  ,j1  ,k1  )
     &                  *     dx *     dy *     dz  +
     &               source(i1+1,j1  ,k1  )
     &                  *(1._RKIND-dx)*     dy *     dz  +
     &               source(i1  ,j1+1,k1  )
     &                  *     dx *(1._RKIND-dy)*     dz  +
     &               source(i1+1,j1+1,k1  )
     &                  *(1._RKIND-dx)*(1._RKIND-dy)*     dz +
     &               source(i1  ,j1  ,k1+1)
     &                  *     dx *     dy *(1._RKIND-dz) +
     &               source(i1+1,j1  ,k1+1)
     &                  *(1._RKIND-dx)*     dy *(1._RKIND-dz)+
     &               source(i1  ,j1+1,k1+1)
     &                  *     dx *(1._RKIND-dy)*(1._RKIND-dz)+
     &               source(i1+1,j1+1,k1+1)
     &                  *(1._RKIND-dx)*(1._RKIND-dy)*(1._RKIND-dz)
              enddo
            enddo
          enddo
!$omp end parallel do
        endif
c
        return
      end
