c=======================================================================
c  Wrapper for vertex-centered (ivertex = 1) multigrid prolongation from
c  coarse source(sdim1,sdim2,sdim3) to fine dest(ddim1,ddim2,ddim3) in ndim
c  dimensions. Serial in 1D/2D; delegates to mg_prolong_common.
c-----------------------------------------------------------------------

      subroutine mg_prolong(source, dest, ndim, sdim1, sdim2, sdim3,
     &                      ddim1, ddim2, ddim3)
        implicit NONE
#include "fortran_types.def"
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
        integer(kind=4) ivertex
        ivertex = 1
        call mg_prolong_common(source, dest, ndim, sdim1, sdim2, sdim3,
     &                         ddim1, ddim2, ddim3, ivertex)
        return
      end

c=======================================================================
c  Wrapper for cell-centered (ivertex = 0) multigrid prolongation from
c  coarse source(sdim1,sdim2,sdim3) to fine dest(ddim1,ddim2,ddim3) in ndim
c  dimensions. Serial in 1D/2D; delegates to mg_prolong_common.
c-----------------------------------------------------------------------

      subroutine mg_prolong2(source, dest, ndim, sdim1, sdim2, sdim3,
     &                       ddim1, ddim2, ddim3)
        implicit NONE
#include "fortran_types.def"
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
        integer(kind=4) ivertex
        ivertex = 0
        call mg_prolong_common(source, dest, ndim, sdim1, sdim2, sdim3,
     &                         ddim1, ddim2, ddim3, ivertex)
        return
      end

c=======================================================================
c  SUBROUTINE MG_PROLONG_COMMON
c
c  Purpose: Prolongate a coarse multigrid field (source) onto a finer grid
c    (dest) in 1D, 2D, or 3D for the Enzo multigrid Poisson solver
c    (originally written by Greg Bryan, Jan 1998; unified vertex/cell
c    implementation).
c
c  Discretization: Maps each fine index onto continuous 1-based coarse
c    coordinates clamped to [half, sdim - half] so stencil indices
c    (i1, i1 + 1) stay within [1, sdim], then applies linear/bilinear/
c    trilinear interpolation. Vertex-centered mode (ivertex = 1) uses
c    endpoint-aligned scaling (sdim - 1)/(ddim - 1) with half = 0.5001;
c    cell-centered mode (ivertex = 0) uses sdim/ddim with half = 0.50001.
c
c  Algorithm Steps:
c    Step 1: Determine 3D OpenMP thread count and precompute axis scaling
c            factors (fact1..3) and upper stencil clamp bounds (edge1..3).
c    Step 2: Apply 1D linear prolongation to dest(1:ddim1, 1, 1).
c    Step 3: Apply 2D bilinear prolongation to dest(1:ddim1, 1:ddim2, 1).
c    Step 4: Apply 3D OpenMP-parallel trilinear prolongation to dest.
c
c  Residency & Invariants: Operates on caller-owned shared-memory Fortran
c    arrays (dimensionless / code units). In 3D, OpenMP parallelizes the
c    outer k loop when ddim1*ddim2*ddim3 >= 32768 and nthreads > 1; each
c    destination element is written independently with no race conditions.
c-----------------------------------------------------------------------

      subroutine mg_prolong_common(source, dest, ndim, sdim1, sdim2,
     &                             sdim3, ddim1, ddim2, ddim3, ivertex)
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim,
     &            ivertex
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
c
c  locals
c
        integer(kind=4) i, j, k, i1, j1, k1, nthreads
!$      integer(kind=4) enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC    fact1, fact2, fact3, x, y, z, dx, dy, dz,
     &            edge1, edge2, edge3, half

        nthreads = 1
        if (ndim .eq. 3 .and. ddim1*ddim2*ddim3 .ge. 32768) then
!$        nthreads = enzo_omp_inner_threads()
        endif
c
c     Step 1: Precompute coarse-to-fine axis scales and clamp bounds
c
        fact2 = 0._RKIND
        fact3 = 0._RKIND
        if (ivertex .eq. 1) then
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
c     Step 2: Apply 1D linear prolongation from coarse source to fine dest
c
        if (ndim .eq. 1) then
          do i=1, ddim1
            if (ivertex .eq. 1) then
              x = min(max(REAL(i-1,RKIND)*fact1 + 0.5_RKIND, half),
     &             edge1)
            else
              x = min(max((REAL(i,RKIND)-0.5_RKIND)*fact1, half),
     &             edge1)
            endif
            i1 = int(x + 0.5_RKIND,4)
            dx = REAL(i1,RKIND) + 0.5_RKIND - x
            dest(i,1,1) = source(i1,1,1)*dx +
     &           source(i1+1,1,1)*(1._RKIND-dx)
          enddo
        endif
c
c     Step 3: Apply 2D bilinear prolongation across fine (i, j) plane
c
        if (ndim .eq. 2) then
          do j=1, ddim2
            if (ivertex .eq. 1) then
              y = min(max(REAL(j-1,RKIND)*fact2 + 0.5_RKIND, half),
     &             edge2)
            else
              y = min(max((REAL(j,RKIND)-0.5_RKIND)*fact2, half),
     &             edge2)
            endif
            j1 = int(y + 0.5_RKIND,4)
            dy = REAL(j1,RKIND) + 0.5_RKIND - y
            do i=1, ddim1
              if (ivertex .eq. 1) then
                x = min(max(REAL(i-1,RKIND)*fact1 + 0.5_RKIND, half),
     &               edge1)
              else
                x = min(max((REAL(i,RKIND)-0.5_RKIND)*fact1, half),
     &               edge1)
              endif
              i1 = int(x + 0.5_RKIND,4)
              dx = REAL(i1,RKIND) + 0.5_RKIND - x
              dest(i,j,1) = source(i1  ,j1  ,1)*     dx *     dy  +
     &             source(i1+1,j1  ,1)*(1._RKIND-dx)*     dy  +
     &             source(i1  ,j1+1,1)*     dx *(1._RKIND-dy) +
     &             source(i1+1,j1+1,1)*(1._RKIND-dx)*(1._RKIND-dy)
            enddo
          enddo
        endif
c
c     Step 4: Apply 3D OpenMP-parallel trilinear prolongation across volume
c
        if (ndim .eq. 3) then
!$omp parallel do if (nthreads .gt. 1 .and.
!$omp& ddim1*ddim2*ddim3 .ge. 32768) num_threads(nthreads)
!$omp& default(shared) private(k, j, i, k1, j1, i1, x, y, z,
!$omp& dx, dy, dz) schedule(static)
          do k=1, ddim3
            if (ivertex .eq. 1) then
              z = min(max(REAL(k-1,RKIND)*fact3 + 0.5_RKIND, half),
     &             edge3)
            else
              z = min(max((REAL(k,RKIND)-0.5_RKIND)*fact3, half),
     &             edge3)
            endif
            k1 = int(z + 0.5_RKIND,4)
            dz = REAL(k1,RKIND) + 0.5_RKIND - z
            do j=1, ddim2
              if (ivertex .eq. 1) then
                y = min(max(REAL(j-1,RKIND)*fact2 + 0.5_RKIND, half),
     &               edge2)
              else
                y = min(max((REAL(j,RKIND)-0.5_RKIND)*fact2, half),
     &               edge2)
              endif
              j1 = int(y + 0.5_RKIND,4)
              dy = REAL(j1,RKIND) + 0.5_RKIND - y
              do i=1, ddim1
                if (ivertex .eq. 1) then
                  x = min(max(REAL(i-1,RKIND)*fact1 + 0.5_RKIND, half),
     &                 edge1)
                else
                  x = min(max((REAL(i,RKIND)-0.5_RKIND)*fact1, half),
     &                 edge1)
                endif
                i1 = int(x + 0.5_RKIND,4)
                dx = REAL(i1,RKIND) + 0.5_RKIND - x
c     Blend the 8 surrounding coarse nodes using trilinear weights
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
