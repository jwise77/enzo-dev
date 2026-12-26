c=======================================================================
c  SUBROUTINE MG_RESTRICT
c
c  Purpose: Restrict a fine multigrid field (source) onto a coarser grid
c    (dest) in 1D, 2D, or 3D for Enzo's multigrid Poisson solver (Greg
c    Bryan, Jan 1998).
c
c  Inputs/Outputs:
c    source(sdim1,sdim2,sdim3) - in fine field in code units
c    dest(ddim1,ddim2,ddim3)   - out coarse restricted field in code units
c    ndim, sdim1..3, ddim1..3  - rank and fine/coarse grid dimensions
c
c  Discretization:
c    Interior coarse points use 3-point (1D) or 9-point (2D) linear
c    weights, and 27-point (3D) quadratic spline weights (0.5*(x-i1)^2).
c    1D multiplies interior values by coef1 = 2.0 and 3D multiplies by
c    coef3 = 0.52 to accelerate multigrid convergence; boundary faces are
c    injected directly from matching fine boundary faces.
c
c  Algorithm Steps:
c    Step 1: Determine 3D OpenMP thread count and compute coarse-to-fine
c            axis ratios fact1..3 and convergence scaling coefficients.
c    Step 2: Restrict 1D interior points (3-pt) and copy endpoints.
c    Step 3: Restrict 2D interior points (9-pt) and copy perimeter faces.
c    Step 4: Restrict 3D interior points (27-pt, OpenMP parallel when
c            ddim1*ddim2*ddim3 >= 16384) and copy the six boundary faces.
c
c  Residency & Invariants: Operates on caller-owned shared-memory arrays
c    with zero write races across OpenMP k-slices in 3D interior work.
c-----------------------------------------------------------------------
c
      subroutine mg_restrict(source, dest, ndim, sdim1, sdim2, sdim3,
     &                       ddim1, ddim2, ddim3)
c
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)
c
c  locals
c
        integer(kind=4) i, j, k, i1, j1, k1, nthreads
!$      integer(kind=4) enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC  fact1, fact2, fact3, x, y, z, dxm, dym, dzm, dx0, dy0,
     &          dz0, dxp, dyp, dzp, coef1, coef3

c     Step 1: Select 3D OpenMP threads and set scale/convergence factors
        nthreads = 1
        if (ndim .eq. 3 .and. ddim1*ddim2*ddim3 .ge. 16384) then
!$        nthreads = enzo_omp_inner_threads()
        endif
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c
c     1D and 3D convergence multipliers (coef1, coef3) and axis ratios
c
        coef1 = 2._RKIND
        coef3 = 0.52_RKIND
        fact1 = REAL(sdim1-1,RKIND)/REAL(ddim1-1,RKIND)
        if (ndim .ge. 2) fact2 = REAL(sdim2-1,RKIND)/REAL(ddim2-1,RKIND)
        if (ndim .ge. 3) fact3 = REAL(sdim3-1,RKIND)/REAL(ddim3-1,RKIND)
c
c     Step 2: Restrict 1D interior points (3-pt) and copy endpoints
c
        if (ndim .eq. 1) then
          do i=2, ddim1-1
            x = REAL(i-1,RKIND)*fact1 + 0.5_RKIND
            i1 = int(x,4) + 1
            dxm = 0.5_RKIND*(   -x+REAL(i1,RKIND))
            dxp = 0.5_RKIND*(1._RKIND+x-REAL(i1,RKIND))
            dx0 = 1._RKIND - dxp - dxm
            dest(i,1,1) = source(i1-1,1,1)*dxm +
     &                    source(i1  ,1,1)*dx0 +
     &                    source(i1+1,1,1)*dxp
            dest(i,1,1) = coef1*dest(i,1,1)
          enddo
          dest(    1,1,1) = source(    1,1,1)
          dest(ddim1,1,1) = source(sdim1,1,1)
        endif
c
c     Step 3: Restrict 2D interior points (9-pt) and copy perimeter faces
c
        if (ndim .eq. 2) then
          do j=2, ddim2-1
            y = REAL(j-1,RKIND)*fact2 + 0.5_RKIND
            j1 = int(y,4) + 1
            dym = 0.5_RKIND*(   -y+REAL(j1,RKIND))
            dyp = 0.5_RKIND*(1._RKIND+y-REAL(j1,RKIND))
            dy0 = 1._RKIND - dyp - dym
            do i=2, ddim1-1
              x = REAL(i-1,RKIND)*fact1 + 0.5_RKIND
              i1 = int(x,4) + 1
              dxm = 0.5_RKIND*(   -x+REAL(i1,RKIND))
              dxp = 0.5_RKIND*(1._RKIND+x-REAL(i1,RKIND))
              dx0 = 1._RKIND - dxp - dxm
              dest(i,j,1) = source(i1-1,j1-1,1)*dxm*dym +
     &                      source(i1  ,j1-1,1)*dx0*dym +
     &                      source(i1+1,j1-1,1)*dxp*dym +
     &                      source(i1-1,j1  ,1)*dxm*dy0 +
     &                      source(i1  ,j1  ,1)*dx0*dy0 +
     &                      source(i1+1,j1  ,1)*dxp*dy0 +
     &                      source(i1-1,j1+1,1)*dxm*dyp +
     &                      source(i1  ,j1+1,1)*dx0*dyp +
     &                      source(i1+1,j1+1,1)*dxp*dyp
            enddo
            dest(1    ,j,1) = source(1    ,j1,1)
            dest(ddim1,j,1) = source(sdim1,j1,1)
          enddo
          do i=1, ddim1
            i1 = min(max(int(REAL(i-1,RKIND)*fact1 + 0.5_RKIND,4)+1,
     &           1), sdim1)
            dest(i,    1,1) = source(i1,    1,1)
            dest(i,ddim2,1) = source(i1,sdim2,1)
          enddo
        endif
c
c     Step 4: Restrict 3D interior points (27-pt spline) via OpenMP k-slices
c
        if (ndim .eq. 3) then
!$omp parallel do if (nthreads .gt. 1 .and.
!$omp& ddim1*ddim2*ddim3 .ge. 16384) num_threads(nthreads)
!$omp& default(shared) private(k, j, i, k1, j1, i1, x, y, z,
!$omp& dxm, dx0, dxp, dym, dy0, dyp, dzm, dz0, dzp)
!$omp& schedule(static)
          do k=2, ddim3-1
            z = REAL(k-1,RKIND)*fact3 + 0.5_RKIND
            k1 = int(z,4) + 1
            dzm = 0.5_RKIND*(   -z+REAL(k1,RKIND))**2
            dzp = 0.5_RKIND*(1._RKIND+z-REAL(k1,RKIND))**2
            dz0 = 1._RKIND - dzp - dzm
            do j=2, ddim2-1
              y = REAL(j-1,RKIND)*fact2 + 0.5_RKIND
              j1 = int(y,4) + 1
              dym = 0.5_RKIND*(   -y+REAL(j1,RKIND))**2
              dyp = 0.5_RKIND*(1._RKIND+y-REAL(j1,RKIND))**2
              dy0 = 1._RKIND - dyp - dym
              do i=2, ddim1-1
                x = REAL(i-1,RKIND)*fact1 + 0.5_RKIND
                i1 = int(x,4) + 1
                dxm = 0.5_RKIND*(   -x+REAL(i1,RKIND))**2
                dxp = 0.5_RKIND*(1._RKIND+x-REAL(i1,RKIND))**2
                dx0 = 1._RKIND - dxp - dxm
c     Accumulate 27-point quadratic spline sum and apply 3D scaling
                dest(i,j,k) = source(i1-1,j1-1,k1-1)*dxm*dym*dzm +
     &                        source(i1  ,j1-1,k1-1)*dx0*dym*dzm +
     &                        source(i1+1,j1-1,k1-1)*dxp*dym*dzm +
     &                        source(i1-1,j1  ,k1-1)*dxm*dy0*dzm +
     &                        source(i1  ,j1  ,k1-1)*dx0*dy0*dzm +
     &                        source(i1+1,j1  ,k1-1)*dxp*dy0*dzm +
     &                        source(i1-1,j1+1,k1-1)*dxm*dyp*dzm +
     &                        source(i1  ,j1+1,k1-1)*dx0*dyp*dzm +
     &                        source(i1+1,j1+1,k1-1)*dxp*dyp*dzm +

     &                        source(i1-1,j1-1,k1  )*dxm*dym*dz0 +
     &                        source(i1  ,j1-1,k1  )*dx0*dym*dz0 +
     &                        source(i1+1,j1-1,k1  )*dxp*dym*dz0 +
     &                        source(i1-1,j1  ,k1  )*dxm*dy0*dz0 +
     &                        source(i1  ,j1  ,k1  )*dx0*dy0*dz0 +
     &                        source(i1+1,j1  ,k1  )*dxp*dy0*dz0 +
     &                        source(i1-1,j1+1,k1  )*dxm*dyp*dz0 +
     &                        source(i1  ,j1+1,k1  )*dx0*dyp*dz0 +
     &                        source(i1+1,j1+1,k1  )*dxp*dyp*dz0 +

     &                        source(i1-1,j1-1,k1+1)*dxm*dym*dzp +
     &                        source(i1  ,j1-1,k1+1)*dx0*dym*dzp +
     &                        source(i1+1,j1-1,k1+1)*dxp*dym*dzp +
     &                        source(i1-1,j1  ,k1+1)*dxm*dy0*dzp +
     &                        source(i1  ,j1  ,k1+1)*dx0*dy0*dzp +
     &                        source(i1+1,j1  ,k1+1)*dxp*dy0*dzp +
     &                        source(i1-1,j1+1,k1+1)*dxm*dyp*dzp +
     &                        source(i1  ,j1+1,k1+1)*dx0*dyp*dzp +
     &                        source(i1+1,j1+1,k1+1)*dxp*dyp*dzp
                dest(i,j,k) = coef3*dest(i,j,k)
              enddo
              dest(1    ,j,k) = source(1    ,j1,k1)
              dest(ddim1,j,k) = source(sdim1,j1,k1)
            enddo
c     Inject coarse y-boundary faces directly from fine y-boundary faces
            do i=1, ddim1
              i1 = min(max(int(REAL(i-1,RKIND)*fact1 + 0.5_RKIND,4)
     &             + 1, 1), sdim1)
              dest(i,    1,k) = source(i1,    1,k1)
              dest(i,ddim2,k) = source(i1,sdim2,k1)
            enddo
          enddo
!$omp end parallel do
c     Inject coarse z-boundary faces directly from fine z-boundary faces
          do j=1, ddim2
            j1 = min(max(int(REAL(j-1,RKIND)*fact2 + 0.5_RKIND,4)+1,
     &           1), sdim2)
            do i=1, ddim1
              i1 = min(max(int(REAL(i-1,RKIND)*fact1 + 0.5_RKIND,4)
     &             + 1, 1), sdim1)
              dest(i,j,    1) = source(i1,j1,    1)
              dest(i,j,ddim3) = source(i1,j1,sdim3)
            enddo
          enddo
        endif
c
        return
      end
