c=======================================================================
c  SUBROUTINE PROLONG_TSC
c
c  Purpose:
c    Prolongates (interpolates) a coarse baryon/mesh field `source` onto
c    a finer destination grid `dest` using second-order quadratic
c    Triangular-Shaped Cloud (TSC) interpolation in 1D, 2D, or 3D.
c    Originally written by Greg Bryan (January 1998).
c
c  Discretization & Parameters:
c    For each axis, fine cell `i` (with 0-based fine offset `start1..3`
c    and integer refinement factor `refine1..3`) maps to coarse index
c    coordinate `x = (i + start - 0.5)/refine + 0.5`, selects pivot cell
c    `i1 = int(x) + 1`, and evaluates quadratic B-spline weights
c    `dxm = 0.5*(i1 - x)^2`, `dxp = 0.5*(1 + x - i1)^2`, and
c    `dx0 = 1 - dxp - dxm` (summing to unity). Dimensions `sdim1..3` and
c    `ddim1..3` give array extents; fields are in dimensionless code
c    units.
c
c  Algorithm Steps:
c    Step 1: Precompute inverse refinement factors along each axis.
c    Step 2: Prolongate 1D fields with the 3-point TSC stencil.
c    Step 3: Prolongate 2D fields with the 9-point x-y tensor product.
c    Step 4: Prolongate 3D fields with the 27-point x-y-z tensor product.
c
c  Preconditions & Concurrency:
c    `source` must include at least one valid ghost cell on every active
c    boundary (`i1 - 1 >= 1` and `i1 + 1 <= sdim1`, etc.) because the
c    3-point stencil indexes neighbors without bounds clamping. Serial
c    host Fortran kernel (no MPI or OpenMP).
c=======================================================================
      subroutine prolong_tsc(source, dest, ndim, sdim1, sdim2, sdim3,
     &                       ddim1, ddim2, ddim3,
     &                       start1, start2, start3,
     &                       refine1, refine2, refine3)

        implicit NONE
#include "fortran_types.def"

c       Argument declarations
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim,
     &          start1, start2, start3, refine1, refine2, refine3
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3)

c       Local variables
        integer(kind=4) i, j, k, i1, j1, k1
        R_PREC    fact1, fact2, fact3, x, y, z, dxm, dym, dzm, dx0, dy0,
     &          dz0, dxp, dyp, dzp

c     Step 1: Precompute inverse refinement factors along each axis.
        fact1 = 1._RKIND/REAL(refine1,RKIND)
        fact2 = 1._RKIND/REAL(refine2,RKIND)
        fact3 = 1._RKIND/REAL(refine3,RKIND)

c     Step 2: Interpolate 1D fields with the 3-point quadratic TSC stencil.
        if (ndim .eq. 1) then
          do i=1, ddim1
            x = (REAL(i+start1,RKIND)-0.5_RKIND)*fact1 + 0.5_RKIND
            i1 = int(x,4) + 1
            dxm = 0.5_RKIND*(        -x+REAL(i1,RKIND))**2
            dxp = 0.5_RKIND*(1._RKIND+x-REAL(i1,RKIND))**2
            dx0 = 1._RKIND - dxp - dxm
            dest(i,1,1) = source(i1-1,1,1)*dxm +
     &                    source(i1  ,1,1)*dx0 +
     &                    source(i1+1,1,1)*dxp
          enddo
        endif

c     Step 3: Interpolate 2D fields via the 9-point x-y tensor-product stencil.
        if (ndim .eq. 2) then
          do j=1, ddim2
            y = (REAL(j+start2,RKIND)-0.5_RKIND)*fact2 + 0.5_RKIND
            j1 = int(y,4) + 1
            dym = 0.5_RKIND*(        -y+REAL(j1,RKIND))**2
            dyp = 0.5_RKIND*(1._RKIND+y-REAL(j1,RKIND))**2
            dy0 = 1._RKIND - dyp - dym
            do i=1, ddim1
              x = (REAL(i+start1,RKIND)-0.5_RKIND)*fact1 + 0.5_RKIND
              i1 = int(x,4) + 1
              dxm = 0.5_RKIND*(        -x+REAL(i1,RKIND))**2
              dxp = 0.5_RKIND*(1._RKIND+x-REAL(i1,RKIND))**2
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
          enddo
        endif

c     Step 4: Interpolate 3D fields using 27-point tensor-product TSC weights.
        if (ndim .eq. 3) then
          do k=1, ddim3
            z = (REAL(k+start3,RKIND)-0.5_RKIND)*fact3 + 0.5_RKIND
            k1 = int(z,4) + 1
            dzm = 0.5_RKIND*(        -z+REAL(k1,RKIND))**2
            dzp = 0.5_RKIND*(1._RKIND+z-REAL(k1,RKIND))**2
            dz0 = 1._RKIND - dzp - dzm
            do j=1, ddim2
              y = (REAL(j+start2,RKIND)-0.5_RKIND)*fact2 + 0.5_RKIND
              j1 = int(y,4) + 1
              dym = 0.5_RKIND*(        -y+REAL(j1,RKIND))**2
              dyp = 0.5_RKIND*(1._RKIND+y-REAL(j1,RKIND))**2
              dy0 = 1._RKIND - dyp - dym
              do i=1, ddim1
                x = (REAL(i+start1,RKIND)-0.5_RKIND)*fact1 + 0.5_RKIND
                i1 = int(x,4) + 1
                dxm = 0.5_RKIND*(        -x+REAL(i1,RKIND))**2
                dxp = 0.5_RKIND*(1._RKIND+x-REAL(i1,RKIND))**2
                dx0 = 1._RKIND - dxp - dxm
c               Accumulate the 3x3x3 coarse-stencil tensor product across z-planes.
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
              enddo
            enddo
          enddo
        endif
c
        return
      end
