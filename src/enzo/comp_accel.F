#include "fortran.def"
c=======================================================================
c  Routine: comp_accel
c
c  Purpose:
c    Compute gravitational acceleration components dest1..3 = -grad(phi)
c    by finite-differencing the gravitational potential source field in
c    1D, 2D, or 3D (called from Grid::ComputeAccelerations).
c
c  Governing Discretization:
c    Compile-time preprocessor flags select 4th-order (GRAVITY_4S,
c    5-point stencil / 12*h), 6th-order (GRAVITY_6S, 7-point stencil /
c    60*h), or default 2nd-order central (iflag = 1, / 2*h) or one-sided
c    forward (iflag = 0, / h, ZEUS staggered mesh) differences.
c
c  Inputs / Outputs:
c    source(sdim1..3) - gravitational potential in code units (with ghosts)
c    start1..3        - 0-based offset from source origin to dest(1,1,1)
c    delx, dely, delz - cell widths in code units
c    iflag            - 1 for symmetric central difference; 0 for ZEUS
c    dest1..3(ddim1..3) - output accelerations -d(phi)/dx_k in code units
c
c  Algorithm Steps:
c    Step 1: Compute axis scaling factors and validate iflag == 1 for
c            higher-order symmetric stencils.
c    Step 2: Difference potential along x for ndim == 1 into dest1.
c    Step 3: Difference potential along x and y for ndim == 2 into
c            dest1 and dest2.
c    Step 4: Difference potential along x, y, and z for ndim == 3 into
c            dest1..3 using enzo_omp_inner_threads on grids >= 2048 cells.
c
c  Residency & Invariants:
c    Host CPU routine; OpenMP outer-cell parallelism in 3D relies on
c    disjoint output indices (i, j, k) and read-only shared source.
c=======================================================================
      subroutine comp_accel(source, dest1, dest2, dest3, ndim, iflag,
     &                      sdim1, sdim2, sdim3, ddim1, ddim2, ddim3,
     &                      start1, start2, start3, delx, dely, delz)
        implicit NONE
#include "fortran_types.def"
c
c-----------------------------------------------------------------------
c
c  argument declarations
c
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim,
     &          start1, start2, start3, iflag
        R_PREC    source(sdim1, sdim2, sdim3), delx, dely, delz,
     &          dest1(ddim1, ddim2, ddim3), dest2(ddim1, ddim2, ddim3),
     &          dest3(ddim1, ddim2, ddim3)
c
c  locals
c
        integer(kind=4) i, j, k, nthreads
!$      integer(kind=4) enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC    fact1, fact2, fact3


#if defined(GRAVITY_4S) && !defined(GRAVITY_6S)
c     Step 1: Set 4th-order central-difference scale (-1 / 12*del) and
c     require symmetric iflag == 1 (incompatible with ZEUS staggering).
        fact1 = -1._RKIND/delx/12._RKIND
        fact2 = -1._RKIND/dely/12._RKIND
        fact3 = -1._RKIND/delz/12._RKIND

        if (iflag.ne.1) then
          write(*,*) 'Error: Need symmetric gravity for 4th order.'
          write(*,*) '       Do not use ZEUS for hydro.'
          return
        endif
c     Step 2: Evaluate 1D 4th-order potential gradient along x.
        if (ndim .eq. 1) then
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1
                dest1(i,j,k) = fact1*(
     &               - 1._RKIND*source(i+start1+2,j+start2,k+start3)
     &               + 8._RKIND*source(i+start1+1,j+start2,k+start3)
     &               - 8._RKIND*source(i+start1-1,j+start2,k+start3)
     &               + 1._RKIND*source(i+start1-2,j+start2,k+start3))
              enddo
            enddo
          enddo
        endif
c     Step 3: Evaluate 2D 4th-order potential gradients along x and y.
        if (ndim .eq. 2) then
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1

                dest1(i,j,k) = fact1*(
     &               - 1._RKIND*source(i+start1+2,j+start2,k+start3)
     &               + 8._RKIND*source(i+start1+1,j+start2,k+start3)
     &               - 8._RKIND*source(i+start1-1,j+start2,k+start3)
     &               + 1._RKIND*source(i+start1-2,j+start2,k+start3))


                dest2(i,j,k) = fact2*(
     &               - 1._RKIND*source(i+start1,j+start2+2,k+start3)
     &               + 8._RKIND*source(i+start1,j+start2+1,k+start3)
     &               - 8._RKIND*source(i+start1,j+start2-1,k+start3)
     &               + 1._RKIND*source(i+start1,j+start2-2,k+start3))

              enddo
            enddo
          enddo
        endif
c     Step 4: Evaluate 3D 4th-order gradients with inner OpenMP on grids
c     of >= 2048 cells.
        if (ndim .eq. 3) then
          nthreads = 1
          if (ddim1*ddim2*ddim3 .ge. 2048) then
!$          nthreads = enzo_omp_inner_threads()
          endif
!$omp parallel do if (nthreads .gt. 1) num_threads(nthreads)
!$omp& default(shared) private(k, j, i) schedule(static)
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1

                dest1(i,j,k) = fact1*(
     &               - 1._RKIND*source(i+start1+2,j+start2,k+start3)
     &               + 8._RKIND*source(i+start1+1,j+start2,k+start3)
     &               - 8._RKIND*source(i+start1-1,j+start2,k+start3)
     &               + 1._RKIND*source(i+start1-2,j+start2,k+start3))

c               Evaluate y and z 4th-order components into dest2..3.
                dest2(i,j,k) = fact2*(
     &          - 1._RKIND*source(i+start1,j+start2+2,k+start3)
     &          + 8._RKIND*source(i+start1,j+start2+1,k+start3)
     &          - 8._RKIND*source(i+start1,j+start2-1,k+start3)
     &          + 1._RKIND*source(i+start1,j+start2-2,k+start3))


                dest3(i,j,k) = fact3*(
     &          - 1._RKIND*source(i+start1,j+start2,k+start3+2)
     &                + 8._RKIND*source(i+start1,j+start2,k+start3+1)
     &          - 8._RKIND*source(i+start1,j+start2,k+start3-1)
     &          + 1._RKIND*source(i+start1,j+start2,k+start3-2))

              enddo
            enddo
          enddo
        endif


#elif defined(GRAVITY_6S)
c     Step 1: Set 6th-order central-difference scale (-1 / 60*del) and
c     require symmetric iflag == 1 (incompatible with ZEUS staggering).
        fact1 = -1._RKIND/delx/60._RKIND
        fact2 = -1._RKIND/dely/60._RKIND
        fact3 = -1._RKIND/delz/60._RKIND

        if (iflag.ne.1) then
          write(*,*) 'Error: Need symmetric gravity for 6th order.'
          write(*,*) '       Do not use ZEUS for hydro.'
          return
        endif
c     Step 2: Evaluate 1D 6th-order potential gradient along x.
        if (ndim .eq. 1) then
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1
                dest1(i,j,k) = fact1*(
     &                1._RKIND * source(i+start1+3,j+start2,k+start3)
     &               -9._RKIND * source(i+start1+2,j+start2,k+start3)
     &              +45._RKIND * source(i+start1+1,j+start2,k+start3)
     &              -45._RKIND * source(i+start1-1,j+start2,k+start3)
     &               +9._RKIND * source(i+start1-2,j+start2,k+start3)
     &               -1._RKIND * source(i+start1-3,j+start2,k+start3))
              enddo
            enddo
          enddo
        endif
c     Step 3: Evaluate 2D 6th-order potential gradients along x and y.
        if (ndim .eq. 2) then
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1

                dest1(i,j,k) = fact1*(
     &                1._RKIND * source(i+start1+3,j+start2,k+start3)
     &               -9._RKIND * source(i+start1+2,j+start2,k+start3)
     &              +45._RKIND * source(i+start1+1,j+start2,k+start3)
     &              -45._RKIND * source(i+start1-1,j+start2,k+start3)
     &               +9._RKIND * source(i+start1-2,j+start2,k+start3)
     &               -1._RKIND * source(i+start1-3,j+start2,k+start3))


                dest2(i,j,k) = fact2*(
     &                1._RKIND * source(i+start1,j+start2+3,k+start3)
     &               -9._RKIND * source(i+start1,j+start2+2,k+start3)
     &              +45._RKIND * source(i+start1,j+start2+1,k+start3)
     &              -45._RKIND * source(i+start1,j+start2-1,k+start3)
     &               +9._RKIND * source(i+start1,j+start2-2,k+start3)
     &               -1._RKIND * source(i+start1,j+start2-3,k+start3))

              enddo
            enddo
          enddo
        endif
c     Step 4: Evaluate 3D 6th-order gradients with inner OpenMP on grids
c     of >= 2048 cells.
        if (ndim .eq. 3) then
          nthreads = 1
          if (ddim1*ddim2*ddim3 .ge. 2048) then
!$          nthreads = enzo_omp_inner_threads()
          endif
!$omp parallel do if (nthreads .gt. 1) num_threads(nthreads)
!$omp& default(shared) private(k, j, i) schedule(static)
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1

                dest1(i,j,k) = fact1*(
     &                1._RKIND * source(i+start1+3,j+start2,k+start3)
     &               -9._RKIND * source(i+start1+2,j+start2,k+start3)
     &              +45._RKIND * source(i+start1+1,j+start2,k+start3)
     &              -45._RKIND * source(i+start1-1,j+start2,k+start3)
     &               +9._RKIND * source(i+start1-2,j+start2,k+start3)
     &               -1._RKIND * source(i+start1-3,j+start2,k+start3))

c               Evaluate y and z 6th-order components into dest2..3.
                dest2(i,j,k) = fact2*(
     &                1._RKIND * source(i+start1,j+start2+3,k+start3)
     &               -9._RKIND * source(i+start1,j+start2+2,k+start3)
     &              +45._RKIND * source(i+start1,j+start2+1,k+start3)
     &              -45._RKIND * source(i+start1,j+start2-1,k+start3)
     &               +9._RKIND * source(i+start1,j+start2-2,k+start3)
     &               -1._RKIND * source(i+start1,j+start2-3,k+start3))


                dest3(i,j,k) = fact3*(
     &                1._RKIND * source(i+start1,j+start2,k+start3+3)
     &               -9._RKIND * source(i+start1,j+start2,k+start3+2)
     &              +45._RKIND * source(i+start1,j+start2,k+start3+1)
     &              -45._RKIND * source(i+start1,j+start2,k+start3-1)
     &               +9._RKIND * source(i+start1,j+start2,k+start3-2)
     &               -1._RKIND * source(i+start1,j+start2,k+start3-3))

              enddo
            enddo
          enddo
        endif

#else
c     Step 1: Set 2nd-order scale factor (-1 / ((iflag+1)*del)) for
c     central (iflag=1) or one-sided ZEUS face (iflag=0) differences.
        fact1 = -1._RKIND/(REAL(iflag+1,RKIND)*delx)
        fact2 = -1._RKIND/(REAL(iflag+1,RKIND)*dely)
        fact3 = -1._RKIND/(REAL(iflag+1,RKIND)*delz)
c     Step 2: Evaluate 1D 2nd-order potential gradient along x.
        if (ndim .eq. 1) then
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1
                dest1(i,j,k) = fact1*(
     &                  source(i+start1+iflag,j+start2,k+start3) -
     &                  source(i+start1-1    ,j+start2,k+start3)  )
              enddo
            enddo
          enddo
        endif
c     Step 3: Evaluate 2D 2nd-order potential gradients along x and y.
        if (ndim .eq. 2) then
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1
                dest1(i,j,k) = fact1*(
     &                  source(i+start1+iflag,j+start2,k+start3) -
     &                  source(i+start1-1    ,j+start2,k+start3)  )
                dest2(i,j,k) = fact2*(
     &                  source(i+start1,j+start2+iflag,k+start3) -
     &                  source(i+start1,j+start2-1    ,k+start3)  )
              enddo
            enddo
          enddo
        endif
c     Step 4: Evaluate 3D 2nd-order gradients with inner OpenMP on grids
c     of >= 2048 cells.
        if (ndim .eq. 3) then
          nthreads = 1
          if (ddim1*ddim2*ddim3 .ge. 2048) then
!$          nthreads = enzo_omp_inner_threads()
          endif
!$omp parallel do if (nthreads .gt. 1) num_threads(nthreads)
!$omp& default(shared) private(k, j, i) schedule(static)
          do k=1, ddim3
            do j=1, ddim2
              do i=1, ddim1
                dest1(i,j,k) = fact1*(
     &                  source(i+start1+iflag,j+start2,k+start3) -
     &                  source(i+start1-1    ,j+start2,k+start3)  )
                dest2(i,j,k) = fact2*(
     &                  source(i+start1,j+start2+iflag,k+start3) -
     &                  source(i+start1,j+start2-1    ,k+start3)  )
                dest3(i,j,k) = fact3*(
     &                  source(i+start1,j+start2,k+start3+iflag) -
     &                  source(i+start1,j+start2,k+start3-1    )  )
              enddo
            enddo
          enddo
        endif

#endif

c
c
        return
      end
