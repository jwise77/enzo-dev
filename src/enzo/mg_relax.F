c=======================================================================
c  SUBROUTINE MG_RELAX
c
c  Purpose: Perform one red-black Gauss-Seidel relaxation sweep for the
c    discretized Poisson operator on a uniform 1D/2D/3D grid in Enzo's
c    multigrid solver (Greg Bryan, Jan 1998; 4th/6th-order extensions by
c    Oliver Hahn, Feb 2010).
c
c  Inputs/Outputs:
c    solution(dim1,dim2,dim3) - in/out potential field in code units
c    rhs(dim1,dim2,dim3)      - in source/residual field in code units
c    ndim, dim1..3            - grid rank and dimensions
c
c  Discretization:
c    Selects compile-time Laplacian stencil and diagonal weight coef_d:
c      - GRAVITY_4S: 4th-order 13-pt (3D) stencil, 2-cell boundary margin
c      - GRAVITY_6S: 6th-order 19-pt (3D) stencil, 3-cell boundary margin
c      - Default:    2nd-order  7-pt (3D) stencil, 1-cell boundary margin
c    Scales rhs by grid-spacing factors h1..h3 = 1/prod(dim_k - 1).
c
c  Algorithm Steps:
c    Step 1: Determine 3D inner OpenMP thread count for 2nd-order mode.
c    Step 2: Precompute h1..h3 and diagonal relaxation weights coef1..3,
c            then run 1D, 2D, or 3D red-black relaxation for the active
c            stencil order (4th, 6th, or 2nd).
c    Step 3: For serial 3D 2nd-order (CACHE_AWARE), fuse slab k red and
c            slab k-1 black updates into a single cache-resident sweep.
c
c  Residency & Invariants: Operates in-place on caller-owned shared
c    arrays leaving boundary margins untouched. In 2nd-order 3D with
c    nthreads > 1 and dim1*dim2*dim3 >= 32768, red and black passes are
c    barrier-synchronized via OpenMP parallel do loops.
c-----------------------------------------------------------------------
c
      subroutine mg_relax(solution, rhs, ndim, dim1, dim2, dim3)
c
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) ndim, dim1, dim2, dim3
        R_PREC    solution(dim1, dim2, dim3), rhs(dim1, dim2, dim3)
c
c  locals
c
        integer(kind=4) i, j, k, ipass, istart, jstart, kstart
        integer(kind=4) nthreads
!$      integer(kind=4) enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC    h1, h2, h3, coef1, coef2, coef3

c     Step 1: Select inner OpenMP thread count for large 3D 2nd-order grids
        nthreads = 1
#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
        if (ndim .eq. 3 .and. dim1*dim2*dim3 .ge. 32768) then
!$        nthreads = enzo_omp_inner_threads()
        endif
#endif

#if defined(GRAVITY_4S) && !defined(GRAVITY_6S)
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c     -- standard 4th order 13-point Laplacian --
c

c
c     Step 2: Precompute spacing factors h1..h3 and 4th-order weights
c
        h1 = 1._RKIND/REAL(dim1-1,RKIND)
        if (ndim .ge. 2) h2 = h1/REAL(dim2-1,RKIND)
        if (ndim .ge. 3) h3 = h2/REAL(dim3-1,RKIND)
        coef1 = 12._RKIND/30._RKIND
        coef2 = 12._RKIND/60._RKIND
        coef3 = 12._RKIND/90._RKIND
c
c     Step 2a: 4th-order 1D red-black sweep (5-pt stencil, 2-cell margin)
c
        if (ndim .eq. 1) then
          do ipass=1, 2
            do i=ipass+2, dim1-2, 2
              solution(i,1,1) = coef1*((
     &                 - 1._RKIND * (solution(i+2,1,1)+
     &                          solution(i-2,1,1)) +
     &                 +16._RKIND * (solution(i+1,1,1)+
     &                          solution(i-1,1,1)) )
     &                 /12._RKIND-h1*rhs(i,1,1))
            enddo
          enddo
        endif
c
c     Step 2b: 4th-order 2D red-black sweep (9-pt stencil, 2-cell margin)
c
        if (ndim .eq. 2) then
          jstart = 1
          do ipass=1, 2
            istart = jstart
            do j=3, dim2-2
              do i=istart+2, dim1-2, 2
                solution(i,j,1) = coef2*((
     &                    - 1._RKIND * (solution(i+2,j,1)+
     &                             solution(i-2,j,1)+
     &                             solution(i,j+2,1)+
     &                             solution(i,j-2,1)) +
     &                    +16._RKIND * (solution(i+1,j,1)+
     &                             solution(i-1,j,1)+
     &          solution(i,j+1,1)+
     &                             solution(i,j-1,1)) )
     &                    /12._RKIND-h2*rhs(i,j,1))
              enddo
              istart = 3-istart
            enddo
            jstart = 3-jstart
          enddo
        endif
c
c     Step 2c: 4th-order 3D red-black sweep (13-pt stencil, 2-cell margin)
c
        if (ndim .eq. 3) then
          kstart = 1
          do ipass=1, 2
            jstart = kstart
            do k=3, dim3-2
              istart = jstart
              do j=3, dim2-2
                do i=istart+2, dim1-2, 2
                  solution(i,j,k) = coef3*((
     &                 - 1._RKIND * (solution(i+2,j,k)+
     &                          solution(i-2,j,k)+
     &                          solution(i,j+2,k)+
     &                          solution(i,j-2,k)+
     &                          solution(i,j,k+2)+
     &                          solution(i,j,k-2))
     &                 +16._RKIND * (solution(i+1,j,k)+
     &                          solution(i-1,j,k)+
     &            solution(i,j+1,k)+
     &                          solution(i,j-1,k)+
     &                          solution(i,j,k+1)+
     &                          solution(i,j,k-1)) )
     &                 /12._RKIND-h3*rhs(i,j,k))
                enddo
                istart = 3-istart
              enddo
              jstart = 3-jstart
            enddo
            kstart = 3-kstart
          enddo
        endif


#elif defined(GRAVITY_6S)
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c     -- standard 6th order 19-point Laplacian --
c

c
c     Step 2: Precompute spacing factors h1..h3 and 6th-order weights
c
        h1 = 1._RKIND/REAL(dim1-1,RKIND)
        if (ndim .ge. 2) h2 = h1/REAL(dim2-1,RKIND)
        if (ndim .ge. 3) h3 = h2/REAL(dim3-1,RKIND)
        coef1 = 1080._RKIND/2720._RKIND
        coef2 = 1080._RKIND/5440._RKIND
        coef3 = 1080._RKIND/8160._RKIND
c
c     Step 2a: 6th-order 1D red-black sweep (7-pt stencil, 3-cell margin)
c
        if (ndim .eq. 1) then
          do ipass=1, 2
            do i=ipass+3, dim1-3, 2
              solution(i,1,1) = coef1*((
     &                   1._RKIND * (solution(i+3,1,1)+
     &                          solution(i-3,1,1)) +
     &                 -96._RKIND * (solution(i+2,1,1)+
     &                          solution(i-2,1,1)) +
     &               +1455._RKIND * (solution(i+1,1,1)+
     &                          solution(i-1,1,1)) )
     &               /1080._RKIND-h1*rhs(i,1,1))
            enddo
          enddo
        endif
c
c     Step 2b: 6th-order 2D red-black sweep (13-pt stencil, 3-cell margin)
c
        if (ndim .eq. 2) then
          jstart = 1
          do ipass=1, 2
            istart = jstart
            do j=4, dim2-3
              do i=istart+3, dim1-3, 2
                solution(i,j,1) = coef2*((
     &                      1._RKIND * (solution(i+3,j,1)+
     &                             solution(i-3,j,1)+
     &                             solution(i,j+3,1)+
     &                             solution(i,j-3,1))
     &                    -96._RKIND * (solution(i+2,j,1)+
     &                             solution(i-2,j,1)+
     &                             solution(i,j+2,1)+
     &                             solution(i,j-2,1))
     &                  +1455._RKIND * (solution(i+1,j,1)+
     &                             solution(i-1,j,1)+
     &          solution(i,j+1,1)+
     &                             solution(i,j-1,1)))
     &                  /1080._RKIND-h2*rhs(i,j,1))
              enddo
              istart = 3-istart
            enddo
            jstart = 3-jstart
          enddo
        endif
c
c     Step 2c: 6th-order 3D red-black sweep (19-pt stencil, 3-cell margin)
c
        if (ndim .eq. 3) then
          kstart = 1
          do ipass=1, 2
            jstart = kstart
            do k=4, dim3-3
              istart = jstart
              do j=4, dim2-3
                do i=istart+3, dim1-3, 2
                  solution(i,j,k) = coef3*((
     &                   1._RKIND * (solution(i+3,j,k)+
     &                          solution(i-3,j,k)+
     &                          solution(i,j+3,k)+
     &                          solution(i,j-3,k)+
     &                          solution(i,j,k+3)+
     &                          solution(i,j,k-3))
     &                 -96._RKIND * (solution(i+2,j,k)+
     &                          solution(i-2,j,k)+
     &                          solution(i,j+2,k)+
     &                          solution(i,j-2,k)+
     &                          solution(i,j,k+2)+
     &                          solution(i,j,k-2))
     &               +1455._RKIND * (solution(i+1,j,k)+
     &                          solution(i-1,j,k)+
     &            solution(i,j+1,k)+
     &                          solution(i,j-1,k)+
     &                          solution(i,j,k+1)+
     &                          solution(i,j,k-1)) )
     &               /1080._RKIND-h3*rhs(i,j,k))
                enddo
                istart = 3-istart
              enddo
              jstart = 3-jstart
            enddo
            kstart = 3-kstart
          enddo
        endif


#else
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c     -- standard 2nd order 7-point Laplacian --
c

c
c     Step 2: Precompute spacing factors h1..h3 and 2nd-order weights
c
        h1 = 1._RKIND/REAL(dim1-1,RKIND)
        if (ndim .ge. 2) h2 = h1/REAL(dim2-1,RKIND)
        if (ndim .ge. 3) h3 = h2/REAL(dim3-1,RKIND)
        coef1 = 1._RKIND/2._RKIND
        coef2 = 1._RKIND/4._RKIND
        coef3 = 1._RKIND/6._RKIND

c
c     Step 2a: 2nd-order 1D red-black sweep (3-pt stencil, 1-cell margin)
c
        if (ndim .eq. 1) then
          do ipass=1, 2
            do i=ipass+1, dim1-1, 2
              solution(i,1,1) = coef1*(
     &                          solution(i-1,1,1)+solution(i+1,1,1) -
     &                          h1*rhs(i,1,1))
            enddo
          enddo
        endif
c
c     Step 2b: 2nd-order 2D red-black sweep (5-pt stencil, 1-cell margin)
c
        if (ndim .eq. 2) then
          jstart = 1
          do ipass=1, 2
            istart = jstart
            do j=2, dim2-1
              do i=istart+1, dim1-1, 2
                solution(i,j,1) = coef2*(
     &                  solution(i-1,j  ,1) + solution(i+1,j  ,1) +
     &                  solution(i  ,j-1,1) + solution(i  ,j+1,1) -
     &                  h2*rhs(i,j,1))
              enddo
              istart = 3-istart
            enddo
            jstart = 3-jstart
          enddo
        endif
c
c     Step 2c: 2nd-order 3D red-black sweep (7-pt stencil, 1-cell margin)
c
        if (ndim .eq. 3) then
          if (nthreads .gt. 1 .and.
     &        dim1*dim2*dim3 .ge. 32768) then
!$omp parallel num_threads(nthreads) default(shared)
!$omp& private(ipass, k, j, i, istart)
            do ipass=1, 2
!$omp do schedule(static)
              do k=2, dim3-1
                do j=2, dim2-1
                  istart = 1 + mod(k + j + ipass - 1,
     &                                   2)
                  do i=istart+1, dim1-1, 2
                    solution(i,j,k) = coef3*(
     &                 solution(i-1,j  ,k  ) + solution(i+1,j  ,k  ) +
     &                 solution(i  ,j-1,k  ) + solution(i  ,j+1,k  ) +
     &                 solution(i  ,j  ,k-1) + solution(i  ,j  ,k+1) -
     &                 h3*rhs(i,j,k))
                  enddo
                enddo
              enddo
!$omp end do
            enddo
!$omp end parallel
          else
            kstart = 1
#define CACHE_AWARE
#ifdef CACHE_AWARE
! Step 3: Cache-aware Gauss-Seidel sweep passing slab data once via cache.
            ! Red cells (even-even, odd-odd) on the first slab
            jstart = kstart
            istart = jstart
            do j = 2, dim2-1
              do i = istart+1, dim1-1, 2
                solution(i,j,2) = coef3*(
     &               solution(i-1,j  ,2) + solution(i+1,j  ,2) +
     &               solution(i  ,j-1,2) + solution(i  ,j+1,2) +
     &               solution(i  ,j  ,1) + solution(i  ,j  ,3) -
     &               h3*rhs(i,j,2))
              enddo
              istart = 3-istart
            enddo
            jstart = 3-jstart

            ! Fused loop with red/black cells
            do k = 3, dim3-1
              istart = jstart
              do j = 2, dim2-1
                do i = istart+1, dim1-1, 2
                  ! Red on this slab
                  solution(i,j,k) = coef3*(
     &                 solution(i-1,j  ,k  ) + solution(i+1,j  ,k  ) +
     &                 solution(i  ,j-1,k  ) + solution(i  ,j+1,k  ) +
     &                 solution(i  ,j  ,k-1) + solution(i  ,j  ,k+1) -
     &                 h3*rhs(i,j,k))
                  ! Black on previous slab
                  solution(i,j,k-1) = coef3*(
     &                 solution(i-1,j,k-1) + solution(i+1,j,k-1) +
     &                 solution(i,j-1,k-1) + solution(i,j+1,k-1) +
     &                 solution(i,j  ,k-2) + solution(i,j  ,k) -
     &                 h3*rhs(i,j,k-1))
                enddo
                istart = 3-istart
              enddo
              jstart = 3-jstart
            enddo

            ! Black cells (even-odd, odd-even) on the last slab
            istart = jstart
            do j = 2, dim2-1
              do i = istart+1, dim1-1, 2
                solution(i,j,dim3-1) = coef3*(
     &             solution(i-1,j,dim3-1) + solution(i+1,j,dim3-1)+
     &             solution(i,j-1,dim3-1) + solution(i,j+1,dim3-1)+
     &             solution(i,j  ,dim3-2) + solution(i,j  ,dim3) -
     &             h3*rhs(i,j,dim3-1))
              enddo
              istart = 3-istart
            enddo
#else
! Usual method: data is passed through cache twice
            do ipass=1, 2
              jstart = kstart
              do k=2, dim3-1
                istart = jstart
                do j=2, dim2-1
                  do i=istart+1, dim1-1, 2
                    solution(i,j,k) = coef3*(
     &                 solution(i-1,j  ,k  ) + solution(i+1,j  ,k  ) +
     &                 solution(i  ,j-1,k  ) + solution(i  ,j+1,k  ) +
     &                 solution(i  ,j  ,k-1) + solution(i  ,j  ,k+1) -
     &                 h3*rhs(i,j,k))
                  enddo
                  istart = 3-istart
                enddo
                jstart = 3-jstart
              enddo
              kstart = 3-kstart
            enddo
#endif /* CACHE_AWARE */
          endif
        endif
#endif
c
        return
      end
