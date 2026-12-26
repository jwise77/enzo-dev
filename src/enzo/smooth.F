#include "fortran.def"
c=======================================================================
c  SUBROUTINE SMOOTH
c
c  Purpose: Applies an in-place 1D boxcar filter of width 2*nsmooth + 1
c    along each active axis (source1 along x, source2 along y, source3
c    along z) in code units (Greg Bryan, January 1998).
c  Inputs/Outputs: source1..3(sdim1,sdim2,sdim3) (in/out), ndim, nsmooth.
c    Indices are clamped to [2, sdim*] and index 1 is left unmodified.
c  Preconditions: sdim1..3 <= MAX_ANY_SINGLE_DIRECTION (stack scratch
c    buffer temp); serial host Fortran kernel (no MPI or OpenMP).
c=======================================================================
      subroutine smooth(source1, source2, source3, ndim,
     &                  sdim1, sdim2, sdim3, nsmooth)

        implicit NONE
#include "fortran_types.def"

c       Argument declarations
        integer(kind=4) sdim1, sdim2, sdim3, ndim, nsmooth
        R_PREC    source1(sdim1, sdim2, sdim3),
     &          source2(sdim1, sdim2, sdim3),
     &          source3(sdim1, sdim2, sdim3)

c       Local variables
        integer(kind=4) i, j, k, n, i1, j1, k1
        R_PREC    temp(MAX_ANY_SINGLE_DIRECTION), fact

        fact = 1._RKIND/(2._RKIND*REAL(nsmooth, RKIND) + 1._RKIND)

c     Smooth source1 along x using a (2*nsmooth + 1) boxcar; index 1 is preserved.
        if (ndim .ge. 1) then
          do k=1, sdim3
            do j=1, sdim2
              do i=1, sdim1
                temp(i) = 0._RKIND
              enddo
              do n=-nsmooth,+nsmooth
                do i=1, sdim1
                  i1 = min(max(i+n, 2), sdim1)
                  temp(i) = temp(i) + source1(i1,j,k)
                enddo
              enddo
              do i=2, sdim1
                source1(i,j,k) = temp(i)*fact
              enddo
            enddo
          enddo
        endif

c     Smooth source2 along y using a (2*nsmooth + 1) boxcar; index 1 is preserved.
        if (ndim .ge. 2) then
          do k=1, sdim3
            do i=1, sdim1
              do j=1, sdim2
                temp(j) = 0._RKIND
              enddo
              do n=-nsmooth,+nsmooth
                do j=1, sdim2
                  j1 = min(max(j+n, 2), sdim2)
                  temp(j) = temp(j) + source2(i,j1,k)
                enddo
              enddo
              do j=2, sdim2
                source2(i,j,k) = temp(j)*fact
              enddo
            enddo
          enddo
        endif

c     Smooth source3 along z using a (2*nsmooth + 1) boxcar; index 1 is preserved.
        if (ndim .ge. 3) then
          do j=1, sdim2
            do i=1, sdim1
              do k=1, sdim3
                temp(k) = 0._RKIND
              enddo
              do n=-nsmooth,+nsmooth
                do k=1, sdim3
                  k1 = min(max(k+n, 2), sdim3)
                  temp(k) = temp(k) + source3(i,j,k1)
                enddo
              enddo
              do k=2, sdim3
                source3(i,j,k) = temp(k)*fact
              enddo
            enddo
          enddo
        endif

        return
      end


c=======================================================================
c  SUBROUTINE SMOOTH2
c
c  Purpose: Applies a single-pass isotropic nearest-neighbor star filter
c    (3-point in 1D, 5-point in 2D, 7-point in 3D) from source to dest
c    in code units (Greg Bryan, January 1998).
c  Inputs/Outputs: source(sdim1,sdim2,sdim3) (in), dest (out), ndim.
c    Outer boundary planes (index 1 and sdim*) are copied unchanged.
c  Preconditions: source and dest must not alias; serial host Fortran
c    kernel (no MPI or OpenMP).
c=======================================================================
      subroutine smooth2(source, dest, ndim, sdim1, sdim2, sdim3)

        implicit NONE
#include "fortran_types.def"

c       Argument declarations
        integer(kind=4) sdim1, sdim2, sdim3, ndim
        R_PREC    source(sdim1, sdim2, sdim3), dest(sdim1, sdim2, sdim3)

c       Local variables
        integer(kind=4) i, j, k
        R_PREC    fact

c     1D 3-point box filter (weight 1/3) on interior cells; endpoints copy source.
        if (ndim .eq. 1) then
          fact = 1._RKIND/3._RKIND
          do i=2, sdim1-1
            dest(i,1,1) = fact*(source(i-1,1,1) + source(i,1,1) +
     &                          source(i+1,1,1))
          enddo
          dest(    1,1,1) = source(    1,1,1)
          dest(sdim1,1,1) = source(sdim1,1,1)
        endif

c     2D 5-point star filter (weight 1/5) on interior; boundary edges copy source.
        if (ndim .eq. 2) then
          fact = 1._RKIND/5._RKIND
          do j=2, sdim2-1
            do i=2, sdim1-1
              dest(i,j,1) = fact*(source(i-1,j,1) + source(i,j,1) +
     &                            source(i+1,j,1) + source(i,j-1,1) +
     &                                              source(i,j+1,1))
            enddo
            dest(    1,j,1) = source(    1,j,1)
            dest(sdim1,j,1) = source(sdim1,j,1)
          enddo
          do i=1, sdim1
            dest(i,    1,1) = source(i,    1,1)
            dest(i,sdim2,1) = source(i,sdim2,1)
          enddo
        endif

c     3D 7-point star filter (weight 1/7) on interior; outer faces copy source.
        if (ndim .eq. 3) then
          fact = 1._RKIND/7._RKIND
          do k=2, sdim3-1
            do j=2, sdim2-1
              do i=2, sdim1-1
                dest(i,j,k) = fact*(source(i,j,k) +
     &                     source(i-1,j,k) + source(i+1,j,k) +
     &                     source(i,j-1,k) + source(i,j+1,k) +
     &                     source(i,j,k-1) + source(i,j,k+1) )
              enddo
              dest(    1,j,k) = source(    1,j,k)
              dest(sdim1,j,k) = source(sdim1,j,k)
            enddo
            do i=1, sdim1
              dest(i,    1,k) = source(i,    1,k)
              dest(i,sdim2,k) = source(i,sdim2,k)
            enddo
          enddo
          do j=1, sdim2
            do i=1, sdim1
              dest(i,j,    1) = source(i,j,    1)
              dest(i,j,sdim3) = source(i,j,sdim3)
            enddo
          enddo
        endif
c
        return
      end
