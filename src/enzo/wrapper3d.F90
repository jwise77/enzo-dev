#include "error.def"
#include "fortran.def"

! Purpose: All stride-1, cache-friendly permuted 3D in-place complex FFT
! wrapper called by select_fft (Robert Harkness, Nov 2003). Validates
! rank == 3 and transforms `x(n1, n2, n3)` via three OpenMP
! `collapse(2)` 1D FFT passes separated by cyclic `rotate3d` axis
! permutations through scratch buffers `y(n2, n3, n1)` and `z(n3, n1, n2)`.
      subroutine wrapper3d(x, rank, n1, n2, n3, dir, method)

        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

!     Arguments

        integer(kind=4), intent(in) :: rank, n1, n2, n3, dir
        CMPLX_PREC, intent(inout) :: x(n1, n2, n3)
        external :: method

!     Locals

        CMPLX_PREC, allocatable :: y(:, :, :), z(:, :, :)
        integer(kind=4) :: n(3)
        integer(kind=4) :: i, j, k

        if (rank /= 3) then
          write (error_unit, *) "3D wrapper rank != 3"
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = 1
        n(3) = 1

! Pass 1: transform contiguous axis-1 pencils across (j, k).
!$omp parallel do &
!$omp   collapse(2) &
!$omp   private(j, k) &
!$omp   shared(n2, n3, x, n, dir) &
!$omp   default(none)
        do k = 1, n3
        do j = 1, n2
          call fftwrap3d(x(1, j, k), n, dir, method)
        end do
        end do
!$omp end parallel do

        allocate (y(n2, n3, n1))

! Pass 2: permute (n1,n2,n3) -> (n2,n3,n1) for stride-1 axis-2 FFTs.
        call rotate3d(x, n1, n2, n3, y)

        n(1) = n2

!$omp parallel do &
!$omp   collapse(2) &
!$omp   private(i, k) &
!$omp   shared(n1, n3, y, n, dir) &
!$omp   default(none)
        do i = 1, n1
        do k = 1, n3
          call fftwrap3d(y(1, k, i), n, dir, method)
        end do
        end do
!$omp end parallel do

        allocate (z(n3, n1, n2))

! Pass 3: permute -> (n3,n1,n2) for axis-3 FFTs, then restore layout.
        call rotate3d(y, n2, n3, n1, z)

        deallocate (y)

        n(1) = n3

!$omp parallel do &
!$omp   collapse(2) &
!$omp   private(i, j) &
!$omp   shared(n1, n2, z, n, dir) &
!$omp   default(none)
        do j = 1, n2
        do i = 1, n1
          call fftwrap3d(z(1, i, j), n, dir, method)
        end do
        end do
!$omp end parallel do

        call rotate3d(z, n3, n1, n2, x)

        deallocate (z)

      end subroutine wrapper3d

! Thin assumed-size adapter invoking 1D FFT callback `method(a, n(1), dir)`.
      subroutine fftwrap3d(a, n, dir, method)

        implicit none
#include "fortran_types.def"

        CMPLX_PREC, intent(inout) :: a(*)
        integer(kind=4), intent(in) :: n(3)
        integer(kind=4), intent(in) :: dir
        external :: method

        call method(a, n(1), dir)

      end subroutine fftwrap3d
