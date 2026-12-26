#include "error.def"
#include "fortran.def"

! Purpose: Stride-1, cache-friendly 2D in-place complex FFT wrapper called
! by select_fft. Validates rank == 2 and n3 == 1, then transforms
! `x(n1, n2)` via two OpenMP-parallelized 1D FFT passes separated by
! `rotate2d` transposes using scratch array `y(n2, n1)`.
      subroutine wrapper2d(x, rank, n1, n2, n3, dir, method)

        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: rank, n1, n2, n3, dir
        CMPLX_PREC, intent(inout) :: x(n1, n2)
        external :: method

        CMPLX_PREC, allocatable :: y(:, :)
        integer(kind=4) :: n(3)
        integer(kind=4) :: i, j

        if (rank /= 2) then
          write (error_unit, *) "2D wrapper rank != 2"
          ERROR_MESSAGE
        end if

        if (n3 /= 1) then
          write (error_unit, *) "2D wrapper dim3 > 1"
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = 1
        n(3) = 1

! Pass 1: transform contiguous axis-1 pencils in parallel.
!$omp parallel do &
!$omp   private(j) &
!$omp   shared(n2, x, n, dir) &
!$omp   default(none)
        do j = 1, n2
          call fftwrap2d(x(1, j), n, dir, method)
        end do
!$omp end parallel do

        allocate (y(n2, n1))

! Transpose (n1,n2) -> (n2,n1) so axis-2 pencils are stride-1.
        call rotate2d(x, n1, n2, y)

        n(1) = n2

!$omp parallel do &
!$omp   private(i) &
!$omp   shared(n1, y, n, dir) &
!$omp   default(none)
        do i = 1, n1
          call fftwrap2d(y(1, i), n, dir, method)
        end do
!$omp end parallel do

        call rotate2d(y, n2, n1, x)

        deallocate (y)

      end subroutine wrapper2d

! Thin assumed-size adapter invoking 1D FFT callback `method(a, n(1), dir)`.
      subroutine fftwrap2d(a, n, dir, method)

        implicit none
#include "fortran_types.def"

        CMPLX_PREC, intent(inout) :: a(*)
        integer(kind=4), intent(in) :: n(3)
        integer(kind=4), intent(in) :: dir
        external :: method

        call method(a, n(1), dir)

      end subroutine fftwrap2d
