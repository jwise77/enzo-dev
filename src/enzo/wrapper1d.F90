#include "error.def"
#include "fortran.def"

! Purpose: Stride-1 1D in-place complex FFT wrapper called by select_fft.
! Validates rank == 1 and n2 == n3 == 1, then dispatches CMPLX_PREC
! array `x(n1)` to external 1D FFT callback `method` (`dir = -1` forward,
! `+1` inverse). Serial host execution.
      subroutine wrapper1d(x, rank, n1, n2, n3, dir, method)

        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: rank, n1, n2, n3, dir
        CMPLX_PREC, intent(inout) :: x(n1)
        external :: method

        integer(kind=4) :: n(3)

        if (rank /= 1) then
          write (error_unit, *) "1D wrapper rank != 1"
          ERROR_MESSAGE
        end if

        if (n2 /= 1) then
          write (error_unit, *) "1D wrapper dim2 > 1"
          ERROR_MESSAGE
        end if

        if (n3 /= 1) then
          write (error_unit, *) "1D wrapper dim3 > 1"
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = 1
        n(3) = 1

        call fftwrap1d(x(1), n, dir, method)

      end subroutine wrapper1d

! Thin assumed-size adapter invoking 1D FFT callback `method(a, n(1), dir)`.
      subroutine fftwrap1d(a, n, dir, method)

        implicit none
#include "fortran_types.def"

        CMPLX_PREC, intent(inout) :: a(*)
        integer(kind=4), intent(in) :: n(3)
        integer(kind=4), intent(in) :: dir
        external :: method

        call method(a, n(1), dir)

      end subroutine fftwrap1d
