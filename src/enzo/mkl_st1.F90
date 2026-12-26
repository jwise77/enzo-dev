#include "error.def"
#include "fortran.def"

! Complex to CMPLX_PREC

! isign = 0   initialize coeffts
! isign = -1  forward normal
! isign = +1  inverse normal
! isign = -2  forward normal in, bit-rev out
! isign = +2  inverse input bit-rev, out normal

! cfft1d( r, n, isign, wsave )
! zfft1d( r, n, isign, wsave )

! r(n)  CMPLX_PREC / double CMPLX_PREC
! n     integer(kind=4) must be power of 2
! wsave CMPLX_PREC / double CMPLX_PREC  array((3*n)/2)

#ifdef MKL

#ifdef CONFIG_BFLOAT_4

      subroutine mkl_st1(x, n1, idir)

        use, intrinsic :: iso_fortran_env, only: error_unit, real64
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        integer(kind=4) :: power_of_2

        real*4 :: factor
        real*4 :: scale
        complex*8, allocatable :: wsave(:)

        integer(kind=4) :: isign, n

        if (power_of_2(n1) .ne. 0) then
          write (error_unit, '("Non-power-of-2 in mkl_st1 call")')
          stop "BAD_FFT"
        end if

        n = n1

        allocate (wsave(3*n/2))

        isign = 0
        call cfft1d(x, n, isign, wsave)
        isign = idir
        call cfft1d(x, n, isign, wsave)

        deallocate (wsave)

      end subroutine mkl_st1

#endif

#ifdef CONFIG_BFLOAT_8

! Compute 1D double-precision complex FFT in-place using MKL zfft1d.
! Validates that n1 is a power of two, initializes wsave, and transforms
! x(n1) in direction idir (-1 forward, +1 inverse).
      subroutine mkl_st1(x, n1, idir)

        use, intrinsic :: iso_fortran_env, only: error_unit, real64
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        integer(kind=4) :: power_of_2

        real(kind=real64) :: factor
        real(kind=real64) :: scale
        complex*16, allocatable :: wsave(:)

        integer(kind=4) :: isign, n

        if (power_of_2(n1) .ne. 0) then
          write (error_unit, '("Non-power-of-2 in mkl_st1 call")')
          stop "BAD_FFT"
        end if

        n = n1

        allocate (wsave(3*n/2))

        isign = 0
        call zfft1d(x, n, isign, wsave)
        isign = idir
        call zfft1d(x, n, isign, wsave)

        deallocate (wsave)

      end subroutine mkl_st1

#endif

#else

! Stub for mkl_st1 when compiled without MKL: prints an error to
! error_unit and aborts via ERROR_MESSAGE.
      subroutine mkl_st1(x, n1, idir)

        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        write (error_unit, '("MKL stride 1 FFT error")')
        ERROR_MESSAGE

      end subroutine mkl_st1

#endif
