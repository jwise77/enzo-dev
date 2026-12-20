#include "error.def"
#include "fortran.def"

#ifdef ALTIX

#ifdef CONFIG_BFLOAT_4

      subroutine sgi_st1(x, n1, idir)

        use, intrinsic :: iso_fortran_env, only: error_unit, real64
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        real*4 :: factor
        real*4 :: scale

        integer(kind=4) :: jdir
        integer(kind=4) :: m1, i0, i1

        real*4 :: work(2*n1)
        real*4 :: table(2*n1 + 256)
        integer(kind=4) :: isys(0:1)

        isys(0) = 1
        m1 = n1
!     SGI is backwards: inverse = 1
        jdir = -idir
        i0 = 0
        i1 = idir

        factor = 1.0e-00/real(n1, RKIND)

        if (idir == -1) then
          scale = 1.0e-00
        else
          scale = factor
        end if

        call ccfft(i0, m1, scale, x, x, table, work, isys)
        call ccfft(i1, m1, scale, x, x, table, work, isys)

      end subroutine sgi_st1

#endif

#ifdef CONFIG_BFLOAT_8

      subroutine sgi_st1(x, n1, idir)

        use, intrinsic :: iso_fortran_env, only: error_unit, real64
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        real(kind=real64) :: factor
        real(kind=real64) :: scale

        integer(kind=4) :: jdir
        integer(kind=4) :: m1, i0, i1

        real(kind=real64) :: work(2*n1)
        real(kind=real64) :: table(2*n1 + 256)
        integer(kind=4) :: isys(0:1)

        isys(0) = 1
        m1 = n1
!     SGI is backwards: inverse = 1
        jdir = -idir
        i0 = 0
        i1 = idir

        factor = 1.0e-00_real64/real(n1, RKIND)

        if (idir == -1) then
          scale = 1.0e-00_real64
        else
          scale = factor
        end if

!     write(0,'("ZZFFT idir, jdir, scale, factor", 2i4, 2(1pe12.5))')
!    &  idir, jdir, scale, factor

        call zzfft(i0, m1, scale, x, x, table, work, isys)
        call zzfft(i1, m1, scale, x, x, table, work, isys)

      end subroutine sgi_st1

#endif

#else

      subroutine sgi_st1(x, n1, idir)

        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        write (error_unit, '("SGI stride 1 FFT error")')
        ERROR_MESSAGE

      end subroutine sgi_st1

#endif
