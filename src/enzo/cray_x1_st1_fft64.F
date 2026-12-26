#include "error.def"
#include "fortran.def"

#ifdef CRAYX1

#ifdef CONFIG_BFLOAT_4

c     In-place 1D stride-1 single-precision complex FFT via Cray X1
c     ccfft (isys=0). Initializes table with i0=0 then runs jdir=idir.
c     Unscaled for idir=-1; normalized by 1/n1 otherwise. Uses stack
c     table (REAL*8 per LIBSCI) and REAL*4 work arrays.
      subroutine cray_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        REAL*4 :: factor
        REAL*4 :: scale

        REAL*8 :: table(100+8*n1)
        REAL*4 :: work(8*n1)

        integer*4 :: jdir
        integer*4 :: m1, i0

        m1 = n1
        i0 = 0
        jdir = idir

        factor = 1.0/REAL(n1,RKIND)

        if( jdir == -1 ) then
          scale = 1._RKIND
        else
          scale = factor
        end if

        call ccfft(  i0, m1, scale, x, x, table, work, i0)
        call ccfft(jdir, m1, scale, x, x, table, work, i0)

        return
      end

#endif

#ifdef CONFIG_BFLOAT_8

c     In-place 1D stride-1 double-precision complex FFT via Cray X1
c     zzfft (isys=0). Initializes table with i0=0 then runs jdir=idir.
c     Unscaled for idir=-1; normalized by 1/n1 otherwise. Uses stack
c     REAL*8 table and work arrays.
      subroutine cray_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        REAL*8 :: factor
        REAL*8 :: scale

        REAL*8 :: table(100+8*n1)
        REAL*8 :: work(8*n1)

        integer*4 :: jdir
        integer*4 :: m1, i0

        m1 = n1
        jdir = idir
        i0 = 0

        factor = 1._RKIND/REAL(n1,RKIND)

        if( jdir == -1 ) then
          scale = 1._RKIND
        else
          scale = factor
        end if

        call zzfft(  i0, m1, scale, x, x, table, work, i0)
        call zzfft(jdir, m1, scale, x, x, table, work, i0)

        return
      end

#endif

#else

c     Abort stub compiled when CRAYX1 is undefined; writes an error
c     to unit 0 and terminates via ERROR_MESSAGE.
      subroutine cray_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) n1, idir
        CMPLX_PREC x(n1)

        write(0,'("Dummy Cray X1 1D FFT - error")')
        ERROR_MESSAGE

        return
      end

#endif
