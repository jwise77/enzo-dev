#include "error.def"
#include "fortran.def"
#ifdef CRAYX1

#ifdef CONFIG_BFLOAT_4

c     In-place 1D single-precision complex FFT via Cray X1 ccfft
c     (isys=0). Initializes table with i0=0 then executes jdir=idir.
c     Unscaled for idir=-1; normalized by 1/n1 otherwise. rank/n2/n3
c     are unused (shared wrapper interface). table is REAL*8 per LIBSCI.
      subroutine cray_1d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, idir
        CMPLX_PREC :: x(n1)

        REAL*4 :: factor
        REAL*4 :: scale

        REAL*8 :: table(100+8*n1)
        REAL*4 :: work(8*n1)

        integer*4 :: jdir
        integer*4 :: m1, m2, m3, i0

        m1 = n1
        i0 = 0
        jdir = idir

        factor = 1.0/REAL(n1,RKIND)

        if( jdir == -1 ) then
          scale = 1.0_RKIND
        else
          scale = factor
        end if

        call ccfft(  i0, m1, scale, x, x, table, work, i0)
        call ccfft(jdir, m1, scale, x, x, table, work, i0)

        return
      end




c     In-place 2D single-precision complex FFT via Cray X1 ccfft2d
c     (isys=0, leading dim n1). Initializes with i0=0 then executes
c     jdir=idir; unscaled for idir=-1, scaled by 1/(n1*n2) otherwise.
c     rank and n3 are unused. table is REAL*8 per Cray LIBSCI.
      subroutine cray_2d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, idir
        CMPLX_PREC :: x(n1,n2)

        REAL*4 :: factor
        REAL*4 :: scale

        REAL*8 :: table(100+n1+n2)
        REAL*4 :: work(2048*max(n1,n2))

        integer*4 :: jdir
        integer*4 :: m1, m2, m3, i0

        m1 = n1
        m2 = n2
        jdir = idir
        i0 = 0

        factor = 1.0/(REAL(n1,RKIND)*REAL(n2,RKIND))

        if( jdir == -1 ) then
          scale = 1.0_RKIND
        else
          scale = factor
        end if

        call ccfft2d(  i0, m1, m2, scale, x, m1, x, m1, table, work, i0)
        call ccfft2d(jdir, m1, m2, scale, x, m1, x, m1, table, work, i0)

        return
      end




c     In-place 3D single-precision complex FFT via Cray X1 ccfft3d
c     (isys=0, leading dims n1, n2). Initializes with i0=0 then runs
c     jdir=idir; unscaled for idir=-1, scaled by 1/(n1*n2*n3) else.
c     rank is unused. table is REAL*8 per Cray LIBSCI.
      subroutine cray_3d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, idir
        CMPLX_PREC :: x(n1,n2,n3)

        REAL*4 :: factor
        REAL*4 :: scale

        REAL*8 :: table(100+n1+n2+n3)
        REAL*4 :: work(2048*max(n1,n2,n3))

        integer*4 :: jdir
        integer*4 :: m1, m2, m3, i0

        m1 = n1
        m2 = n2
        m3 = n3
        jdir = idir
        i0 = 0

        factor = 1.0/(REAL(n1,RKIND)*REAL(n2,RKIND)*REAL(n3,RKIND))

        if( jdir == -1 ) then
          scale = 1.0_RKIND
        else
          scale = factor
        end if

        call ccfft3d(  i0, m1, m2, m3, scale, x, m1, m2, x, m1, m2,
     &              table, work, i0)
        call ccfft3d(jdir, m1, m2, m3, scale, x, m1, m2, x, m1, m2,
     &              table, work, i0)

        return
      end

#endif

#ifdef CONFIG_BFLOAT_8

c     In-place 1D double-precision complex FFT via Cray X1 zzfft
c     (isys=0). Initializes table with i0=0 then executes jdir=idir.
c     Unscaled for idir=-1; normalized by 1/n1 otherwise. rank/n2/n3
c     are unused (shared wrapper interface).
      subroutine cray_1d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, idir
        CMPLX_PREC :: x(n1)

        REAL*8 :: factor
        REAL*8 :: scale

        REAL*8 :: table(100+8*n1)
        REAL*8 :: work(8*n1)

        integer*4 :: jdir
        integer*4 :: m1, m2, m3, i0

        m1 = n1
        jdir = idir
        i0 = 0

        factor = 1.0d-00/REAL(n1,RKIND)

        if( jdir == -1 ) then
          scale = 1.0_RKIND
        else
          scale = factor
        end if

        call zzfft(  i0, m1, scale, x, x, table, work, i0)
        call zzfft(jdir, m1, scale, x, x, table, work, i0)

        return
      end




c     In-place 2D double-precision complex FFT via Cray X1 zzfft2d
c     (isys=0, leading dim n1). Initializes with i0=0 then executes
c     jdir=idir; unscaled for idir=-1, scaled by 1/(n1*n2) otherwise.
c     rank and n3 are unused.
      subroutine cray_2d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, idir
        CMPLX_PREC :: x(n1,n2)

        REAL*8 :: factor
        REAL*8 :: scale

        REAL*8 :: table(100+2*(n1+n2))
        REAL*8 :: work(2048*max(n1,n2))

        integer*4 :: jdir
        integer*4 :: m1, m2, m3, i0

        m1 = n1
        m2 = n2
        jdir = idir
        i0 = 0

        factor = 1.0d-00/(REAL(n1,RKIND)*REAL(n2,RKIND))

        if( jdir == -1 ) then
          scale = 1.0_RKIND
        else
          scale = factor
        end if

        call zzfft2d(  i0, m1, m2, scale, x, m1, x, m1, table, work, i0)
        call zzfft2d(jdir, m1, m2, scale, x, m1, x, m1, table, work, i0)

        return
      end




c     In-place 3D double-precision complex FFT via Cray X1 zzfft3d
c     (isys=0, leading dims n1, n2). Initializes with i0=0 then runs
c     jdir=idir; unscaled for idir=-1, scaled by 1/(n1*n2*n3) else.
c     rank is unused.
      subroutine cray_3d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, idir
        CMPLX_PREC :: x(n1,n2,n3)

        REAL*8 :: factor
        REAL*8 :: scale

        REAL*8 :: table(100+2*(n1+n2+n3))
        REAL*8 :: work(2048*max(n1,n2,n3))

        integer*4 :: jdir
        integer*4 :: m1, m2, m3, i0

!     for isys=1
!     R_PREC :: work(4*ncpus*max(n1*n2, n2*n3, n3*n1))

        m1 = n1
        m2 = n2
        m3 = n3
        jdir = idir
        i0 = 0

        factor = 1.0d-00/(REAL(n1,RKIND)*REAL(n2,RKIND)*REAL(n3,RKIND))

        if( jdir == -1 ) then
          scale = 1.0_RKIND
        else
          scale = factor
        end if

        call zzfft3d(  i0, m1, m2, m3, scale, x, m1, m2, x, m1, m2,
     &              table, work, i0)
        call zzfft3d(jdir, m1, m2, m3, scale, x, m1, m2, x, m1, m2,
     &              table, work, i0)

        return
      end

#endif

#else

c     Abort stub compiled when CRAYX1 is undefined; logs to stderr and
c     terminates via ERROR_MESSAGE.
      subroutine cray_1d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) rank, n1, n2, n3, idir
        CMPLX_PREC x(n1)

        write(0,'("Dummy Cray X1 1D FFT - error")')
        ERROR_MESSAGE

        return
      end

c     Abort stub compiled when CRAYX1 is undefined; logs to stderr and
c     terminates via ERROR_MESSAGE.
      subroutine cray_2d(x, rank, n1, n2, n3, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) rank, n1, n2, n3, idir
        CMPLX_PREC x(n1,n2)

        write(0,'("Dummy Cray X1 2D FFT - error")')
        ERROR_MESSAGE

        return
      end

c     Abort stub compiled when CRAYX1 is undefined; logs to stderr and
c     terminates via ERROR_MESSAGE.
      subroutine cray_3d( x, rank, n1, n2, n3, idir )

        implicit none
#include "fortran_types.def"

        integer(kind=4) rank, n1, n2, n3, idir
        CMPLX_PREC x(n1,n2,n3)

        write(0,'("Dummy Cray X1 3D FFT - error")')
        ERROR_MESSAGE

        return
      end

#endif
