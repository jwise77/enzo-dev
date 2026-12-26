#include "../enzo/fortran.def"
#include "../enzo/error.def"

#ifdef ALTIX

#ifdef CONFIG_BFLOAT_4


! Single-precision (CONFIG_BFLOAT_4) SGI Altix SCSL 1D stride-1 complex FFT.
! Transforms x(n1) in place using ccfft: i0 = 0 initializes table/work, then
! i1 = idir executes the pass with scale = 1 (idir = -1, forward) or 1/n1
! (inverse). Serial host-only backend; no MPI, OpenMP, or GPU offload.
      subroutine sgi_st1(x, n1, idir)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        REAL*4 :: factor
        REAL*4 :: scale

        integer*4 :: jdir
        integer*4 :: m1, i0, i1

        REAL*4 :: work(2*n1)
        REAL*4 :: table(2*n1+256)
        integer*4 :: isys(0:1)

        isys(0) = 1
        m1 = n1
!     SGI convention: inverse = 1; jdir is unused (i1 = idir is passed).
        jdir = -idir
        i0 = 0
        i1 = idir

        factor = 1.0e-00/REAL(n1,RKIND)

        if( idir == -1 ) then
          scale = 1.0e-00
        else
          scale = factor
        end if

        call ccfft(i0, m1, scale, x, x, table, work, isys)
        call ccfft(i1, m1, scale, x, x, table, work, isys)

        return
      end

#endif



#ifdef CONFIG_BFLOAT_8

! Double-precision (CONFIG_BFLOAT_8) SGI Altix SCSL 1D stride-1 complex FFT.
! Transforms x(n1) in place using zzfft: i0 = 0 initializes table/work, then
! i1 = idir executes the pass with scale = 1 (idir = -1, forward) or 1/n1
! (inverse). Serial host-only backend; no MPI, OpenMP, or GPU offload.
      subroutine sgi_st1(x, n1, idir)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        REAL*8 :: factor
        REAL*8 :: scale

        integer*4 :: jdir
        integer*4 :: m1, i0, i1

        REAL*8 :: work(2*n1)
        REAL*8 :: table(2*n1+256)
        integer*4 :: isys(0:1)

        isys(0) = 1
        m1 = n1
!     SGI convention: inverse = 1; jdir is unused (i1 = idir is passed).
        jdir = -idir
        i0 = 0
        i1 = idir

        factor = 1.0d-00/REAL(n1,RKIND)

        if( idir == -1 ) then
          scale = 1.0d-00
        else
          scale = factor
        end if

!     write(0,'("ZZFFT idir, jdir, scale, factor", 2i4, 2(1pe12.5))')
!    &  idir, jdir, scale, factor

        call zzfft(i0, m1, scale, x, x, table, work, isys)
        call zzfft(i1, m1, scale, x, x, table, work, isys)

        return
      end

#endif

#else

! Fallback stub compiled when ALTIX is undefined: aborts via ERROR_MESSAGE
! if the SGI Altix stride-1 FFT backend is invoked on another platform.
      subroutine sgi_st1(x, n1, idir)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        write(0,'("SGI stride 1 FFT error")')
        ERROR_MESSAGE

        return
      end

#endif
