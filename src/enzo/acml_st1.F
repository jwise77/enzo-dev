#include "error.def"
#include "fortran.def"

#ifdef XT3

#ifdef CONFIG_BFLOAT_4

! Purpose: Compute a single-precision 1D complex-to-complex FFT of length `n1`
! in place using Cray XT3 ACML `cfft1d` (when compiled with `-DXT3` and 4-byte
! `Real`). `x(n1)` is transformed according to `idir` (-1 forward, +1 inverse)
! and rescaled by `sqrt(n1)` (`idir == -1`) or `1/sqrt(n1)` otherwise.
      subroutine acml_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        REAL*4 :: factor
        REAL*4 :: scale
        complex*8, allocatable :: work(:)

        integer*4 :: nwork, jdir
        integer*4 :: m1, info, i

        m1 = n1
        nwork = 5*n1+100
        jdir = idir

        allocate( work(nwork) )

        call cfft1d(0, m1, x, work, info)
        call cfft1d(jdir,    m1, x, work, info)

        deallocate( work )

        if( idir == -1 ) then
          do i = 1, n1
            x(i) = x(i) * sqrt(REAL(n1,RKIND))
          end do
        else
          do i = 1, n1
            x(i) = x(i) / sqrt(REAL(n1,RKIND))
          end do
        end if

        return
      end

#endif

#ifdef CONFIG_BFLOAT_8

! Purpose: Compute a double-precision 1D complex-to-complex FFT of length `n1`
! in place using Cray XT3 ACML `zfft1d` (when compiled with `-DXT3` and 8-byte
! `Real`). `x(n1)` is transformed according to `idir` (-1 forward, +1 inverse)
! and rescaled by `sqrt(n1)` (`idir == -1`) or `1/sqrt(n1)` otherwise.
      subroutine acml_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        REAL*8 :: factor
        REAL*8 :: scale
        complex*16, allocatable :: work(:)

        integer*4 :: nwork, jdir
        integer*4 :: m1, info, i

        m1 = n1
        nwork = 5*n1+100
        jdir = idir

        allocate( work(nwork) )

        call zfft1d(0, m1, x, work, info)
        if( info .ne. 0 ) write(0,'("Info1 = ",i4)') info
        call zfft1d(jdir,    m1, x, work, info)
        if( info .ne. 0 ) write(0,'("Info2 = ",i4)') info


        deallocate( work )

        if( idir == -1 ) then
          do i = 1, n1
            x(i) = x(i) * sqrt(REAL(n1,RKIND))
          end do
        else
          do i = 1, n1
            x(i) = x(i) / sqrt(REAL(n1,RKIND))
          end do
        end if

        return
      end

#endif

#else

! Fallback stub for `acml_st1(x, n1, idir)` when compiled without `-DXT3`:
! prints an ACML stride-1 error diagnostic and aborts via `ERROR_MESSAGE`.
      subroutine acml_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4) n1, idir
        CMPLX_PREC x(n1)

        write(0,'("ACML stride 1 FFT error")')
        ERROR_MESSAGE

        return
      end

#endif
