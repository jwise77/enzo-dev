c     1D in-place complex FFT wrapper around ffte_zfft1d (ffte4X.F).
c     x(n1) is transformed in place; n1 must be factored by 2, 3, and 5.
c     idir == -1 runs unscaled forward; idir == 1 runs 1/n1-scaled inverse.
c     Calls iopt=0 first to populate ffte_zfft1d's saved twiddle tables
c     (not thread-safe across varying n1; zfft1d0 uses OpenMP internally).
      subroutine ffte_st1(x, n1, idir)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC :: x(n1)

        R_PREC :: factor
        R_PREC :: scale
        CMPLX_PREC, allocatable :: work(:)

        integer(kind=4) :: nwork, jdir
        integer(kind=4) :: m1

        m1 = n1
        nwork = n1*2
        jdir = idir

        allocate( work(nwork) )

        call ffte_zfft1d(x, m1, 0, work)
        call ffte_zfft1d(x, m1, jdir,    work)

        deallocate( work )

!     factor = 1.0/REAL(n1,RKIND)

!     if( jdir == 1 ) then
!       scale = 1.0_RKIND
!     else
!       scale = factor
!     end if

        return
      end
