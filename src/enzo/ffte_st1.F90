! In-place 1D stride-1 complex FFT wrapper around FFTE's `ffte_zfft1d`.
! Initializes the plan (`iopt = 0`) then transforms `x(n1)` with `idir`.
! Allocates local `work(2*n1)` per call (thread-safe, no shared state).
! Normalization is left to `ffte_zfft1d`; `factor` and `scale` are unused.
      subroutine ffte_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        R_PREC :: factor
        R_PREC :: scale
        CMPLX_PREC, allocatable :: work(:)

        integer(kind=4) :: nwork, jdir
        integer(kind=4) :: m1

        m1 = n1
        nwork = n1*2
        jdir = idir

        allocate (work(nwork))

        call ffte_zfft1d(x, m1, 0, work)
        call ffte_zfft1d(x, m1, jdir, work)

        deallocate (work)

!     factor = 1.0/REAL(n1,RKIND)

!     if( jdir == 1 ) then
!       scale = 1.0
!     else
!       scale = factor
!     end if

      end subroutine ffte_st1
