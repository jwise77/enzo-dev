! Stride-1 1D complex FFT callback wrapping Singleton's legacy fft66 kernel for
! Enzo's wrapper*d routines. `a(2*n)` stores n interleaved complex elements of kind
! R_PREC (real at odd indices, imaginary at even indices). `dir == -1` runs the
! unnormalized transform (isn = -2); any other `dir` runs the opposite-sign pass
! (isn = +2) scaled by 1/n. Stateless and thread-safe on disjoint OpenMP pencils.
      subroutine s66_st1(a, n, dir)

        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n, dir
        R_PREC, intent(inout) :: a(2*n)
        integer(kind=4) :: i

        if (dir == -1) then
          call fft66(a(1), a(2), n, n, n, -2)
!       do i = 1,2*n
!       a(i) = a(i) * sqrt(REAL(n,RKIND))
!       end do
        else
          call fft66(a(1), a(2), n, n, n, 2)
          do i = 1, 2*n
            a(i) = a(i)/real(n, RKIND)
          end do
        end if

      end subroutine s66_st1
