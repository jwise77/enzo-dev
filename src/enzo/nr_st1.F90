! Compute a 1D stride-1 complex FFT of x(n1) in-place via Numerical Recipes
! fourn, aliasing x as interleaved R_PREC array xreal(2*n1). Normalizes by
! 1/n1 when idir == 1 (inverse); idir == -1 is unnormalized forward. Serial.
      subroutine nr_st1(x, n1, idir)

        use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout), target :: x(n1)
        R_PREC, pointer :: xreal(:)

        integer(kind=4) :: n(3)
        R_PREC :: factor

        factor = 1.0_RKIND/real(n1, RKIND)

        n(1) = n1
        n(2) = 1
        n(3) = 1

        call c_f_pointer(c_loc(x), xreal, [2*n1])
        call fourn(xreal, n, 1, idir)

        if (idir == 1) then
          x = x*factor
        end if

      end subroutine nr_st1
