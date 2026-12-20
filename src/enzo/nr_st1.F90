      subroutine nr_st1(x, n1, idir)

        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: n1, idir
        CMPLX_PREC, intent(inout) :: x(n1)

        integer(kind=4) :: n(3)
        R_PREC :: factor

        factor = 1.0_RKIND/real(n1, RKIND)

        n(1) = n1
        n(2) = 1
        n(3) = 1

        call fourn(x, n, 1, idir)

        if (idir == 1) then
          x = x*factor
        end if

      end subroutine nr_st1
