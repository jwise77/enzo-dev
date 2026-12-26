!     1D stride-1 complex-to-complex power-of-2 FFT adapter calling Numerical
!     Recipes fourn. Aliases x(n1) (CMPLX_PREC) as 2*n1 R_PREC values via
!     c_loc, passes dir = idir, and scales x by 1/n1 when idir == 1.
      subroutine nr_st1(x, n1, idir)

        use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: n1, idir
        CMPLX_PREC, target :: x(n1)
        R_PREC, pointer :: xreal(:)

        integer(kind=4) :: n(3)
        R_PREC :: factor

        factor = 1.0_RKIND/REAL(n1,RKIND)

        n(1) = n1
        n(2) = 1
        n(3) = 1

        call c_f_pointer(c_loc(x), xreal, (/2*n1/))
        call fourn(xreal, n, 1, idir)

        if( idir == 1 ) then
          x = x * factor
        end if

        return
      end
