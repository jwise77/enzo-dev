#include "../enzo/error.def"
!     2D complex-to-complex power-of-2 FFT wrapper around Numerical Recipes
!     fourn. Aliases x(n1,n2) (CMPLX_PREC) as 2*n1*n2 R_PREC values via c_loc;
!     requires rank == 2 and n3 == 1. Leaves x unscaled when dir == -1 and
!     normalizes x by 1/(n1*n2) otherwise.
      subroutine nr_2d(x, rank, n1, n2, n3, dir)

        use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, dir
        CMPLX_PREC, target :: x(n1,n2)
        R_PREC, pointer :: xreal(:)

        integer(kind=4) :: n(3)
        R_PREC :: factor

!     write(*,*) 'NR_2D ',rank,n1,n2,n3,dir

        if( rank /= 2 ) then
          write(0,*) 'NR_2D rank != 2'
          ERROR_MESSAGE
        end if

        if( n3 /= 1 ) then
          write(0,*) 'NR_2D dim3 > 1'
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = n2
        n(3) = n3

        factor = 1._RKIND/REAL(n1*n2,RKIND)

        call c_f_pointer(c_loc(x), xreal, (/2*n1*n2/))
        if( dir == -1 ) then
          call fourn(xreal, n, rank, dir)
        else
          call fourn(xreal, n, rank, dir)
          x = x * factor
        end if

        return
      end
