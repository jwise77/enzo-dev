#include "error.def"

      subroutine nr_1d(x, rank, n1, n2, n3, dir)

        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: rank, n1, n2, n3, dir
        CMPLX_PREC, intent(inout) :: x(n1)

        integer(kind=4) :: n(3)
        R_PREC :: factor

!     write(*,*) 'NR_1D ',rank,n1,n2,n3,dir

        if (rank /= 1) then
          write (error_unit, *) "NR_1D rank != 1"
          ERROR_MESSAGE
        end if

        if (n2 /= 1) then
          write (error_unit, *) "NR_1D dim2 > 1"
          ERROR_MESSAGE
        end if

        if (n3 /= 1) then
          write (error_unit, *) "NR_1D dim3 > 1"
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = n2
        n(3) = n3

        factor = 1.0_RKIND/real(n1, RKIND)

        if (dir == -1) then
          call fourn(x, n, rank, dir)
        else
          call fourn(x, n, rank, dir)
          x = x*factor
        end if

      end subroutine nr_1d
