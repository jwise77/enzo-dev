#include "error.def"

      subroutine nr_3d(x, rank, n1, n2, n3, dir)

        use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: rank, n1, n2, n3, dir
        CMPLX_PREC, intent(inout), target :: x(n1, n2, n3)
        R_PREC, pointer :: xreal(:)

        integer(kind=4) :: n(3)
        R_PREC :: factor

!     write(*,*) 'NR_3D ',rank,n1,n2,n3,dir

        if (rank /= 3) then
          write (error_unit, *) "NR_3D rank != 3"
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = n2
        n(3) = n3

        factor = 1.0_RKIND/real(n1*n2*n3, RKIND)

        call c_f_pointer(c_loc(x), xreal, [2*n1*n2*n3])
        if (dir == -1) then
          call fourn(xreal, n, rank, dir)
        else
          call fourn(xreal, n, rank, dir)
          x = x*factor
        end if

      end subroutine nr_3d
