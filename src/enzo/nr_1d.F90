#include "error.def"

! Compute an in-place 1D complex FFT of x(n1) via Numerical Recipes fourn,
! aliasing complex target x as interleaved R_PREC array xreal(2*n1).
! Validates rank == 1 and n2 == n3 == 1; dir == -1 is unnormalized forward,
! while inverse transforms (dir /= -1) are normalized by 1/n1. Serial.
      subroutine nr_1d(x, rank, n1, n2, n3, dir)

        use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
#include "fortran_types.def"

        integer(kind=4), intent(in) :: rank, n1, n2, n3, dir
        CMPLX_PREC, intent(inout), target :: x(n1)
        R_PREC, pointer :: xreal(:)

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

        call c_f_pointer(c_loc(x), xreal, [2*n1])
        if (dir == -1) then
          call fourn(xreal, n, rank, dir)
        else
          call fourn(xreal, n, rank, dir)
          x = x*factor
        end if

      end subroutine nr_1d
