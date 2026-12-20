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
