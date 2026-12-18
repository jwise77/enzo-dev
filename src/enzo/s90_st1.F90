#include "fortran.def"
      subroutine s90_st1(a, n, dir)

        use singleton, only: fftintk, fftkind, fftlogk, fftn

        implicit none
#include "fortran_types.def"

        integer(fftintk), intent(in) :: n, dir
        complex(fftkind), intent(inout) :: a(n)

        integer(fftintk) :: i
        integer(fftintk) :: sn(1)

        sn(1) = n

        if (dir == -1) then
          call fftn(a, sn, inv=.false._fftlogk)
          do i = 1, n
            a(i) = a(i)*sqrt(real(n, fftkind))
          end do
        else
          call fftn(a, sn, inv=.true._fftlogk)
          do i = 1, n
            a(i) = a(i)/sqrt(real(n, fftkind))
          end do
        end if

      end subroutine s90_st1
