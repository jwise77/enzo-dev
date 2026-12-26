#include "fortran.def"
! Stride-1 1D complex FFT callback wrapping singleton::fftn (Fortran 90 Singleton
! mixed-radix kernel) for Enzo's wrapper*d routines. `a(n)` is transformed in place
! at precision fftkind. Because singleton::fftn applies unitary 1/sqrt(n) scaling,
! `dir == -1` (inv=.false.) multiplies by sqrt(n) for an unnormalized forward DFT,
! while any other `dir` (inv=.true.) divides by sqrt(n) for net 1/n inverse scaling,
! matching s66_st1. Stateless and thread-safe across disjoint OpenMP pencils.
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
