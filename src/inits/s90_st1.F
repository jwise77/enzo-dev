#include "../enzo/fortran.def"
!-----------------------------------------------------------------------
!  1D complex FFT driver wrapping singleton::fftn on complex array a(n)
!  of length n. dir == -1 computes forward FFT (inv=.false.) scaled by
!  sqrt(n); any other dir computes inverse FFT (inv=.true.) scaled by
!  1/sqrt(n) for symmetric unitary normalization. Pure local kernel.
!-----------------------------------------------------------------------
      subroutine s90_st1( a, n, dir )

        use singleton, only: fftintk, fftkind, fftlogk, fftn

        implicit none
#include "../enzo/fortran_types.def"

        INTEGER(fftintk) :: n, dir
        COMPLEX(fftkind) :: a(n)

        INTEGER(fftintk) :: i
        INTEGER(fftintk) :: sn(1)

        sn(1) = n

        if( dir == -1 ) then
          call fftn(a, sn, inv=.false._fftlogk )
          do i = 1,n
            a(i) = a(i) * sqrt(REAL(n,fftkind))
          end do
        else
          call fftn(a, sn, inv=.true._fftlogk )
          do i = 1,n
            a(i) = a(i) / sqrt(REAL(n,fftkind))
          end do
        end if

        return
      end
