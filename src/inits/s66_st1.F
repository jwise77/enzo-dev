!-----------------------------------------------------------------------
!  1D complex FFT driver wrapping Singleton's fft66 on interleaved
!  real/imaginary array a(2*n) of length n complex elements (isn = +/-2).
!  dir == -1 computes unnormalized forward FFT; else inverse scaled 1/n.
!-----------------------------------------------------------------------
      subroutine s66_st1( a, n, dir )

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: n, dir
        R_PREC :: a(2*n)
        integer(kind=4) :: i

        if( dir == -1 ) then
          call fft66(a(1),a(2),n,n,n,-2)
!       do i = 1,2*n
!       a(i) = a(i) * sqrt(REAL(n,RKIND))
!       end do
        else
          call fft66(a(1),a(2),n,n,n,2)
          do i = 1,2*n
            a(i) = a(i) / REAL(n,RKIND)
          end do
        end if

        return
      end
