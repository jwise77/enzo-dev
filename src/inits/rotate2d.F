#include "../enzo/fortran.def"
!-----------------------------------------------------------------------
!  Out-of-place cache-blocked 2D complex transpose y(j, i) = x(i, j)
!  permuting x(n1, n2) to y(n2, n1) so 1D FFT passes run at unit stride.
!  Uses square tile target bs = 64; pure local array kernel.
!-----------------------------------------------------------------------
      subroutine rotate2d(x,n1,n2,y)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) n1,n2
        CMPLX_PREC x(n1,n2), y(n2,n1)

        integer(kind=4) i,j
        integer(kind=4) ii,jj
        integer(kind=4) ib,jb
        integer(kind=4) bs

        bs = 64
        ib = n1/max(n1/bs,1)
        jb = n2/max(n2/bs,1)

!     do i=1,n1
!     do j=1,n2
!     y(j,i) = x(i,j)
!     end do
!     end do

!     go to 666

        do ii=1,n1,ib
          do jj=1,n2,jb

            do i=ii,min(ii+ib-1,n1)
              do j=jj,min(jj+jb-1,n2)
                y(j,i) = x(i,j)
              end do
            end do

          end do
        end do


        return
      end
