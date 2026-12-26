#include "../enzo/fortran.def"
!-----------------------------------------------------------------------
!  Out-of-place cache-blocked 3D cyclic axis permutation
!  y(j, k, i) = x(i, j, k) mapping x(n1, n2, n3) to y(n2, n3, n1) so
!  wrapper3d executes consecutive 1D FFTs at unit stride.
!  Written by: Robert Harkness (November, 2003); pure local kernel.
!-----------------------------------------------------------------------
      subroutine rotate3d(x,n1,n2,n3,y)

        implicit none
#include "../enzo/fortran_types.def"

!     Arguments

        integer(kind=4) n1,n2,n3
        CMPLX_PREC x(n1,n2,n3), y(n2,n3,n1)

!     Locals

        integer(kind=4) i,j,k
        integer(kind=4) ii,jj,kk
        integer(kind=4) ib,jb,kb
        integer(kind=4) bs

!     Blocksize

        bs = 64

        ib=n1/max(n1/bs,1)
        jb=n2/max(n2/bs,1)
        kb=n3/max(n3/bs,1)

!     do i=1,n1
!     do k=1,n3
!     do j=1,n2
!     y(j,k,i) = x(i,j,k)
!     end do
!     end do
!     end do
!     go to 666

        do ii=1,n1,ib
          do kk=1,n3,kb
            do jj=1,n2,jb

              do i=ii,min(ii+ib-1,n1)
                do k=kk,min(kk+kb-1,n3)
                  do j=jj,min(jj+jb-1,n2)
                    y(j,k,i) = x(i,j,k)
                  end do
                end do
              end do

            end do
          end do
        end do


        return
      end
