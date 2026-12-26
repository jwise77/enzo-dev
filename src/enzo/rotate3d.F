#include "fortran.def"
c=======================================================================
c  PURPOSE: Out-of-place cache-blocked 3D cyclic transpose
c           y(j,k,i)=x(i,j,k) so wrapper3d FFT passes run stride-1.
c  INPUTS:  x(n1,n2,n3) complex input; n1, n2, n3 (integer*4) extents.
c  OUTPUTS: y(n2,n3,n1) permuted complex array.
c  THREADING: OpenMP collapse(2) static tile loop (bs=64); no MPI.
c-----------------------------------------------------------------------
      subroutine rotate3d(x,n1,n2,n3,y)

        implicit none
#include "fortran_types.def"

        integer(kind=4) n1,n2,n3
        CMPLX_PREC x(n1,n2,n3), y(n2,n3,n1)

        integer(kind=4) i,j,k
        integer(kind=4) ii,jj,kk
        integer(kind=4) ib,jb,kb
        integer(kind=4) bs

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

!$omp parallel
!$omp do collapse(2) private(i,j,k,ii,jj,kk) schedule(static)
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
!$omp end do
!$omp end parallel


        return
      end
