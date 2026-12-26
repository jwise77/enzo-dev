#include "../enzo/fortran.def"
!=======================================================================
! Enforce Hermitian conjugate symmetry on a 3D half-complex packed FFT
! array so an inverse real-to-complex transform yields a real field.
!
! written by: Greg Bryan (January 1993); modified: Robert Harkness (Nov 2003)
!
! INPUTS:
!   array(in, jn, *) - 3D half-complex array (real/imag pairs along axis 1:
!                      indices 1,2 at kx=0 and nxz+1,nxz+2 at kx=nxz/2)
!   nxz, nyz, nzz    - active even grid dimensions inside array
!   in, jn           - declared leading dimensions (in >= nxz+2, jn >= nyz)
!
! OUTPUTS:
!   array(in, jn, *) - modified in place on serial host memory (corners
!                      made real; kx=0 and Nyquist planes conjugated)
!=======================================================================
      subroutine adjfft(array, nxz, nyz, nzz, in, jn)

        implicit NONE
#include "../enzo/fortran_types.def"

!     Arguments

        integer(kind=4) :: nxz, nyz, nzz, in, jn
        R_PREC :: array(in, jn, *)

!     Locals

        integer(kind=4) :: j, k

!-----------------------------------------------------------------------

!  1) adjust corners

        array(    2,       1,       1) = 0.0_RKIND
        array(nxz+2,       1,       1) = 0.0_RKIND
        array(    2, nyz/2+1,       1) = 0.0_RKIND
        array(    2,       1, nzz/2+1) = 0.0_RKIND
        array(nxz+2, nyz/2+1,       1) = 0.0_RKIND
        array(nxz+2,       1, nzz/2+1) = 0.0_RKIND
        array(    2, nyz/2+1, nzz/2+1) = 0.0_RKIND
        array(nxz+2, nyz/2+1, nzz/2+1) = 0.0_RKIND

!  2) adjust faces

        do j = 2, nyz/2
          array(    1, j,       1) =  array(    1, nyz+2-j,       1)
          array(    2, j,       1) = -array(    2, nyz+2-j,       1)
          array(nxz+1, j,       1) =  array(nxz+1, nyz+2-j,       1)
          array(nxz+2, j,       1) = -array(nxz+2, nyz+2-j,       1)
          array(    1, j, nzz/2+1) =  array(    1, nyz+2-j, nzz/2+1)
          array(    2, j, nzz/2+1) = -array(    2, nyz+2-j, nzz/2+1)
          array(nxz+1, j, nzz/2+1) =  array(nxz+1, nyz+2-j, nzz/2+1)
          array(nxz+2, j, nzz/2+1) = -array(nxz+2, nyz+2-j, nzz/2+1)
          do k = 2, nzz/2
            array(    1, j,       k) =  array(    1, nyz+2-j, nzz+2-k)
            array(    2, j,       k) = -array(    2, nyz+2-j, nzz+2-k)
            array(nxz+1, j,       k) =  array(nxz+1, nyz+2-j, nzz+2-k)
            array(nxz+2, j,       k) = -array(nxz+2, nyz+2-j, nzz+2-k)
            array(    1, j, nzz+2-k) =  array(    1, nyz+2-j,       k)
            array(    2, j, nzz+2-k) = -array(    2, nyz+2-j,       k)
            array(nxz+1, j, nzz+2-k) =  array(nxz+1, nyz+2-j,       k)
            array(nxz+2, j, nzz+2-k) = -array(nxz+2, nyz+2-j,       k)
          enddo
        enddo

!  3) adjust sides

        do k = 2, nzz/2
          array(    1,       1, k) =  array(    1,       1, nzz+2-k)
          array(    2,       1, k) = -array(    2,       1, nzz+2-k)
          array(nxz+1,       1, k) =  array(nxz+1,       1, nzz+2-k)
          array(nxz+2,       1, k) = -array(nxz+2,       1, nzz+2-k)
          array(    1, nyz/2+1, k) =  array(    1, nyz/2+1, nzz+2-k)
          array(    2, nyz/2+1, k) = -array(    2, nyz/2+1, nzz+2-k)
          array(nxz+1, nyz/2+1, k) =  array(nxz+1, nyz/2+1, nzz+2-k)
          array(nxz+2, nyz/2+1, k) = -array(nxz+2, nyz/2+1, nzz+2-k)
        enddo

        return
      end
