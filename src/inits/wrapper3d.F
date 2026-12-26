#include "../enzo/fortran.def"
#include "../enzo/error.def"

! Purpose: Compute an in-place 3D complex FFT using cache-friendly stride-1 1D transforms
!   interleaved with cyclic `rotate3d` axis permutations across all three dimensions.
!   (Original author: Robert Harkness, November 2003.)
! Inputs/Outputs: `x(n1,n2,n3)` (inout complex grid), `rank` (must be 3), `n1`/`n2`/`n3`
!   (grid extents), `dir` (transform direction sign), `method` (external 1D FFT).
! Preconditions: Serial CPU routine; allocates at most one rotated scratch array (`y` or `z`)
!   at a time and aborts via ERROR_MESSAGE if `rank /= 3`.
      subroutine wrapper3d(x, rank, n1, n2, n3, dir, method)

        implicit none
#include "../enzo/fortran_types.def"

!     Arguments

        integer(kind=4) :: rank, n1, n2, n3, dir
        CMPLX_PREC :: x(n1,n2,n3)
        external :: method

!     Locals

        CMPLX_PREC, allocatable :: y(:,:,:), z(:,:,:)
        integer(kind=4) :: n(3)
        integer(kind=4) :: i,j,k

        if( rank /= 3 ) then
          write(0,*) '3D wrapper rank != 3'
          ERROR_MESSAGE
        end if

!     Pass 1: stride-1 1D FFTs along axis 1 of `x(n1,n2,n3)`
        n(1) = n1
        n(2) = 1
        n(3) = 1

        do k=1,n3
          do j=1,n2
            call fftwrap3d( x(1,j,k), n, dir, method )
          end do
        end do

!     Pass 2: permute (n1,n2,n3) -> (n2,n3,n1) so axis 2 is stride-1
        allocate( y(n2,n3,n1) )

        call rotate3d(x,n1,n2,n3,y)

        n(1) = n2
        do i=1,n1
          do k=1,n3
            call fftwrap3d( y(1,k,i), n, dir, method )
          end do
        end do

!     Pass 3: permute (n2,n3,n1) -> (n3,n1,n2) for axis-3 FFTs, then restore layout
        allocate( z(n3,n1,n2) )

        call rotate3d(y,n2,n3,n1,z)

        deallocate( y)

        n(1) = n3
        do j=1,n2
          do i=1,n1
            call fftwrap3d( z(1,i,j), n, dir, method )
          end do
        end do

        call rotate3d(z,n3,n1,n2,x)

        deallocate( z )

        return

      end


! Purpose: Forward stride-1 1D slice `a` of length `n(1)` and direction `dir` to `method`,
!   dropping unused 2nd/3rd extents from `n(3)`.
      subroutine fftwrap3d( a, n, dir, method )

        implicit none
#include "../enzo/fortran_types.def"

        CMPLX_PREC :: a(*)
        integer(kind=4) :: n(3)
        integer(kind=4) :: dir
        external :: method

        call method(a, n(1), dir)

        return

      end
