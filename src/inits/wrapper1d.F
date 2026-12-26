#include "../enzo/fortran.def"
#include "../enzo/error.def"

! Purpose: Validate 1D grid dimensions and invoke stride-1 1D FFT kernel `method` on `x`.
! Inputs/Outputs: `x(n1)` (inout complex buffer), `rank` (must be 1), `n1`/`n2`/`n3`
!   (with `n2=n3=1` enforced), `dir` (transform direction sign), `method` (external 1D FFT).
! Preconditions: Serial CPU routine; aborts via ERROR_MESSAGE on rank or extent mismatch.
      subroutine wrapper1d(x, rank, n1, n2, n3, dir, method)

        implicit none
#include "../enzo/fortran_types.def"

        integer(kind=4) :: rank, n1, n2, n3, dir
        CMPLX_PREC :: x(n1)
        external :: method

        integer(kind=4) :: n(3)

        if( rank /= 1 ) then
          write(0,*) '1D wrapper rank != 1'
          ERROR_MESSAGE
        end if

        if( n2 /= 1 ) then
          write(0,*) '1D wrapper dim2 > 1'
          ERROR_MESSAGE
        end if

        if( n3 /= 1 ) then
          write(0,*) '1D wrapper dim3 > 1'
          ERROR_MESSAGE
        end if

        n(1) = n1
        n(2) = 1
        n(3) = 1

        call fftwrap1d( x(1), n, dir, method )

        return

      end


! Purpose: Forward stride-1 1D array `a` of length `n(1)` and direction `dir` to `method`,
!   dropping unused 2nd/3rd extents from `n(3)`.
      subroutine fftwrap1d( a, n, dir, method )

        implicit none
#include "../enzo/fortran_types.def"

        CMPLX_PREC :: a(*)
        integer(kind=4) :: n(3)
        integer(kind=4) :: dir
        external :: method

        call method(a, n(1), dir)

        return

      end
