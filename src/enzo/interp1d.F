#include "error.def"
c=======================================================================
c  PERFORMS A 1D LINEAR, MONOTONIC, CONSERVATIVE INTERPOLATION
c
c     written by: Greg Bryan (August, 1995)
c
c  PURPOSE: Interpolates coarse field parent onto refined grid using a
c     slope-limited linear scheme that is monotonic and conservative
c     (code field units). Restriction: [start1, end1] must align with
c     whole parent-grid cells. Runs on host.
c
c  INPUTS:
c     parent   - coarse parent field array(dim1)
c     work     - corner-average scratch array(wdim1)
c     start1   - 1-based starting index in units of refined grid
c     end1     - 1-based ending index in units of refined grid
c     refine1  - integer(kind=4) refinement factor (<= MAX_REFINE = 32)
c     gdim1    - declared dimension of output grid
c     gstart1  - 1-based starting offset of refined region in grid
c
c  OUTPUTS:
c     grid     - refined grid array(gdim1)
c=======================================================================
      subroutine interp1d(parent, work, dim1,
     &                    start1, end1, refine1, grid,
     &                    gdim1, gstart1, wdim1)
c-----------------------------------------------------------------------
        implicit NONE
#include "fortran_types.def"
c
        integer(kind=4) MAX_REFINE
        parameter (MAX_REFINE = 32)
c
c-----------------------------------------------------------------------
c
c  arguments
c
        integer(kind=4) dim1, start1, end1, refine1, gdim1, gstart1, wdim1
        R_PREC    parent(dim1), grid(gdim1), work(wdim1)
c
c  locals
c
        integer(kind=4) i, i1, pstart1, pdim1
        R_PREC    delf0, fbar, fx, one
        parameter (one=1._RKIND)
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////////
c=======================================================================
c
c     Error check
c
        if (refine1 .gt. MAX_REFINE) then
          write (6,*) "interp1d: Error: refine1 > MAX_REFINE"
          ERROR_MESSAGE
        endif
c
c     Set work dimensions (number of coarse cell in refinedment in each dim)
c
        pdim1 = (end1-start1+1)/refine1
c
c     Set parent start indexes (note: zero-based)
c
        pstart1 = (start1-1)/refine1
c
c     Interpolate values from cell centers to cell corners
c
        do i = 1, pdim1+1
          work(i) = 0.5_RKIND*(
     &            parent(pstart1+i-1) +
     &            parent(pstart1+i  )
     &                  )
        enddo
c
c     Loop over coarse cells and compute the interpolation coefficients.
c
        do i = 1, pdim1
c
c        Store the average value of this cell in fbar for easy reference
c
          fbar  = parent(pstart1+i)
c
c        Compute the minimum delta f across the cell
c
          delf0 =     min(abs(fbar - work(i  )),
     &                    abs(fbar - work(i+1)) )*
     &             sign(one, (fbar - work(i  )))
          if ((work(i+1) - fbar) * (fbar - work(i)) .lt. 0.0)
     &         delf0=0.0
c
c        Now, find the the interpolation coefficients.
c
          fx = 2._RKIND*delf0
c
c        And interpolate to the subgrid.
c
          do i1 = 0, refine1-1
            grid(gstart1+(i-1)*refine1+i1) = (fbar +
     &            (REAL(i1)+0.5_RKIND -
     &             0.5_RKIND*REAL(refine1)) /
     &             REAL(refine1)*fx)
          enddo
c
        enddo
c
        return
      end
