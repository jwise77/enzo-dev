#include "fortran.def"
c=======================================================================
c  Project an integer(kind=4) 2D/3D field(i1,i2,i3) onto 1D line(iline)
c  along axis pdim (0, 1, or 2; rank unused, kept for ABI) by zeroing
c  line and accumulating sums across all cells (Greg Bryan, Oct 1995).
c  Serial; compiler loop-unswitching optimizes per-axis accumulation.
c-----------------------------------------------------------------------
c
      subroutine project(rank, i1, i2, i3, iline, pdim, field, line)
c
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) i1, i2, i3, iline, pdim, rank
        integer(kind=4) field(i1, i2, i3), line(iline)
c
c  locals
c
        integer(kind=4) i, j, k
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c
c     Clear line
c
        do i = 1, iline
          line(i) = 0
        enddo
c
c     Do projection
c
        do k = 1, i3
          do j = 1, i2
            do i = 1, i1
              if (pdim .eq. 0) line(i) = line(i) + field(i, j, k)
              if (pdim .eq. 1) line(j) = line(j) + field(i, j, k)
              if (pdim .eq. 2) line(k) = line(k) + field(i, j, k)
            enddo
          enddo
        enddo
c
        return
      end
