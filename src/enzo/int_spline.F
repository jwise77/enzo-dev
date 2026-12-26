#include "fortran.def"
#include "error.def"

c=======================================================================
c  SUBROUTINE INT_SPLINE (written by Greg Bryan, January 1998)
c
c  Purpose: Tensor-product 1D/2D/3D natural cubic spline prolongation
c    from coarse field source(sdim1..3) to refined dest(ddim1..3) starting
c    at destination index start1..3 with refinement factors refine1..3.
c    Uses temp1, temp2 for dimensional sweeps; expects 1 coarse ghost
c    cell per face around the prolonged region and serial CPU execution.
c=======================================================================
      subroutine int_spline(source, dest, ndim, sdim1, sdim2, sdim3,
     &                   ddim1, ddim2, ddim3, start1, start2, start3,
     &                   refine1, refine2, refine3, temp1, temp2)
        implicit NONE
#include "fortran_types.def"
c
        integer(kind=4) ijkn
        parameter (ijkn = MAX_ANY_SINGLE_DIRECTION)
c
c-----------------------------------------------------------------------
c
c  argument declarations
c
        integer(kind=4) ddim1, ddim2, ddim3, sdim1, sdim2, sdim3, ndim,
     &          start1, start2, start3, refine1, refine2, refine3
        R_PREC    source(sdim1, sdim2, sdim3), dest(ddim1, ddim2, ddim3),
     &          temp1(ddim1, ddim2/refine2+2),
     &          temp2(ddim1, ddim2, ddim3/refine3+2)
c
c  locals
c
        integer(kind=4) i, j, k, i1, j1, k1, i2, j2, k2
        R_PREC work1(ijkn), work2(ijkn), work3(ijkn), work4(ijkn)
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c
c     Precompute some things
c
        i1 = int(start1/refine1,4)
        i2 = int((start1+ddim1)/refine1,4)+1
        j1 = int(start2/refine2,4)
        j2 = int((start2+ddim2)/refine2,4)+1
        k1 = int(start3/refine3,4)
        k2 = int((start3+ddim3)/refine3,4)+1
c
        if ((i2-i1-1)*refine1 .ne. ddim1) then
          write(6,*) i2-i1-1, refine1, ddim1
          ERROR_MESSAGE
        endif
c
c     a) 1D
c
        if (ndim .eq. 1) then
          call spline_make(source(i1,1,1), i2-i1+1, work1, work4)
          call spline_eval(source(i1,1,1), i2-i1+1, work1,
     &                     refine1, dest(1,1,1))
        endif
c
c     b) 2D
c
        if (ndim .eq. 2) then
          do j=j1, j2
            call spline_make(source(i1,j,1), i2-i1+1, work1,work4)
            call spline_eval(source(i1,j,1), i2-i1+1, work1,
     &                       refine1, temp1(1,j-j1+1))
          enddo
c
          do i=1, ddim1
            do j=1, j2-j1+1
              work1(j) = temp1(i,j)
            enddo
            call spline_make(work1, j2-j1+1, work2, work4)
            call spline_eval(work1, j2-j1+1, work2, refine2,work3)
     &
            do j=1, ddim2
              dest(i,j,1) = work3(j)
            enddo
          enddo
        endif
c
c     c) 3D
c
        if (ndim .eq. 3) then
c
c        Loop over k-slices and generate splined slices
c
          do k=k1, k2
            do j=j1, j2
              call spline_make(source(i1,j,k), i2-i1+1, work1,
     &             work4)
              call spline_eval(source(i1,j,k), i2-i1+1, work1,
     &                          refine1, temp1(1,j-j1+1))
            enddo
c
            do i=1, ddim1
              do j=1, j2-j1+1
                work1(j) = temp1(i,j)
              enddo
              call spline_make(work1, j2-j1+1, work2, work4)
              call spline_eval(work1, j2-j1+1, work2, refine2,
     &             work3)
     &
              do j=1, ddim2
                temp2(i,j,k-k1+1) = work3(j)
              enddo
            enddo
          enddo
c
          do j=1, ddim2
            do i=1, ddim1
              do k=1, k2-k1+1
                work1(k) = temp2(i,j,k)
              enddo
              call spline_make(work1, k2-k1+1, work2, work4)
              call spline_eval(work1, k2-k1+1, work2, refine3,
     &             work3)
              do k=1, ddim3
                dest(i,j,k) = work3(k)
              enddo
            enddo
          enddo
c
        endif
c
        return
      end



c     Evaluate natural cubic spline on (n-2)*refine fine cell centers
c     (uniform step 1/refine, offset 0.5*step) using second derivatives
c     y2 computed by spline_make.
      subroutine spline_eval(y, n, y2, refine, result)
c
        implicit none
#include "fortran_types.def"
c
        integer(kind=4) i, j, n, refine
        R_PREC y(n), y2(n), result((n-2)*refine), a, b, step, x
c
        step = 1._RKIND/refine
        x = 1._RKIND - 0.5_RKIND*step
        do i=1, (n-2)*refine
          j = int(x,4) + 1
          a = REAL(j,RKIND) - x
          b = 1._RKIND - a
          result(i) = a*y(j) + b*y(j+1) + ((a**3 - a)*y2(j) +
     &                (b**3-b)*y2(j+1))/6._RKIND
          x = x + step
c         write(7,1000) i,a*y(j) + b*y(j+1),
c     &        result(i),y(j),y(j+1),y2(j),y2(j+1)
        enddo
c 1000 format(i5,1p,10(1x,e12.3))
c
        return
      end



c     Compute natural cubic spline second derivatives y2 (zero second
c     derivative at endpoints 1 and n) via tridiagonal Thomas sweep,
c     assuming uniform coarse spacing dx = 1; work is scratch of size n.
      subroutine spline_make(y, n, y2, work)

        implicit none
#include "fortran_types.def"

        integer(kind=4) i, n
        R_PREC y(n), y2(n), work(n), p

        y2(1) = 0._RKIND
        work(1) = 0._RKIND
c
        do i=2, n-1
          p = 1._RKIND/(0.5_RKIND*y2(i-1) + 2._RKIND)
          y2(i) = -0.5_RKIND*p
          work(i) = (3._RKIND*((y(i+1)-y(i)) - (y(i)-y(i-1))) -
     &               0.5_RKIND*work(i-1))*p
        enddo
c
        y2(n) = 0._RKIND
c
c     back substitution
c
        do i=n-1, 1, -1
          y2(i) = y2(i) * y2(i+1) + work(i)
        enddo
c
        return
      end
