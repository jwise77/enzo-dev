#include "fortran.def"
c=======================================================================
c//////////////////////  SUBROUTINE CIC_INTERP  \\\\\\\\\\\\\\\\\\\\\\\\
c
      subroutine cic_interp(posx, posy, posz, ndim, npositions,
     &                      sumfield, field, leftedge,
     &                      dim1, dim2, dim3, cellsize)
c
c  PERFORMS 1/2/3D CLOUD-IN-CELL INTERPOLATION FROM FIELD TO SUMFIELD
c
c  written by: Greg Bryan
c  date:       January, 1998
c  modified1:
c
c  PURPOSE: This routine performs a three-dimension, second-order
c           interpolation from field to sumfield (without clearing sumfield
c           first) at the positions specified.
c
c  INPUTS:
c     ndim       - dimensionality
c     cellsize   - the cell size of field
c     dim1,2,3   - real dimensions of field
c     field      - field to interpolate from
c     leftedge   - the left edge(s) of field
c     npositions - number of particles
c     posx,y,z   - particle positions
c     sumfield   - 1D field (length npositions) to interpolate into
c
c  OUTPUT ARGUMENTS:
c     sumfield   - 1D field (length npositions) to interpolate into
c
c  EXTERNALS:
c
c  LOCALS:
c
c-----------------------------------------------------------------------
c
        implicit NONE
#include "fortran_types.def"
c
c-----------------------------------------------------------------------
c
c  argument declarations
c
        INTG_PREC dim1, dim2, dim3, npositions, ndim
        P_PREC posx(npositions), posy(npositions), posz(npositions),
     &          leftedge(3), cellsize
        R_PREC    sumfield(npositions), field(dim1, dim2, dim3)
c
c  locals
c
        INTG_PREC i1, j1, k1, n, nthreads
!$      INTG_PREC enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC    dx, dy, dz
        P_PREC    xpos, ypos, zpos
        P_PREC half, edge1, edge2, edge3, fact
c
c  constants (half is slightly more than 1/2 to make sure rounding is
c             performed in the correct direction)
c
        parameter (half = 0.5001_PKIND)
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\///////////////////////////////
c=======================================================================
c
        fact = 1._PKIND/cellsize
        edge1 = REAL(dim1,PKIND) - half
        edge2 = REAL(dim2,PKIND) - half
        edge3 = REAL(dim3,PKIND) - half
c
c     1D
c
        if (ndim .eq. 1) then
c
          do n=1, npositions
c
c           Compute the position of the central cell
c
            xpos = min(max((posx(n) - leftedge(1))*fact, half), edge1)
c
c           Convert this into an INTG_PREC index
c
            i1 = min(max(int(xpos + 0.5_PKIND, IKIND), 1_IKIND),
     &               max(1_IKIND, dim1 - 1_IKIND))
c
c           Compute the weights
c
            dx = max(0._RKIND,
     &           min(REAL(REAL(i1,PKIND) + 0.5_PKIND - xpos, RKIND),
     &               1._RKIND))
c
c           Interpolate from field into sumfield
c
            sumfield(n) = sumfield(n) +
     &              field(i1  ,1,1)*     dx  +
     &              field(i1+1,1,1)*(1._RKIND-dx)
c
          enddo
c
        endif
c
c     2D
c
        if (ndim .eq. 2) then
c
          do n=1, npositions
c
c           Compute the position of the central cell
c
            xpos = min(max((posx(n) - leftedge(1))*fact, half), edge1)
            ypos = min(max((posy(n) - leftedge(2))*fact, half), edge2)
c
c           Convert this into an INTG_PREC index
c
            i1 = min(max(int(xpos + 0.5_PKIND, IKIND), 1_IKIND),
     &               max(1_IKIND, dim1 - 1_IKIND))
            j1 = min(max(int(ypos + 0.5_PKIND, IKIND), 1_IKIND),
     &               max(1_IKIND, dim2 - 1_IKIND))
c
c           Compute the weights
c
            dx = max(0._RKIND,
     &           min(REAL(REAL(i1,PKIND) + 0.5_PKIND - xpos, RKIND),
     &               1._RKIND))
            dy = max(0._RKIND,
     &           min(REAL(REAL(j1,PKIND) + 0.5_PKIND - ypos, RKIND),
     &               1._RKIND))
c
c           Interpolate from field into sumfield
c
            sumfield(n) = sumfield(n) +
     &              field(i1  ,j1  ,1)*      dx *      dy  +
     &              field(i1+1,j1  ,1)*(1._RKIND-dx)*      dy  +
     &              field(i1  ,j1+1,1)*      dx *(1._RKIND-dy) +
     &              field(i1+1,j1+1,1)*(1._RKIND-dx)*(1._RKIND-dy)
c
          enddo
c
        endif
c
c     3D
c
        if (ndim .eq. 3) then
c
          nthreads = 1_IKIND
          if (npositions .ge. 4096_IKIND) then
!$          nthreads = enzo_omp_inner_threads()
          endif
!$omp parallel do if (nthreads .gt. 1_IKIND) num_threads(nthreads)
!$omp& default(shared) private(n, xpos, ypos, zpos, i1, j1, k1,
!$omp& dx, dy, dz) schedule(static)
          do n=1, npositions
c
c           Compute the position of the central cell
c
            xpos = min(max((posx(n) - leftedge(1))*fact, half), edge1)
            ypos = min(max((posy(n) - leftedge(2))*fact, half), edge2)
            zpos = min(max((posz(n) - leftedge(3))*fact, half), edge3)
c
c           Convert this into an INTG_PREC index
c
            i1 = min(max(int(xpos + 0.5_PKIND, IKIND), 1_IKIND),
     &               max(1_IKIND, dim1 - 1_IKIND))
            j1 = min(max(int(ypos + 0.5_PKIND, IKIND), 1_IKIND),
     &               max(1_IKIND, dim2 - 1_IKIND))
            k1 = min(max(int(zpos + 0.5_PKIND, IKIND), 1_IKIND),
     &               max(1_IKIND, dim3 - 1_IKIND))
c
c           Compute the weights
c
            dx = max(0._RKIND,
     &           min(REAL(REAL(i1,PKIND) + 0.5_PKIND - xpos, RKIND),
     &               1._RKIND))
            dy = max(0._RKIND,
     &           min(REAL(REAL(j1,PKIND) + 0.5_PKIND - ypos, RKIND),
     &               1._RKIND))
            dz = max(0._RKIND,
     &           min(REAL(REAL(k1,PKIND) + 0.5_PKIND - zpos, RKIND),
     &               1._RKIND))
c
c           Interpolate from field into sumfield
c

            sumfield(n) = sumfield(n) +
     &           field(i1  ,j1  ,k1  )
     &              *      dx *      dy *      dz +
     &           field(i1+1,j1  ,k1  )
     &              *(1._RKIND-dx)*      dy *      dz +
     &           field(i1  ,j1+1,k1  )
     &              *      dx *(1._RKIND-dy)*      dz +
     &           field(i1+1,j1+1,k1  )
     &              *(1._RKIND-dx)*(1._RKIND-dy)*      dz +
     &           field(i1  ,j1  ,k1+1)
     &              *      dx *      dy *(1._RKIND-dz)+
     &           field(i1+1,j1  ,k1+1)
     &              *(1._RKIND-dx)*      dy *(1._RKIND-dz)+
     &           field(i1  ,j1+1,k1+1)
     &              *      dx *(1._RKIND-dy)*(1._RKIND-dz)+
     &           field(i1+1,j1+1,k1+1)
     &              *(1._RKIND-dx)*(1._RKIND-dy)*(1._RKIND-dz)
c

          enddo
c
        endif
c

        return
      end
