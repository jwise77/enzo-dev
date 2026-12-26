#include "fortran.def"
#include "error.def"

c=======================================================================
c///////////////////////////  SUBROUTINE REMAP  \\\\\\\\\\\\\\\\\\\\\\\\
c
c  PURPOSE:
c     Remaps conserved density, total specific energy, momenta, and
c     optional dual-energy internal energy (idual = 1) from the deformed
c     Lagrangian mesh `dxnslice` back onto the Eulerian mesh `dx` along
c     a 1D PPM sweep using interface fluxes computed by `intrmp`.
c
c  INPUTS / OUTPUTS (code units, 2D slice dimensions idim x jdim):
c     dslice, eslice, geslice  - density, total & dual internal energy
c     uslice, vslice, wslice   - sweep-aligned 1-, 2-, 3-velocities
c     dxnslice, dx             - Lagrangian and Eulerian zone widths
c     i1..i2, j1..j2           - active 1-based slice index bounds
c     idual                    - dual-energy formalism flag (1 = active)
c     df, ef, uf, vf, wf, gef  - conserved remap fluxes from `intrmp`
c
c  RESIDENCY & INVARIANTS:
c     Pure slicewise Fortran kernel with no MPI or OpenMP calls. Uses
c     local 1D scratch arrays sized to MAX_ANY_SINGLE_DIRECTION, aborts
c     via ERROR_MESSAGE if updated mass `dmnu <= 0`, and floors
c     `geslice` at 0.5 * geslice when `idual = 1`.
c-----------------------------------------------------------------------
c
      subroutine remap(
     &          dslice, eslice, uslice, vslice, wslice,
     &          geslice, dxnslice, dx,
     &          idim, jdim, i1, i2, j1, j2, idual,
     &          df, ef, uf, vf, wf, gef
     &                )
c
        implicit NONE
#include "fortran_types.def"
c
        integer(kind=4) ijkn
        parameter (ijkn=MAX_ANY_SINGLE_DIRECTION)
c
c-----------------------------------------------------------------------
c
c  argument declarations
c
        integer(kind=4) i1, i2, idim, idual, j1, j2, jdim
        R_PREC  dslice(idim,jdim),      dx(idim     ),  eslice(idim,jdim),
     &          uslice(idim,jdim),  vslice(idim,jdim),  wslice(idim,jdim),
     &          dxnslice(idim,jdim), geslice(idim,jdim)
        R_PREC  df(idim,jdim),      ef(idim,jdim),      uf(idim,jdim),
     &          vf(idim,jdim),      wf(idim,jdim),     gef(idim,jdim)
c
c  local declarations
c
        integer(kind=4) i, j
        R_PREC    dm(ijkn), dmnu(ijkn)
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\////////////////////////////////
c=======================================================================
c
c  Update zones, based on fluxes in/out of cell
c
        do j=j1, j2
c
          do i=i1, i2
            dm(i)       = dslice(i,j)*dxnslice(i,j)
            dmnu(i)     = dm(i) - (df(i+1,j)-df(i,j))
            if (dmnu(i) .le. 0._RKIND) then
              write(6,*) 'remap',i,j,i2,dslice(i,j),dxnslice(i,j)
              write(6,*) df(i+1,j),df(i,j)
              write(6,*) dslice(i-1,j),dslice(i,j),dslice(i+1,j)
              write(6,*) uslice(i-1,j),uslice(i,j),uslice(i+1,j)
              ERROR_MESSAGE
            endif
            dslice(i,j) = dmnu(i)/dx(i)
            eslice(i,j) = (dm(i)*eslice(i,j) - (ef(i+1,j)-ef(i,j)))/
     &                    dmnu(i)
            uslice(i,j) = (dm(i)*uslice(i,j) - (uf(i+1,j)-uf(i,j)))/
     &                    dmnu(i)
            vslice(i,j) = (dm(i)*vslice(i,j) - (vf(i+1,j)-vf(i,j)))/
     &                    dmnu(i)
            wslice(i,j) = (dm(i)*wslice(i,j) - (wf(i+1,j)-wf(i,j)))/
     &                    dmnu(i)
          enddo
c
          if (idual .eq. 1) then
            do i=i1, i2
              if (geslice(i,j) .le. 0._RKIND) write(6,*) 'remap_a',i
              geslice(i,j) = max(0.5_RKIND*geslice(i,j),
     &                        (dm(i)*geslice(i,j) -
     &                        (gef(i+1,j)-gef(i,j)))/ dmnu(i) )
              if (geslice(i,j) .le. 0._RKIND) write(6,*) 'remap_b',i
            enddo
          endif
c
        enddo
c
        return
      end
