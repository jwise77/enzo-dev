#include "fortran.def"
#include "error.def"
c=======================================================================
c  SUBROUTINE INTPOS (written by John Wise, July 2010)
c
c  Purpose: Enforces positive pressure in piecewise-linear primitive
c    reconstruction (Waagan 2009, JCP, 228, 8609, W-reconstruction Eq.
c    3.14) across active pencil cells [i1-1, i2+1]. Clamps density slope
c    drho <= 0.5*dslice, velocity slope du <= 2*dxdt2/(gamma+1), and
c    pressure slope dp <= pslice/(gamma+1), updating interface states
c    dla/dra/dl0/dr0, ula/ura/ul0/ur0, and pla/pra/pl0/pr0 in place.
c    Serial 1D pencil CPU routine; emits WARNING_MESSAGE on limiting.
c=======================================================================
      subroutine intpos(dslice, uslice, pslice, idim, i1, i2,
     $     dxdt2, gamma,
     $     drho, rhol, rhor, dla, dra, dl0, dr0,
     $     du, ul, ur, ula, ura, ul0, ur0,
     $     dp, pl, pr, pla, pra, pl0, pr0)
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) idim, i1, i2, iflatten, isteep
        R_PREC gamma
        R_PREC dslice(idim), uslice(idim), pslice(idim), dxdt2(idim),
     $       drho(idim), rhol(idim), rhor(idim), dla(idim), dra(idim),
     $       dl0(idim), dr0(idim),
     $       du(idim), ul(idim), ur(idim), ula(idim), ura(idim),
     $       ul0(idim), ur0(idim),
     $       dp(idim), pl(idim), pr(idim), pla(idim), pra(idim),
     $       pl0(idim), pr0(idim)

c
c  local declarations (arrays passed as temps)
c
        integer(kind=4) i
        R_PREC limit, gamma1i
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\/////////////////////////////////////
c=======================================================================
c
c     Limit density slope drho <= 0.5*dslice and recompute L/R states.
        do i = i1-1, i2+1
          if (drho(i) .gt. 0.5_RKIND*dslice(i)) then
            drho(i) = 0.5_RKIND*dslice(i)
            dla(i) = dslice(i) - 0.5_RKIND*drho(i)
            dra(i) = dslice(i) + 0.5_RKIND*drho(i)
            dl0(i) = dla(i)
            dr0(i) = dra(i)
            print*, 'Enforcing positive pressure by limiting ' ,
     $           'density slope', i, dslice(i), drho(i)
            WARNING_MESSAGE
          endif
        enddo
c
c     Limit velocity slope du <= 2*dxdt2/(gamma+1) (Waagan Eq. 3.14).
        gamma1i = 1._RKIND / (gamma + 1._RKIND)
        do i = i1-1, i2+1
          limit = 2._RKIND * gamma1i * dxdt2(i)
          if (du(i) .gt. limit) then
            du(i) = limit
            ula(i) = uslice(i) - 0.5_RKIND*du(i)
            ura(i) = uslice(i) + 0.5_RKIND*du(i)
            ul0(i) = ula(i)
            ur0(i) = ura(i)
            print*, 'Enforcing positive pressure by limiting ' ,
     $           'velocity slope', i, uslice(i), du(i)
            WARNING_MESSAGE
          endif
        enddo
c
c     Limit pressure slope dp <= pslice/(gamma+1) and update L/R states.
        do i = i1-1, i2+1
          limit = pslice(i) * gamma1i
          if (dp(i) .gt. limit) then
            dp(i) = limit
            pla(i) = pslice(i) - 0.5_RKIND*dp(i)
            pra(i) = pslice(i) + 0.5_RKIND*dp(i)
            pl0(i) = pla(i)
            pr0(i) = pra(i)
            print*, 'Enforcing positive pressure by limiting ' ,
     $           'pressure slope', i, pslice(i), dp(i)
            WARNING_MESSAGE
          endif
        enddo

        return
      end

