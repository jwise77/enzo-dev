#include "fortran.def"
#include "error.def"
c=======================================================================
c/////////////////////  SUBROUTINE FLUX_HLL / HLLC  \\\\\\\\\\\\\\\\\\\\
c
c  RIEMANN SOLVERS USING HLL AND HLLC APPROXIMATIONS
c
c  written by: John Wise
c  date:       June/July, 2010
c  modified1:  Unified HLL and HLLC into flux_hll_common
c
c-----------------------------------------------------------------------

      subroutine flux_hll(
     &     dslice, eslice, geslice, uslice, vslice, wslice, dx,diffcoef,
     &     idim, jdim, i1, i2, j1, j2, dt, gamma,
     &     idiff, idual, eta1, ifallback,
     &     dls, drs, pls, prs, uls, urs, vls, vrs, wls, wrs, gels, gers,
     &     df, uf, vf, wf, ef, gef, ges,
     &     ncolor, colslice, colls, colrs, colf
     &     )
        implicit NONE
#include "fortran_types.def"
        integer(kind=4) i1, i2, j1, j2, idim, jdim, ncolor, idiff, idual,
     $       ifallback
        R_PREC gamma, dt, eta1
        R_PREC dx(idim)
        R_PREC uls(idim,jdim), vls(idim,jdim), wls(idim,jdim),
     $       urs(idim,jdim), vrs(idim,jdim), wrs(idim,jdim),
     $       pls(idim,jdim), dls(idim,jdim), gels(idim,jdim),
     $       prs(idim,jdim), drs(idim,jdim), gers(idim,jdim),
     $       colls(idim,jdim,ncolor), colrs(idim,jdim,ncolor),
     $       diffcoef(idim,jdim), dslice(idim,jdim),
     $       uslice(idim,jdim), vslice(idim,jdim), wslice(idim,jdim),
     $       eslice(idim,jdim), geslice(idim,jdim),
     $       colslice(idim,jdim,ncolor)
        R_PREC df(idim,jdim), ef(idim,jdim), gef(idim,jdim),
     $       ges(idim,jdim), uf(idim,jdim), vf(idim,jdim),
     $       wf(idim,jdim), colf(idim,jdim,ncolor)
        integer(kind=4) ihllc
        ihllc = 0
        call flux_hll_common(
     &       dslice, eslice, geslice, uslice, vslice, wslice, dx,
     &       diffcoef, idim, jdim, i1, i2, j1, j2, dt, gamma,
     &       idiff, idual, eta1, ifallback, ihllc,
     &       dls, drs, pls, prs, uls, urs, vls, vrs, wls, wrs,
     &       gels, gers, df, uf, vf, wf, ef, gef, ges,
     &       ncolor, colslice, colls, colrs, colf)
      end

c=======================================================================
c
c  HLLC Riemann solver wrapper for a single 2D slice sweep (code units).
c  Delegates to flux_hll_common with ihllc = 1 to resolve the contact
c  wave (cp, cw, sm) across interfaces [i1:i2+1, j1:j2] in slice
c  (idim, jdim). Host-only and thread-safe on disjoint slices except for
c  the omp critical guard around negative-color warning output.
c
      subroutine flux_hllc(
     &     dslice, eslice, geslice, uslice, vslice, wslice, dx,diffcoef,
     &     idim, jdim, i1, i2, j1, j2, dt, gamma,
     &     idiff, idual, eta1, ifallback,
     &     dls, drs, pls, prs, uls, urs, vls, vrs, wls, wrs, gels, gers,
     &     df, uf, vf, wf, ef, gef, ges,
     &     ncolor, colslice, colls, colrs, colf
     &     )
        implicit NONE
#include "fortran_types.def"
        integer(kind=4) i1, i2, j1, j2, idim, jdim, ncolor, idiff, idual,
     $       ifallback
        R_PREC gamma, dt, eta1
        R_PREC dx(idim)
        R_PREC uls(idim,jdim), vls(idim,jdim), wls(idim,jdim),
     $       urs(idim,jdim), vrs(idim,jdim), wrs(idim,jdim),
     $       pls(idim,jdim), dls(idim,jdim), gels(idim,jdim),
     $       prs(idim,jdim), drs(idim,jdim), gers(idim,jdim),
     $       colls(idim,jdim,ncolor), colrs(idim,jdim,ncolor),
     $       diffcoef(idim,jdim), dslice(idim,jdim),
     $       uslice(idim,jdim), vslice(idim,jdim), wslice(idim,jdim),
     $       eslice(idim,jdim), geslice(idim,jdim),
     $       colslice(idim,jdim,ncolor)
        R_PREC df(idim,jdim), ef(idim,jdim), gef(idim,jdim),
     $       ges(idim,jdim), uf(idim,jdim), vf(idim,jdim),
     $       wf(idim,jdim), colf(idim,jdim,ncolor)
        integer(kind=4) ihllc
        ihllc = 1
        call flux_hll_common(
     &       dslice, eslice, geslice, uslice, vslice, wslice, dx,
     &       diffcoef, idim, jdim, i1, i2, j1, j2, dt, gamma,
     &       idiff, idual, eta1, ifallback, ihllc,
     &       dls, drs, pls, prs, uls, urs, vls, vrs, wls, wrs,
     &       gels, gers, df, uf, vf, wf, ef, gef, ges,
     &       ncolor, colslice, colls, colrs, colf)
      end

c=======================================================================
c
c  Unified HLL (ihllc = 0) and HLLC (ihllc = 1) approximate Riemann
c  solver for one 2D hydro slice sweep (j1:j2) inside the PPM/Euler
c  integration pipeline.
c
c  Governing physics & discretization: solves the 1D ideal-gas Euler
c  equations (adiabatic index gamma, p = (gamma - 1) * d * e) along each
c  row using Roe-averaged enthalpy H = (E + p) / d and Einfeldt/Toro
c  wave-speed bounds bm = min(uL - cL, vRoe - cRoe, 0) and
c  bp = max(uR + cR, vRoe + cRoe, 0) (Einfeldt 1988; Toro 1999, ch. 10).
c  When ihllc /= 0, the intermediate contact speed cw and star pressure
c  cp follow Toro, Spruce & Speares (1994). Optional artificial diffusion
c  is added when idiff /= 0. Specific gas energy (idual = 1) and color
c  densities (1:ncolor) are advected upwind across each interface.
c  All state inputs and zone widths dx are in code units; returned
c  hydrodynamic fluxes (df, uf, vf, wf, ef, gef) include the factor
c  dt / dx(i), color fluxes (colf) include dt only, and ges stores the
c  cell-centered dual-energy p * div(v) source term.
c
c  Algorithm steps (matched to inline Step markers below):
c    Step 1: Compute Roe-averaged states, sound speeds, and bm/bp bounds.
c    Step 2: Compute region weights sl, sr (plus HLLC cw, cp, sm).
c    Step 3: Evaluate optional artificial diffusion fluxes (idiff /= 0).
c    Step 4: Form left/right fluxes and combine into interface fluxes
c            (adding the HLLC contact wave contribution to uf and ef).
c    Step 5: Compute dual-energy source ges and scale fluxes by dt/dx
c            (or dt for advected colors).
c    Step 6: Check positivity of dslice + df(i) - df(i+1) with optional
c            recursive single-cell HLLC-to-HLL fallback, then emit
c            warnings for negative updated color densities.
c
c  Residency & invariants: host CPU routine declared recursive solely so
c  HLLC positivity fallback can retry a single cell (i, i, j, j) via
c  flux_hll without clobbering caller slice indices. Work arrays are
c  stack-sized by ijkn = MAX_ANY_SINGLE_DIRECTION. Thread-safe across
c  disjoint slices, with negative-color warnings serialized by an omp
c  critical block; unrecoverable negative density/energy invokes
c  ERROR_MESSAGE. Exact HLL vs. HLLC dfl/dfr factoring is preserved for
c  0-ULP parity.
c
      recursive subroutine flux_hll_common(
     &     dslice, eslice, geslice, uslice, vslice, wslice, dx,diffcoef,
     &     idim, jdim, i1, i2, j1, j2, dt, gamma,
     &     idiff, idual, eta1, ifallback, ihllc,
     &     dls, drs, pls, prs, uls, urs, vls, vrs, wls, wrs, gels, gers,
     &     df, uf, vf, wf, ef, gef, ges,
     &     ncolor, colslice, colls, colrs, colf
     &     )
        implicit NONE
#include "fortran_types.def"
c
        integer(kind=4) ijkn
        parameter (ijkn=MAX_ANY_SINGLE_DIRECTION)
c
c  argument declarations
c
        integer(kind=4) i1, i2, j1, j2, idim, jdim, ncolor, idiff, idual,
     $       ifallback, ihllc
        R_PREC gamma, dt, eta1
        R_PREC dx(idim)
        R_PREC uls(idim,jdim), vls(idim,jdim), wls(idim,jdim),
     $       urs(idim,jdim), vrs(idim,jdim), wrs(idim,jdim),
     $       pls(idim,jdim), dls(idim,jdim), gels(idim,jdim),
     $       prs(idim,jdim), drs(idim,jdim), gers(idim,jdim),
     $       colls(idim,jdim,ncolor), colrs(idim,jdim,ncolor),
     $       diffcoef(idim,jdim), dslice(idim,jdim),
     $       uslice(idim,jdim), vslice(idim,jdim), wslice(idim,jdim),
     $       eslice(idim,jdim), geslice(idim,jdim),
     $       colslice(idim,jdim,ncolor)
        R_PREC df(idim,jdim), ef(idim,jdim), gef(idim,jdim),
     $       ges(idim,jdim), uf(idim,jdim), vf(idim,jdim),
     $       wf(idim,jdim), colf(idim,jdim,ncolor)
c
c  local declarations
c
        integer(kind=4) i, j, n
        R_PREC sqrtdl, sqrtdr, gamma1, isdlpdr, vroe1, vroe2, vroe3, v2,
     $       hroe, tl, tr, dl, dr, q1, qc, gamma1i, csl0, csr0
        R_PREC cs(ijkn), char1(ijkn), char2(ijkn), csl(ijkn), csr(ijkn),
     $       cw(ijkn), cp(ijkn), diffd(ijkn), diffuu(ijkn), diffuv(ijkn),
     $       diffuw(ijkn), diffue(ijkn), diffuge(ijkn),
     $       bp(ijkn), bm(ijkn), el(ijkn), er(ijkn), pcent(ijkn),
     $       bm0(ijkn), bp0(ijkn)
        R_PREC dfl(ijkn), dfr(ijkn), ufl(ijkn), ufr(ijkn),
     $       vfl(ijkn), vfr(ijkn), wfl(ijkn), wfr(ijkn),
     $       efl(ijkn), efr(ijkn), gefl(ijkn), gefr(ijkn),
     $       gesl(ijkn), gesr(ijkn),
     $       colfl(ijkn,MAX_COLOR), colfr(ijkn,MAX_COLOR)
        R_PREC sl(ijkn), sr(ijkn), sm(ijkn)
        R_PREC dubl, dubr

        gamma1 = gamma - 1._RKIND
        gamma1i = 1._RKIND / gamma1
c
c  Loop through this slice, doing 1 sweep at a time
c
        do j = j1,j2
c
c     Step 1: Compute Roe-averaged states, sound speeds, and bm/bp bounds
c
c     Compute the Roe-averaged data from the left and right states
c
          do i = i1,i2+1
            sqrtdl = sqrt(dls(i,j))
            sqrtdr = sqrt(drs(i,j))
            isdlpdr = 1._RKIND / (sqrtdl + sqrtdr)
            vroe1 = (sqrtdl * uls(i,j) + sqrtdr * urs(i,j)) * isdlpdr
            vroe2 = (sqrtdl * vls(i,j) + sqrtdr * vrs(i,j)) * isdlpdr
            vroe3 = (sqrtdl * wls(i,j) + sqrtdr * wrs(i,j)) * isdlpdr
            v2 = vroe1**2 + vroe2**2 + vroe3**2
c
c     The enthalpy H=(E+P)/d is averaged for adiabatic flows, rather
c     than E or P directly.
c
            el(i) = gamma1i * pls(i,j) + 0.5_RKIND*dls(i,j)*
     $           (uls(i,j)**2 + vls(i,j)**2 + wls(i,j)**2)
            er(i) = gamma1i * prs(i,j) + 0.5_RKIND*drs(i,j)*
     $           (urs(i,j)**2 + vrs(i,j)**2 + wrs(i,j)**2)
            hroe = ((el(i) + pls(i,j))/sqrtdl +
     $           (er(i) + prs(i,j))/sqrtdr) * isdlpdr
c
c     Compute characteristics using Roe-averaged values
c
            cs(i) = sqrt(gamma1*max((hroe - 0.5_RKIND*v2), tiny))
            char1(i) = vroe1 - cs(i)
            char2(i) = vroe1 + cs(i)
          enddo
c
c     Compute the min/max wave speeds
c
          do i = i1,i2+1
            csl0 = sqrt(gamma*pls(i,j)/dls(i,j))
            csr0 = sqrt(gamma*prs(i,j)/drs(i,j))

            csl(i) = min(uls(i,j)-csl0, char1(i))
            csr(i) = max(urs(i,j)+csr0, char2(i))

            bm(i) = min(csl(i), 0._RKIND)
            bp(i) = max(csr(i), 0._RKIND)

            bm0(i) = uls(i,j) - bm(i)
            bp0(i) = urs(i,j) - bp(i)
          enddo
c
c     Step 2: Region weights for left, right, and HLLC star states
c
c     Weights for different (left, right, star) regions in the cell
c
          if (ihllc .eq. 0) then
            do i = i1,i2+1
              q1 = (bp(i) + bm(i)) / (bp(i) - bm(i))
              sl(i) = 0.5_RKIND * (1._RKIND + q1)
              sr(i) = 0.5_RKIND * (1._RKIND - q1)
            enddo
          else
            do i = i1,i2+1
              tl = pls(i,j) - (csl(i) - uls(i,j)) * dls(i,j) * uls(i,j)
              tr = prs(i,j) - (csr(i) - urs(i,j)) * drs(i,j) * urs(i,j)
              dl =  dls(i,j) * (csl(i) - uls(i,j))
              dr = -drs(i,j) * (csr(i) - urs(i,j))
              q1 = 1._RKIND / (dl+dr)
              cw(i) = (tr - tl)*q1
              cp(i) = (dl*tr + dr*tl)*q1
              if (cw(i) .ge. 0._RKIND) then
                sl(i) =  cw(i) / (cw(i) - bm(i))
                sr(i) = 0._RKIND
                sm(i) = -bm(i) / (cw(i) - bm(i))
              else
                sl(i) = 0._RKIND
                sr(i) = -cw(i) / (bp(i) - cw(i))
                sm(i) =  bp(i) / (bp(i) - cw(i))
              endif
              cp(i) = max(cp(i), 0._RKIND)
            enddo
          endif
c
c     Step 3: Optional artificial diffusion fluxes (idiff /= 0)
c
c     Compute diffusion terms
c
          if (idiff .ne. 0) then
            do i = i1,i2+1
              diffd(i) = diffcoef(i,j) * (dslice(i-1,j) - dslice(i,j))
              diffuu(i) = diffcoef(i,j) *
     $             (dslice(i-1,j)*uslice(i-1,j) - dslice(i,j)*uslice(i,j))
              diffuv(i) = diffcoef(i,j) *
     $             (dslice(i-1,j)*vslice(i-1,j) - dslice(i,j)*vslice(i,j))
              diffuw(i) = diffcoef(i,j) *
     $             (dslice(i-1,j)*wslice(i-1,j) - dslice(i,j)*wslice(i,j))
              diffue(i) = diffcoef(i,j) *
     $             (dslice(i-1,j)*eslice(i-1,j) - dslice(i,j)*eslice(i,j))
            enddo
            if (idual .eq. 1) then
              do i = i1,i2+1
                diffuge(i) =
     $               diffcoef(i,j) * (dslice(i-1,j)*geslice(i-1,j) -
     $               dslice(i,j)*geslice(i,j))
              enddo
            endif
          else
            do i = i1,i2+1
              diffd(i) = 0._RKIND
              diffuu(i) = 0._RKIND
              diffuv(i) = 0._RKIND
              diffuw(i) = 0._RKIND
              diffue(i) = 0._RKIND
              diffuge(i) = 0._RKIND
            enddo
          endif
c
c     Step 4: Left/right characteristic fluxes and weighted interface sum
c
c     Compute the left and right fluxes along the characteristics.
c     Preserve exact HLL vs HLLC density flux factoring for 0-ULP parity.
c
          do i = i1,i2+1
            dubl = dls(i,j) * uls(i,j)
            dubr = drs(i,j) * urs(i,j)

            if (ihllc .eq. 0) then
              dfl(i) = dls(i,j) * bm0(i)
              dfr(i) = drs(i,j) * bp0(i)
            else
              dfl(i) = dubl - bm(i)*dls(i,j)
              dfr(i) = dubr - bp(i)*drs(i,j)
            endif

            ufl(i) = dubl * bm0(i) + pls(i,j)
            ufr(i) = dubr * bp0(i) + prs(i,j)

            vfl(i) = dls(i,j)*vls(i,j) * bm0(i)
            vfr(i) = drs(i,j)*vrs(i,j) * bp0(i)

            wfl(i) = dls(i,j)*wls(i,j) * bm0(i)
            wfr(i) = drs(i,j)*wrs(i,j) * bp0(i)

            efl(i) = el(i) * bm0(i) + pls(i,j)*uls(i,j)
            efr(i) = er(i) * bp0(i) + prs(i,j)*urs(i,j)
          enddo
c
c     Gas energy is treated like an advected quantity
c
          if (idual .eq. 1) then
            do i = i1,i2+1
              gefl(i) = bm0(i) * gels(i,j) * dls(i,j)
              gefr(i) = bp0(i) * gers(i,j) * drs(i,j)
              gesl(i) = bm0(i)
              gesr(i) = bp0(i)
            enddo
          endif
c
c     Now for the colors
c
          do n=1,ncolor
            do i=i1,i2+1
              colfl(i,n) = bm0(i) * colls(i,j,n)
              colfr(i,n) = bp0(i) * colrs(i,j,n)
            enddo
          enddo
c
c     Compute interface flux plus diffusion
c
          do i = i1,i2+1
            df(i,j) = sl(i)*dfl(i) + sr(i)*dfr(i) + diffd(i)
            uf(i,j) = sl(i)*ufl(i) + sr(i)*ufr(i) + diffuu(i)
            vf(i,j) = sl(i)*vfl(i) + sr(i)*vfr(i) + diffuv(i)
            wf(i,j) = sl(i)*wfl(i) + sr(i)*wfr(i) + diffuw(i)
            ef(i,j) = sl(i)*efl(i) + sr(i)*efr(i) + diffue(i)
          enddo

          if (idual .eq. 1) then
            do i = i1,i2+1
              gef(i,j) = sl(i)*gefl(i) + sr(i)*gefr(i) + diffuge(i)
            enddo
          endif

          do n = 1, ncolor
            do i = i1,i2+1
              colf(i,j,n) = sl(i)*colfl(i,n) + sr(i)*colfr(i,n)
            enddo
          enddo
c
c     For HLLC, add the weighted contribution of the flux along the
c     contact for the x-velocity and energy
c
          if (ihllc .ne. 0) then
            do i = i1,i2+1
              uf(i,j) = uf(i,j) + sm(i) * cp(i)
              ef(i,j) = ef(i,j) + sm(i) * cp(i) * cw(i)
            enddo
          endif
c
c     Step 5: Dual-energy p*dv source term and dt/dx (or dt) flux scaling
c
c     Calculate source term for gas energy
c
          if (idual .eq. 1) then
            do i=i1, i2+1
              pcent(i) = max((gamma-1._RKIND)*geslice(i,j)*dslice(i,j),
     $             tiny)
            enddo
            do i=i1, i2+1
              qc = dt/dx(i)
              ges(i,j) = qc * pcent(i) *
     $             (sl(i  )*gesl(i  ) + sr(i  )*gesr(i  ) -
     $              sl(i+1)*gesl(i+1) - sr(i+1)*gesr(i+1))
            enddo
          endif
c
c     Finally absorb dt/dx into fluxes.  Advected quantities (including
c     the gas energy) are only multiplied by dt.
c
          qc = 0._RKIND
          do i = i1,i2+1
            qc = dt/dx(i)
            df(i,j) = qc*df(i,j)
            uf(i,j) = qc*uf(i,j)
            vf(i,j) = qc*vf(i,j)
            wf(i,j) = qc*wf(i,j)
            ef(i,j) = qc*ef(i,j)
          enddo

          if (idual .eq. 1) then
            do i = i1,i2+1
              gef(i,j) = dt/dx(i)*gef(i,j)
            enddo
          endif

          do n = 1,ncolor
            do i = i1,i2+1
              colf(i,j,n) = dt*colf(i,j,n)
            enddo
          enddo
c
c     Step 6: Positivity checks and optional single-cell HLL fallback
c
c     Check here for negative densities and energies
c
          do i=i1, i2
            if (dslice(i,j)+df(i,j)-df(i+1,j) .le. 0._RKIND) then
              if (eslice(i,j) .lt. 0._RKIND) then
                if (ihllc .eq. 0) then
                  write (6,*) 'flux_hll: eslice < 0: ', i, j
                  write (6,*) qc*(ef(i,j)-ef(i+1,j)),
     &                 eslice(i,j)*dslice(i,j)
                else
                  write (6,*) 'flux_hllc: eslice < 0: ', i, j
                  write (6,*) ef(i,j)-ef(i+1,j),
     &                 eslice(i,j)*dslice(i,j)
                endif
              else
                if (ihllc .eq. 0) then
                  write (6,*) 'flux_hll: dnu <= 0:', i, j
                else
                  write (6,*) 'flux_hllc: dnu <= 0:', i, j
                endif
              endif
c
c     Dump wave bounds, solver weights, and interface fluxes for cell i
c
              write (6,*) 'a', dslice(i,j) + df(i,j)-df(i+1,j),
     $             df(i,j)-df(i+1,j), dslice(i,j), dt/dx(i), dt
              write (6,*) 'b', csl(i-1), csl(i), csl(i+1)
              write (6,*) 'c', csr(i-1), csr(i), csr(i+1)
              write (6,*) 'd', char1(i-1), char1(i), char1(i+1)
              write (6,*) 'e', char2(i-1), char2(i), char2(i+1)
              if (ihllc .eq. 0) then
                write (6,*) 'f', sl(i-1), sl(i), sl(i+1)
                write (6,*) 'g', sr(i-1), sr(i), sr(i+1)
                write (6,*) 'h1', dfl(i-1), dfl(i), dfl(i+1)
                write (6,*) 'h2', dfr(i-1), dfr(i), dfr(i+1)
              else
                write (6,*) 'f', cp(i-1), cp(i), cp(i+1)
                write (6,*) 'g', cw(i-1), cw(i), cw(i+1)
                write (6,*) 'h', sm(i-1), sm(i), sm(i+1)
              endif
              write (6,*) 'i', df(i-1,j), df(i,j), df(i+1,j)
              write (6,*) 'j', uf(i-1,j), uf(i,j), uf(i+1,j)
              write (6,*) 'k', vf(i-1,j), vf(i,j), vf(i+1,j)
              write (6,*) 'l', wf(i-1,j), wf(i,j), wf(i+1,j)
              write (6,*) 'm', ef(i-1,j), ef(i,j), ef(i+1,j)
              write (6,*) 'n', gef(i-1,j), gef(i,j), gef(i+1,j)
c
c     Dump reconstructed left/right and zone-centered states around i
c
              write (6,*) 'o', dls(i-1,j), dls(i,j), dls(i+1,j)
              write (6,*) 'p', drs(i-1,j), drs(i,j), drs(i+1,j)
              write (6,*) 'q', uls(i-1,j), uls(i,j), uls(i+1,j)
              write (6,*) 'r', urs(i-1,j), urs(i,j), urs(i+1,j)
              write (6,*) 's', pls(i-1,j), pls(i,j), pls(i+1,j)
              write (6,*) 't', prs(i-1,j), prs(i,j), prs(i+1,j)
              write (6,*) 'u', dslice(i-1,j), dslice(i,j), dslice(i+1,j)
              write (6,*) 'v', uslice(i-1,j), uslice(i,j), uslice(i+1,j)
              write (6,*) 'w', eslice(i-1,j), eslice(i,j), eslice(i+1,j)
              if (idual .gt. 0) then
                write (6,*) 'x', geslice(i-1,j), geslice(i,j),
     $               geslice(i+1,j)
                write (6,*) 'y',geslice(i-1,j)*dslice(i-1,j)*(gamma-1.0),
     &               geslice(i  ,j)*dslice(i  ,j)*(gamma-1.0),
     &               geslice(i+1,j)*dslice(i+1,j)*(gamma-1.0)
              endif
c
c     Abort in HLL (or HLLC with ifallback = 0); otherwise recursively
c     recompute cell (i, i, j, j) fluxes using the more diffusive HLL
c     solver so df..ges at i and i+1 are overwritten in place.
c
              if (ihllc .eq. 0) then
                if (ifallback .eq. 1)
     $               write(0,*) 'Cannot fallback anymore.  Already in HLL.'
                write(0,*) 'stop in euler with e < 0'
                call flush(6)
                call flush(0)
                ERROR_MESSAGE
              else
                if (ifallback .eq. 0) then
                  write(0,*) 'stop in euler with e < 0'
                  call flush(6)
                  call flush(0)
                  ERROR_MESSAGE
                else
                  write(0,*) 'Falling back to a more diffusive Riemann',
     $                 'solver, HLL'
                  WARNING_MESSAGE
                  call flux_hll(dslice, eslice, geslice,
     $                 uslice, vslice, wslice,
     $                 dx, diffcoef, idim, jdim, i, i, j, j, dt, gamma,
     $                 idiff, idual, eta1, ifallback,
     $                 dls, drs, pls, prs, uls, urs, vls, vrs, wls, wrs,
     $                 gels, gers, df, uf, vf, wf, ef, gef, ges,
     $                 ncolor, colslice, colls, colrs, colf)
                endif
              endif
            endif
          enddo
c
c     Now check for negative colors (Warning only)
c
          do n=1, ncolor
            do i=i1, i2
              if (colslice(i,j,n) +
     $             (colf(i,j,n)-colf(i+1,j,n))/dx(i)
     $             .lt. 0._RKIND) then
!$omp critical
                if (ihllc .eq. 0) then
                  write(6,*) 'flux_hll: negative color',i,j,n
                else
                  write(6,*) 'flux_hllc: negative color',i,j,n
                endif
                write(6,*) 'a', dx(i), colf(i-1,j,n),colf(i,j,n),
     $               colf(i+1,j,n)
                write(6,*) 'b', colslice(i,j,n)+(colf(i,j,n)-
     $               colf(i+1,j,n))/dx(i),
     $               colslice(i,j,n),
     $               (colf(i,j,n)-colf(i+1,j,n))/dx(i)
                write(6,*) 'c', colslice(i-1,j,n),colslice(i,j,n),
     $               colslice(i+1,j,n)
                write(6,*) 'd', colls(i-1,j,n),colls(i,j,n),
     $               colls(i+1,j,n)
                write(6,*) 'e', colrs(i-1,j,n),colrs(i,j,n),
     $               colrs(i+1,j,n)
                write(6,*) 'f', uls(i-1,j),uls(i,j),uls(i+1,j)
                write(6,*) 'g', urs(i-1,j),urs(i,j),urs(i+1,j)
                WARNING_MESSAGE
!$omp end critical
              endif
            enddo
          enddo

        enddo                     ! j

      end
