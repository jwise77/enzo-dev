#include "fortran.def"
#include "error.def"
c=======================================================================
c  SUBROUTINE INTPRIM (written by Greg Bryan, March 1996; characteristic
c  limiting added by John Wise, June 2010)
c
c  Purpose: Computes left and right Eulerian PPM interface values for
c    all 5 primitive hydro variables (rho, u, v, w, p) along a 1D pencil.
c
c  Governing Physics & Discretization:
c    Follows Colella & Woodward (1984, JCP 54, 174) PPM reconstruction
c    with characteristic-space slope limiting (Athena / van Leer),
c    optional U-reconstruction positivity limiting (Waagan 2009, JCP
c    228, 8609, Eq. 3.17 when iposrec == 1), contact steepening
c    (isteep != 0), shock flattening (iflatten != 0), and Athena-style
c    cell-center bounding of interface states.
c
c  Algorithm Steps:
c    Step 1: Compute forward/backward/central/van Leer differences.
c    Step 2: Project differences into characteristic space via `lem` and
c            apply Colella-Woodward Eq. 1.8 monotonicity limiting.
c    Step 3: Optionally enforce Waagan Eq. 3.17 positivity bounds.
c    Step 4: Project limited slopes back to primitive space via `rem`.
c    Step 5: Construct parabolic edge values (Eq. 1.6) & steepen rho.
c    Step 6: Monotonize parabolas (Eq. 1.10), flatten, and clamp L/R.
c    Step 7: Evaluate characteristic-averaged states qla/qra and
c            Lagrangian face states ql0/qr0 (Eqs. 1.12 and 3.3).
c
c  Inputs/Preconditions:
c    d/u/v/w/pslice(idim)   - primitive 1D pencils; active [i1, i2]
c    c1..c6, char1, char2, c0, dxdt2 - grid/wave-distance arrays
c    lem, rem(idim,5,5)     - left/right primitive eigenvector matrices
c    qla/qra, ql0/qr0       - output left/right interface states
c    Serial 1D CPU routine; requires >= 2 ghost cells around [i1, i2].
c=======================================================================
      subroutine intprim(dslice, uslice, vslice, wslice, pslice,
     &     idim, i1, i2, isteep, steepen, iflatten, flatten,
     &     iposrec, c1, c2, c3, c4, c5, c6, char1, char2, c0,
     &     dd, dl, dr, d6, dla, dra, dl0, dr0,
     &     du, ul, ur, u6, ula, ura, ul0, ur0,
     &     dv, vl, vr, v6, vla, vra, vl0, vr0,
     &     dw, wl, wr, w6, wla, wra, wl0, wr0,
     &     dp, pl, pr, p6, pla, pra, pl0, pr0,
     &     lem, rem, dxdt2, gamma)
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) idim, i1, i2, iflatten, isteep, iposrec
        R_PREC gamma
        R_PREC c1(idim), c2(idim), c3(idim), c4(idim), c5(idim), c6(idim),
     &       char1(idim), char2(idim), c0(idim)
        R_PREC dslice(idim), uslice(idim), vslice(idim), wslice(idim),
     $       pslice(idim)
        R_PREC dla(idim), dra(idim), dl0(idim), dr0(idim),
     $       ula(idim), ura(idim), ul0(idim), ur0(idim),
     $       vla(idim), vra(idim), vl0(idim), vr0(idim),
     $       wla(idim), wra(idim), wl0(idim), wr0(idim),
     $       pla(idim), pra(idim), pl0(idim), pr0(idim)
        R_PREC dd(idim), dl(idim), dr(idim), d6(idim),
     $       du(idim), ul(idim), ur(idim), u6(idim),
     $       dv(idim), vl(idim), vr(idim), v6(idim),
     $       dw(idim), wl(idim), wr(idim), w6(idim),
     $       dp(idim), pl(idim), pr(idim), p6(idim)
        R_PREC steepen(idim), flatten(idim)
        R_PREC lem(idim,5,5), rem(idim,5,5), dxdt2(idim)
c
c  local declarations (arrays passed as temps)
c
        integer(kind=4) i, m, n
        R_PREC temp1, temp2, dxdt, gamma1, pc, rhoc, du2, dplim,
     $         limit, one
        R_PREC qplus(idim,5), qmnus(idim,5), qcent(idim,5), qvanl(idim,5),
     $       qplusc(idim,5), qmnusc(idim,5), qcentc(idim,5),
     $       qvanlc(idim,5), dqc(idim,5)
        parameter (one=1._RKIND)
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\/////////////////////////////////////
c=======================================================================
c
c     Step 1: Compute forward, backward, central (Eq. 1.7), and van
c     Leer slopes for all five primitive variables.
        call linslope(dslice, c1, c2, i1, i2, idim, qplus(1,1),
     $       qmnus(1,1), qcent(1,1), qvanl(1,1))
        call linslope(uslice, c1, c2, i1, i2, idim, qplus(1,2),
     $       qmnus(1,2), qcent(1,2), qvanl(1,2))
        call linslope(vslice, c1, c2, i1, i2, idim, qplus(1,3),
     $       qmnus(1,3), qcent(1,3), qvanl(1,3))
        call linslope(wslice, c1, c2, i1, i2, idim, qplus(1,4),
     $       qmnus(1,4), qcent(1,4), qvanl(1,4))
        call linslope(pslice, c1, c2, i1, i2, idim, qplus(1,5),
     $       qmnus(1,5), qcent(1,5), qvanl(1,5))
c
c     Step 2: Project primitive differences along left eigenvectors lem
c     and monotonize characteristic slopes (Colella & Woodward Eq. 1.8).
        do n = 1, 5
          do i = i1-2, i2+2
            qplusc(i,n) = qplus(i,1) * lem(i,1,n)
            qmnusc(i,n) = qmnus(i,1) * lem(i,1,n)
            qcentc(i,n) = qcent(i,1) * lem(i,1,n)
            qvanlc(i,n) = qvanl(i,1) * lem(i,1,n)
          enddo
        enddo
        do n = 1, 5
          do m = 2, 5
            do i = i1-2, i2+2
              qplusc(i,n) = qplusc(i,n) + qplus(i,m) * lem(i,m,n)
              qmnusc(i,n) = qmnusc(i,n) + qmnus(i,m) * lem(i,m,n)
              qcentc(i,n) = qcentc(i,n) + qcent(i,m) * lem(i,m,n)
              qvanlc(i,n) = qvanlc(i,n) + qvanl(i,m) * lem(i,m,n)
            enddo
          enddo
        enddo

        do n = 1, 5
          do i = i1-2, i2+2
            if (qmnusc(i,n)*qplusc(i,n) .gt. 0.0) then
              temp1 = min(abs(qmnusc(i,n)), abs(qplusc(i,n)))
              temp2 = min(abs(qcentc(i,n)), abs(qvanlc(i,n)))
              dqc(i,n) = min(2._RKIND*temp1, temp2) *
     &             sign(one, qcentc(i,n))
            else
              dqc(i,n) = 0._RKIND
            endif
          enddo
        enddo
c
c     Step 3: Optionally clamp slopes for positive pressure under
c     U-reconstruction (Waagan 2009, JCP, 228, 8609, Eq. 3.17).
        if (iposrec .eq. 1) then
          gamma1 = gamma - 1._RKIND
          do i = i1-2, i2+2
            limit = 0.5_RKIND * dslice(i)
            if (dqc(i,1) .gt. limit) then
              print*, 'Enforcing positive pressure by limiting ' ,
     $             'density slope', i, dslice(i), limit
              WARNING_MESSAGE
              dqc(i,1) = limit
            endif
          enddo
          do i = i1-2, i2+2
            if (dqc(i,2) .gt. dxdt2(i)) then
              print*, 'Enforcing positive pressure by limiting ' ,
     $             'velocity slope', i, uslice(i), dxdt2(i)
              WARNING_MESSAGE
              dqc(i,2) = dxdt2(i)
            endif
          enddo
          do i = i1-2, i2+2
            du2 = dqc(i,2)**2
            do n = 3, 4
              du2 = du2 + dqc(i,n)**2
            enddo
            rhoc = dslice(i) - dqc(i,1)
            pc = pslice(i) - dqc(i,5)
            dplim = 2._RKIND * abs(0.125_RKIND*rhoc*du2*gamma1+pc)
            if (dqc(i,5) .gt. dplim) then
              print*, 'Enforcing positive pressure by limiting ' ,
     $             'pressure slope', i, pslice(i), dplim
              WARNING_MESSAGE
              dqc(i,5) = dplim
            endif
          enddo
        endif
c
c     Step 4: Project monotonized characteristic slopes back to
c     primitive slopes via right eigenvectors rem.
        call char2prim(1, dqc, rem, i1, i2, idim, dd)
        call char2prim(2, dqc, rem, i1, i2, idim, du)
        call char2prim(3, dqc, rem, i1, i2, idim, dv)
        call char2prim(4, dqc, rem, i1, i2, idim, dw)
        call char2prim(5, dqc, rem, i1, i2, idim, dp)
c
c     Step 5: Construct parabolic left/right edge states (Eq. 1.6)
c     and apply contact steepening to density when isteep /= 0.
        call lr_states(dslice, c3, c4, c5, c6, dd, i1, i2, idim, dl, dr)
        call lr_states(uslice, c3, c4, c5, c6, du, i1, i2, idim, ul, ur)
        call lr_states(vslice, c3, c4, c5, c6, dv, i1, i2, idim, vl, vr)
        call lr_states(wslice, c3, c4, c5, c6, dw, i1, i2, idim, wl, wr)
        call lr_states(pslice, c3, c4, c5, c6, dp, i1, i2, idim, pl, pr)

        if (isteep .ne. 0) then
          do i = i1-1, i2+1
            dl(i) = (1._RKIND-steepen(i))*dl(i) +
     &              steepen(i)*(dslice(i-1)+0.5_RKIND*dd(i-1))
            dr(i) = (1._RKIND-steepen(i))*dr(i) +
     &              steepen(i)*(dslice(i+1)-0.5_RKIND*dd(i+1))
          enddo
        endif
c
c     Step 6: Apply parabolic monotonicity (Eq. 1.10), shock
c     flattening, and neighbor-cell L/R bounds.
        call mono_n_flat(dslice, dl, dr, iflatten, flatten, i1, i2, idim)
        call mono_n_flat(uslice, ul, ur, iflatten, flatten, i1, i2, idim)
        call mono_n_flat(vslice, vl, vr, iflatten, flatten, i1, i2, idim)
        call mono_n_flat(wslice, wl, wr, iflatten, flatten, i1, i2, idim)
        call mono_n_flat(pslice, pl, pr, iflatten, flatten, i1, i2, idim)
c
c     Step 7: Integrate characteristic and Lagrangian interface values
c     (Colella & Woodward Eqs. 1.12 and 3.3).
        call lr_interface(dslice, dl, dr, char1, char2, c0, i1, i2, idim,
     $       dd, d6, dla, dra, dl0, dr0)
        call lr_interface(uslice, ul, ur, char1, char2, c0, i1, i2, idim,
     $       du, u6, ula, ura, ul0, ur0)
        call lr_interface(vslice, vl, vr, char1, char2, c0, i1, i2, idim,
     $       dv, v6, vla, vra, vl0, vr0)
        call lr_interface(wslice, wl, wr, char1, char2, c0, i1, i2, idim,
     $       dw, w6, wla, wra, wl0, wr0)
        call lr_interface(pslice, pl, pr, char1, char2, c0, i1, i2, idim,
     $       dp, p6, pla, pra, pl0, pr0)
c
        return
      end

c-----------------------------------------------------------------------

c     Compute forward (qplus), backward (qmnus), grid-weighted central
c     (qcent), and harmonic van Leer (qvanl) differences on [i1-2, i2+2]
c     for primitive slice qslice(idim).
      subroutine linslope(qslice, c1, c2, i1, i2, idim, qplus, qmnus,
     $     qcent, qvanl)
c
        implicit none
#include "fortran_types.def"
c
        integer(kind=4) i1, i2, idim
        R_PREC qslice(idim), qplus(idim), qmnus(idim), qcent(idim),
     $       qvanl(idim), c1(idim), c2(idim)

        integer(kind=4) i

        do i = i1-2, i2+2
          qplus(i) = qslice(i+1)-qslice(i  )
          qmnus(i) = qslice(i  )-qslice(i-1)
          qcent(i) = c1(i)*qplus(i) + c2(i)*qmnus(i)
          if (qplus(i)*qmnus(i) .gt. 0) then
            qvanl(i) = 2._RKIND*qplus(i)*qmnus(i)/(qmnus(i)+qplus(i))
          else
            qvanl(i) = 0._RKIND
          endif
        enddo

      end

c-----------------------------------------------------------------------

c     Project 5-component characteristic slopes dqc(idim,5) back to
c     primitive variable index n via right eigenvectors rem(idim,5,5).
      subroutine char2prim(n, dqc, rem, i1, i2, idim, dq)
c
        implicit none
#include "fortran_types.def"
c
        integer(kind=4) n, i1, i2, idim
        R_PREC dqc(idim,5), dq(idim), rem(idim,5,5)

        integer(kind=4) i, m

        do i = i1-2, i2+2
          dq(i) = dqc(i,1) * rem(i,1,n)
          do m = 2, 5
            dq(i) = dq(i) + dqc(i,m) * rem(i,m,n)
          enddo
        enddo

      end

c-----------------------------------------------------------------------

c     Compute parabolic left/right cell-edge values ql, qr on
c     [i1-1, i2+2] using grid interpolation weights c3..c6 and slopes dq
c     (Colella & Woodward 1984 Eq. 1.6).
      subroutine lr_states(qslice, c3, c4, c5, c6, dq, i1, i2, idim,
     $     ql, qr)
c
        implicit none
#include "fortran_types.def"
c
        integer(kind=4) i1, i2, idim
        R_PREC qslice(idim), c3(idim), c4(idim), c5(idim), c6(idim)
        R_PREC dq(idim), ql(idim), qr(idim)

        integer(kind=4) i

        do i = i1-1, i2+2
          ql(i) = c3(i)*qslice(i-1) + c4(i)*qslice(i) +
     &            c5(i)*    dq(i-1)   + c6(i)*dq(i)
          qr(i-1) = ql(i)
        enddo

      end

c-----------------------------------------------------------------------

c     Enforce PPM parabolic monotonicity (Colella & Woodward 1984 Eq.
c     1.10), apply precomputed shock flattening (Eq. 4.1 when
c     iflatten /= 0), and bound ql, qr by neighboring cell-centered
c     values (Athena CHECK_LR) on [i1-1, i2+1].
      subroutine mono_n_flat(qslice, ql, qr, iflatten, flatten,
     $     i1, i2, idim)
c
        implicit none
#include "fortran_types.def"
c
        integer(kind=4) i1, i2, idim, iflatten
        R_PREC qslice(idim), ql(idim), qr(idim), flatten(idim)

        integer(kind=4) i
        R_PREC temp1, temp2, temp3, temp22, temp23
c
c     Monotonize again (eqn 1.10)
c
        do i=i1-1,i2+1
          temp1 = (qr(i)-qslice(i))*(qslice(i)-ql(i))
          temp2 = qr(i)-ql(i)
          temp3 = 6._RKIND*(qslice(i)-0.5_RKIND*(qr(i)+ql(i)))
          if (temp1 .le. 0._RKIND) then
            ql(i) = qslice(i)
            qr(i) = qslice(i)
          endif
          temp22 = temp2**2
          temp23 = temp2*temp3
          if (temp22 .lt. temp23)
     &         ql(i) = 3._RKIND*qslice(i) - 2._RKIND*qr(i)
          if (temp22 .lt. -temp23)
     &         qr(i) = 3._RKIND*qslice(i) - 2._RKIND*ql(i)
        enddo
c
c     If requested, flatten slopes with flatteners calculated in calcdiss (4.1)
c
        if (iflatten .ne. 0) then
          do i = i1-1, i2+1
            ql(i) = qslice(i)*flatten(i) + ql(i)*(1._RKIND-flatten(i))
            qr(i) = qslice(i)*flatten(i) + qr(i)*(1._RKIND-flatten(i))
          enddo
        endif
c
c     Ensure that the L/R values lie between neighboring cell-centered
c     values (Taken from ATHENA, lr_states)
c
#define CHECK_LR
#ifdef CHECK_LR
        do i = i1-1, i2+1
          ql(i) = max(min(qslice(i), qslice(i-1)), ql(i))
          ql(i) = min(max(qslice(i), qslice(i-1)), ql(i))
          qr(i) = max(min(qslice(i), qslice(i+1)), qr(i))
          qr(i) = min(max(qslice(i), qslice(i+1)), qr(i))
        enddo
#endif

      end

c-----------------------------------------------------------------------

c     Evaluate parabolic curvature q6 and slope dq on [i1-1, i2+1],
c     then integrate characteristic-averaged interface states qla, qra
c     (via char1, char2) and Lagrangian face states ql0, qr0 (via c0)
c     on [i1, i2+1] (Colella & Woodward 1984 Eqs. 1.12 and 3.3).
      subroutine lr_interface(qslice, ql, qr, char1, char2, c0,
     $     i1, i2, idim, dq, q6, qla, qra, ql0, qr0)
c
        implicit none
#include "fortran_types.def"
c
        integer(kind=4) i1, i2, idim
        R_PREC qslice(idim), ql(idim), qr(idim), char1(idim), char2(idim),
     $       c0(idim), dq(idim), q6(idim), qla(idim), qra(idim),
     $       ql0(idim), qr0(idim)

        integer(kind=4) i
        R_PREC ft
        parameter(ft = 4._RKIND/3._RKIND)

        do i = i1-1, i2+1
          q6(i) = 6._RKIND*(qslice(i)-0.5_RKIND*(ql(i)+qr(i)))
          dq(i) = qr(i) - ql(i)
        enddo
c
        do i = i1, i2+1
          qla(i) = qr(i-1)-char1(i-1)*(dq(i-1) -
     &          (1._RKIND-ft*char1(i-1))*q6(i-1))
          qra(i) = ql(i  )+char2(i  )*(dq(i  ) +
     &         (1._RKIND-ft*char2(i  ))*q6(i  ))
        enddo
c
        do i=i1,i2+1
          ql0(i)=qr(i-1)-c0(i-1)*(dq(i-1)-(1._RKIND-ft*c0(i-1))*q6(i-1))
          qr0(i)=ql(i  )-c0(i  )*(dq(i  )+(1._RKIND+ft*c0(i  ))*q6(i  ))
        enddo

      end
