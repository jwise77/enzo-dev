#include "fortran.def"
c=======================================================================
c  SUBROUTINE INTVAR (written by Greg Bryan, March 1996)
c
c  Purpose: Computes left and right Eulerian PPM interface states
c    (qla, qra) and Lagrangian face states (ql0, qr0) for a single 1D
c    hydro variable qslice(idim) over active indices [i1, i2] (Colella
c    & Woodward 1984, JCP 54, 174, Sec. 3, with Athena van Leer slopes
c    and CHECK_LR bounds).
c
c  Inputs/Outputs:
c    qslice(idim)    - 1D primitive/advected variable (needs >= 2 ghosts)
c    c1..c6          - precomputed non-uniform grid weights
c    char1, char2    - +/- characteristic wave distances; c0 - face dist
c    steepen/isteep  - density contact steepening weights & flag (1=on)
c    flatten/iflatten- shock flattening weights & flag (1=on)
c    dq, ql, qr, q6  - 1D scratch arrays; qla/qra, ql0/qr0 - outputs
c    Serial 1D CPU routine.
c=======================================================================
      subroutine intvar(qslice, idim, i1, i2, isteep, steepen, iflatten,
     &                  flatten, c1, c2, c3, c4, c5, c6, char1, char2,
     &                  c0, dq, ql, qr, q6, qla, qra, ql0, qr0)
        implicit NONE
#include "fortran_types.def"
c
c  argument declarations
c
        integer(kind=4) idim, i1, i2, iflatten, isteep
        R_PREC c1(idim), c2(idim), c3(idim), c4(idim), c5(idim), c6(idim),
     &       char1(idim), char2(idim), c0(idim),
     &       qla(idim), qra(idim), ql0(idim), qr0(idim)
        R_PREC qslice(idim), steepen(idim), flatten(idim)
c
c  parameters
c
        R_PREC ft, one
        parameter(ft = 4._RKIND/3._RKIND, one=1._RKIND)
c
c  local declarations (arrays passed as temps)
c
        integer(kind=4) i
        R_PREC qplus, qmnus, qcent, qvanl
        R_PREC temp1, temp2, temp3, temp22, temp23
        R_PREC dq(idim), ql(idim), qr(idim), q6(idim)
        dq(:) = 0._RKIND
        ql(:) = 0._RKIND
        qr(:) = 0._RKIND
        q6(:) = 0._RKIND
c
c\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\/////////////////////////////////////
c=======================================================================
c
c     Compute average linear slopes (eqn 1.7)
c      Monotonize (eqn 1.8)
c      JHW (June 2010): Added van Leer slopes (idea taken ATHENA)
c
        do i = i1-2, i2+2
          qplus = qslice(i+1)-qslice(i  )
          qmnus = qslice(i  )-qslice(i-1)
          if (qplus*qmnus .gt. 0) then
            qcent = c1(i)*qplus + c2(i)*qmnus
            qvanl = 2._RKIND*qplus*qmnus/(qmnus+qplus)
            temp1 = min(abs(qcent), abs(qvanl), 2._RKIND*abs(qmnus),
     $           2._RKIND*abs(qplus))
            dq(i) = temp1*sign(one, qcent)
          else
            dq(i) = 0._RKIND
          endif
        enddo
c
c     Construct left and right values (eqn 1.6)
c
        do i = i1-1, i2+2
          ql(i) = c3(i)*qslice(i-1) + c4(i)*qslice(i) +
     &            c5(i)*    dq(i-1)   + c6(i)*dq(i)
          qr(i-1) = ql(i)
        enddo
c
c     Steepen if asked for (use precomputed steepening parameter)
c
        if (isteep .ne. 0) then
          do i = i1-1, i2+1
            ql(i) = (1._RKIND-steepen(i))*ql(i) +
     &              steepen(i)*(qslice(i-1)+0.5_RKIND*dq(i-1))
            qr(i) = (1._RKIND-steepen(i))*qr(i) +
     &              steepen(i)*(qslice(i+1)-0.5_RKIND*dq(i+1))
          enddo
        endif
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
        do i = i1-1, i2+2
          ql(i) = max(min(qslice(i), qslice(i-1)), ql(i))
          ql(i) = min(max(qslice(i), qslice(i-1)), ql(i))
          qr(i) = max(min(qslice(i), qslice(i+1)), qr(i))
          qr(i) = min(max(qslice(i), qslice(i+1)), qr(i))
        enddo
#endif
c
c    Now construct left and right interface values (eqn 1.12 and 3.3)
c
        do i = i1-1, i2+1
          q6(i) = 6._RKIND*(qslice(i)-0.5_RKIND*(ql(i)+qr(i)))
          dq(i) = qr(i) - ql(i)
        enddo
c
        do i = i1, i2+1
          qla(i) = qr(i-1)-char1(i-1)*(dq(i-1) -
     .          (1._RKIND-ft*char1(i-1))*q6(i-1))
          qra(i) = ql(i  )+char2(i  )*(dq(i  ) +
     .         (1._RKIND-ft*char2(i  ))*q6(i  ))
        enddo
c
        do i=i1,i2+1
          ql0(i) = qr(i-1)-c0(i-1)*(dq(i-1) -
     .         (1._RKIND-ft*c0(i-1))*q6(i-1))
          qr0(i) = ql(i  )-c0(i  )*(dq(i  ) +
     .         (1._RKIND+ft*c0(i  ))*q6(i  ))
        enddo
c
c
        return
      end

