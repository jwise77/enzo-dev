!***********************************************************************
!
!  FORTRAN!!
!
!  written by: Shengtai Li
!  date:       2005?
!  modified1:
!
!  PURPOSE:   Contains functions used by pde1dsolver_mhd.F
!
!
!***********************************************************************/
      subroutine calc_eigv_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &     wa_bt1, wa_bt2,pre_a, gamma, v_eig, l_eigv,r_eigv,
     &     v_c_af, v_cf_af, csmin, choice)
        implicit none
#include "fortran_types.def"
        integer(kind=4) choice
        R_PREC wa_un, wa_ut1,wa_ut2, wa_bn, wa_bt1, wa_bt2, rho_a, pre_a
        R_PREC l_eigv(8,8), r_eigv(8,8), v_eig(8), gamma
        R_PREC rho_a_inv, bb_a, vv_a, v_c_af, v_a_af, csmin,
     &       v_cf_af, v_cs_af
        R_PREC v_tmp1, v_alphaf, v_alphas, v_betay, v_betaz, tmp1
        R_PREC v_sqrt_rho_af,v_c_af2
        R_PREC gm1, gm1_c2, sign_bn_af, tmp2, tmp3, tmp4, tmp5
        R_PREC tmp6,tmp7,tmp8
        R_PREC sign, gammaf, gammas, gammaa, gammab,wpar,sqhalf
        integer(kind=4) i
c     integer(kind=4) j, k
        integer(kind=4) printflag
        common /printff/printflag
!$omp threadprivate(/printff/)

        sqhalf = 0.7071067811865475244_RKIND
        gm1 = gamma - 1._RKIND
        rho_a_inv = 1._RKIND/rho_a
        bb_a = wa_bn*wa_bn + wa_bt1*wa_bt1 + wa_bt2*wa_bt2
        wpar = 1.0e-4_RKIND
        tmp1 = max(abs(wa_un),abs(wa_ut1),abs(wa_ut2))*wpar
        v_c_af2 = max(csmin, gamma*pre_a*rho_a_inv,tmp1*tmp1)
        v_a_af = wa_bn*wa_bn*rho_a_inv
        tmp2   = v_c_af2 + bb_a*rho_a_inv ! a^2 + b^2
        tmp3   = max(0._RKIND, tmp2*tmp2 - 4._RKIND*v_c_af2*v_a_af)
        tmp3   = sqrt(tmp3)
        v_cf_af = sqrt(0.5_RKIND*(tmp2+tmp3))
        v_c_af  = sqrt(v_c_af2)
        v_cf_af = max(v_cf_af, v_c_af)
c
c...  eigenvalue
        v_eig(5) = wa_un + v_cf_af
        v_eig(7) = wa_un - v_cf_af

        if (choice.eq.1) return

        sign_bn_af = sign(1._RKIND,wa_bn)
        v_eig(1) = wa_un
        v_a_af   = sign_bn_af*sqrt(v_a_af)
        v_eig(2) = wa_un + v_a_af
        v_eig(3) = wa_un - v_a_af
        v_cs_af  = max(0._RKIND,0.5_RKIND*(tmp2-tmp3))
        v_cs_af  = sqrt(v_cs_af)
        v_cs_af  = min(v_cs_af, v_c_af)
        v_eig(4) = wa_un + v_cs_af
        v_eig(6) = wa_un - v_cs_af
        v_eig(8) = wa_un

        vv_a = wa_un*wa_un + wa_ut1*wa_ut1 + wa_ut2*wa_ut2
c
c...  renormalization coefficients
c

        v_tmp1 = sqrt(wa_bt1*wa_bt1+wa_bt2*wa_bt2)
        if (v_tmp1.gt.0._RKIND) then
          v_betay = wa_bt1/v_tmp1
          v_betaz = wa_bt2/v_tmp1
        else
          v_betay = sqhalf
          v_betaz = sqhalf
        end if

        tmp3 = v_cf_af*v_cf_af - v_cs_af*v_cs_af
        if (tmp3 .gt. 0._RKIND) then
          v_alphaf = (v_c_af**2-v_cs_af*v_cs_af)/tmp3
        else
          v_alphaf = sqhalf
        end if
        v_alphas = 1._RKIND - v_alphaf

        v_alphaf = sqrt(v_alphaf)
        v_alphas = sqrt(v_alphas)

        v_sqrt_rho_af = sqrt(rho_a)
c
c...  Eigenvectors
c
        gm1_c2 = gm1/(v_c_af2)
        tmp1 = 1._RKIND/(2._RKIND*rho_a*v_c_af2)
        tmp2 = sqhalf/rho_a
        tmp3 = sqhalf/v_sqrt_rho_af
        tmp4 = sign_bn_af*(wa_ut1*v_betay+wa_ut2*v_betaz)
        gammaf = v_alphaf*wa_un*v_cf_af - v_alphas*v_cs_af*tmp4
        gammaa = v_betaz*wa_ut1 - v_betay*wa_ut2
        gammab = (v_betaz*wa_bt1 - v_betay*wa_bt2)*v_sqrt_rho_af
        gammas = v_alphas*v_cs_af*wa_un + v_alphaf*v_cf_af*tmp4

        ! Left eigenvector for Entropy wave
        l_eigv(1,1) = 1._RKIND-0.5_RKIND*gm1_c2*vv_a
        l_eigv(2,1) = gm1_c2*wa_un
        l_eigv(3,1) = gm1_c2*wa_ut1
        l_eigv(4,1) = gm1_c2*wa_ut2
        l_eigv(5,1) = gm1_c2*wa_bn
        l_eigv(6,1) = gm1_c2*wa_bt1
        l_eigv(7,1) = gm1_c2*wa_bt2
        l_eigv(8,1) = -gm1_c2
        ! Left eigenvector for Alfven wave +
        l_eigv(1,2) = gammaa*tmp2
        l_eigv(2,2) = 0._RKIND
        l_eigv(3,2) = -(v_betaz*tmp2)
        l_eigv(4,2) =  (v_betay*tmp2)
        l_eigv(5,2) = 0._RKIND
        l_eigv(6,2) =  (v_betaz*tmp3)
        l_eigv(7,2) = -(v_betay*tmp3)
        l_eigv(8,2) = 0._RKIND
        ! Left eigenvector for Alfven wave -
        l_eigv(1,3) = gammaa*tmp2
        l_eigv(2,3) = 0._RKIND
        l_eigv(3,3) = -(v_betaz*tmp2)
        l_eigv(4,3) =  (v_betay*tmp2)
        l_eigv(5,3) = 0._RKIND
        l_eigv(6,3) = -(v_betaz*tmp3)
        l_eigv(7,3) =  (v_betay*tmp3)
        l_eigv(8,3) = 0._RKIND

        tmp2 = v_c_af*v_sqrt_rho_af
        tmp3 = v_betay*sign_bn_af
        tmp4 = v_betaz*sign_bn_af
        tmp5 = v_alphas*gm1*vv_a/2._RKIND
        tmp6 = tmp1*v_alphas
        tmp7 = tmp1*v_alphaf

        ! Left eigenvector for Slow magnetosonic wave +
        l_eigv(1,4) = tmp1*(tmp5-gammas)
        l_eigv(2,4) = tmp6*(-wa_un*gm1+v_cs_af)
        l_eigv(3,4) = -tmp6*gm1*wa_ut1 + tmp7*v_cf_af*tmp3
        l_eigv(4,4) = -tmp6*gm1*wa_ut2 + tmp7*v_cf_af*tmp4
        l_eigv(5,4) = -wa_bn*tmp6*gm1
        l_eigv(6,4) = -tmp7*v_betay*tmp2 - gm1*wa_bt1*tmp6
        l_eigv(7,4) = -tmp7*v_betaz*tmp2 - gm1*wa_bt2*tmp6
        l_eigv(8,4) =  tmp6*gm1
        ! Left eigenvector for Slow magnetosonic wave -
        l_eigv(1,6) = tmp1*(tmp5+gammas)
        l_eigv(2,6) =  tmp6*(-wa_un*gm1-v_cs_af)
        l_eigv(3,6) = -tmp6*gm1*wa_ut1 - tmp7*v_cf_af*tmp3
        l_eigv(4,6) = -tmp6*gm1*wa_ut2 - tmp7*v_cf_af*tmp4
        l_eigv(5,6) = l_eigv(5,4)
        l_eigv(6,6) = l_eigv(6,4)
        l_eigv(7,6) = l_eigv(7,4)
        l_eigv(8,6) = l_eigv(8,4)

        if (choice.eq.0) then
          tmp5 = v_alphaf*gm1*vv_a/2._RKIND
          ! Left eigenvector for Fast magnetosonic wave +
          l_eigv(1,5) = tmp1*(tmp5-gammaf)
          l_eigv(2,5) =  tmp7*(-wa_un*gm1+v_cf_af)
          l_eigv(3,5) = -tmp7*gm1*wa_ut1 - tmp6*v_cs_af*tmp3
          l_eigv(4,5) = -tmp7*gm1*wa_ut2 - tmp6*v_cs_af*tmp4
          l_eigv(5,5) = -tmp7*gm1*wa_bn
          l_eigv(6,5) =  tmp6*v_betay*tmp2 - gm1*wa_bt1*tmp7
          l_eigv(7,5) =  tmp6*v_betaz*tmp2 - gm1*wa_bt2*tmp7
          l_eigv(8,5) =  tmp7*gm1
          ! Left eigenvector for fast magnetosonic wave -
          l_eigv(1,7) = tmp1*(tmp5+gammaf)
          l_eigv(2,7) =  tmp7*(-wa_un*gm1-v_cf_af)
          l_eigv(3,7) = -tmp7*gm1*wa_ut1 + tmp6*v_cs_af*tmp3
          l_eigv(4,7) = -tmp7*gm1*wa_ut2 + tmp6*v_cs_af*tmp4
          l_eigv(5,7) = l_eigv(5,5)
          l_eigv(6,7) = l_eigv(6,5)
          l_eigv(7,7) = l_eigv(7,5)
          l_eigv(8,7) = l_eigv(8,5)
        end if
c
c$$$c...  added the eight wave system

        ! Left eigenvector for Divergence wave
        l_eigv(1,8) = 0._RKIND
        l_eigv(2,8) = 0._RKIND
        l_eigv(3,8) = 0._RKIND
        l_eigv(4,8) = 0._RKIND
        l_eigv(5,8) = 1._RKIND
        l_eigv(6,8) = 0._RKIND
        l_eigv(7,8) = 0._RKIND
        l_eigv(8,8) = 0._RKIND

        ! Right eigenvector for Entropy wave
        r_eigv(1,1) = 1._RKIND
        r_eigv(1,2) = wa_un
        r_eigv(1,3) = wa_ut1
        r_eigv(1,4) = wa_ut2
        r_eigv(1,6) = 0._RKIND
        r_eigv(1,7) = 0._RKIND
        r_eigv(1,8) = 0.5_RKIND*vv_a

        tmp1 = sqhalf
        tmp5 = tmp2*(wa_bt1*v_betay+wa_bt2*v_betaz)
        tmp2 = rho_a*vv_a*0.5_RKIND + v_c_af2*rho_a/gm1
        tmp6 = -gammaa*rho_a*tmp1
        tmp7 = gammab*tmp1
        ! Right eigenvector for Alfven wave +
        r_eigv(2,1) = 0._RKIND
        r_eigv(2,2) = 0._RKIND
        r_eigv(2,3) = -v_betaz*rho_a*tmp1
        r_eigv(2,4) =  v_betay*rho_a*tmp1
        r_eigv(2,6) =  v_betaz*v_sqrt_rho_af*tmp1
        r_eigv(2,7) = -v_betay*v_sqrt_rho_af*tmp1
        r_eigv(2,8) =  tmp6 + tmp7
        ! Right eigenvector for Alfven wave -
        r_eigv(3,3) =  r_eigv(2,3)
        r_eigv(3,4) =  r_eigv(2,4)
        r_eigv(3,6) = -r_eigv(2,6)
        r_eigv(3,7) = -r_eigv(2,7)
        r_eigv(3,1) = 0._RKIND
        r_eigv(3,2) = 0._RKIND
        r_eigv(3,8) =  tmp6 - tmp7

        tmp6 = tmp2
        tmp2 = v_alphas*tmp2 - v_alphaf*tmp5
        tmp5 = v_alphaf*tmp6 + v_alphas*tmp5

        tmp6 = v_c_af*v_sqrt_rho_af
        tmp7 = -v_alphaf*tmp6
        tmp8 =  v_alphas*tmp6
        tmp1 = rho_a*v_alphas
        tmp6 = rho_a*v_alphaf
        gammas = gammas*rho_a
        ! Right eigenvector for Slow magnetosonic wave+
        r_eigv(4,1) = tmp1
        r_eigv(4,2) = tmp1*(wa_un+v_cs_af)
        r_eigv(4,3) = tmp1*wa_ut1 + tmp6*v_cf_af*tmp3
        r_eigv(4,4) = tmp1*wa_ut2 + tmp6*v_cf_af*tmp4
        r_eigv(4,6) = tmp7*v_betay
        r_eigv(4,7) = tmp7*v_betaz
        r_eigv(4,8) = tmp2 + gammas
        ! Right eigenvector for Slow magnetosonic wave-
        r_eigv(6,6) = r_eigv(4,6)
        r_eigv(6,7) = r_eigv(4,7)
        r_eigv(6,1) = tmp1
        r_eigv(6,2) = tmp1*(wa_un-v_cs_af)
        r_eigv(6,3) = tmp1*wa_ut1 - tmp6*v_cf_af*tmp3
        r_eigv(6,4) = tmp1*wa_ut2 - tmp6*v_cf_af*tmp4
        r_eigv(6,8) = tmp2 - gammas

        if (choice.eq.0) then
          gammaf = gammaf*rho_a
          ! Right eigenvector for Fast magnetosonic wave+
          r_eigv(5,1) = tmp6
          r_eigv(5,2) = tmp6*(wa_un+v_cf_af)
          r_eigv(5,3) = tmp6*wa_ut1 - tmp1*v_cs_af*tmp3
          r_eigv(5,4) = tmp6*wa_ut2 - tmp1*v_cs_af*tmp4
          r_eigv(5,6) = tmp8*v_betay
          r_eigv(5,7) = tmp8*v_betaz
          r_eigv(5,8) = tmp5 + gammaf
          ! Right eigenvector for Fast magnetosonic wave-
          r_eigv(7,6) = r_eigv(5,6)
          r_eigv(7,7) = r_eigv(5,7)
          r_eigv(7,1) = tmp6
          r_eigv(7,2) = tmp6*(wa_un-v_cf_af)
          r_eigv(7,3) = tmp6*wa_ut1 + tmp1*v_cs_af*tmp3
          r_eigv(7,4) = tmp6*wa_ut2 + tmp1*v_cs_af*tmp4
          r_eigv(7,8) = tmp5 - gammaf
        end if
c
c...  added the eight wave system
        r_eigv(1,5) =0._RKIND
        r_eigv(2,5) =0._RKIND
        r_eigv(3,5) =0._RKIND
        r_eigv(4,5) =0._RKIND
        r_eigv(5,5) =0._RKIND
        r_eigv(6,5) =0._RKIND
        r_eigv(7,5) =0._RKIND

        ! Right eigenvector for Divergence wave
        r_eigv(8,1) = 0._RKIND
        r_eigv(8,2) = 0._RKIND
        r_eigv(8,3) = 0._RKIND
        r_eigv(8,4) = 0._RKIND
        r_eigv(8,5) = 1._RKIND
        r_eigv(8,6) = 0._RKIND
        r_eigv(8,7) = 0._RKIND
        r_eigv(8,8) = wa_bn

        return
      end

c=======================================================================
c     Routine: calc_eigvN_mhd
c
c     Purpose:
c       Compute the 8-wave ideal MHD eigensystem in modified-entropy
c       formulation for calc_fluxAIN_mhd in Enzo's dual-energy MHD
c       solver (pde1dsolver_mhd.F).
c
c     Governing Equations & Formulation:
c       Uses the face-aligned primitive/entropy state
c         (rho, u_n, u_t1, u_t2, B_n, B_t1, B_t2, S),
c       with modified entropy S = p / rho^(gamma - 1) and Heaviside-
c       Lorentz magnetic units (no 4*pi factor; p_mag = 0.5*B^2).
c       Parameter choice selects the output subset:
c         choice = 1 : fast magnetosonic speeds v_eig(5), v_eig(7) only
c         choice = 2 : all eigenvalues, non-fast left eigenvectors, and
c                      non-fast entries of r_eigv(8, :) for HLLEM
c         choice = 0 : full 8-wave left eigenvectors and r_eigv(8, :)
c       Note: l_eigv(wave, comp) stores row-major left eigenvectors
c       (transposed relative to calc_eigv_mhd). Only row 8 of r_eigv
c       (the entropy component) is populated because calc_fluxAIN_mhd
c       reconstructs only the scalar entropy flux. csmin is accepted
c       for interface parity with calc_eigv_mhd but is unused here.
c
c     Algorithm:
c       Step 1: Compute fast, Alfven, and slow wave speeds (with
c               velocity-proportional sound-speed floor wpar = 1e-4).
c       Step 2: Evaluate Brio-Wu normalization weights (alpha_f/s,
c               beta_y/z) with sqhalf degeneracy fallbacks.
c       Step 3: Populate acoustic, Alfven, and entropy left
c               eigenvectors in l_eigv(1:7, :).
c       Step 4: Add the 8th Powell divergence wave (B_n) and populate
c               the entropy row r_eigv(8, 1:8) of the right matrix.
c
c     Units, Residency, & Invariants:
c       All quantities are in code units. rhoag = rho_a^gamma and
c       rhoagm1 = rho_a^(gamma - 1). Thread-safe aside from the legacy
c       threadprivate /printff/ common block.
c=======================================================================
      subroutine calc_eigvN_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &     wa_bt1, wa_bt2,pre_a,rhoag,gamma,v_eig,l_eigv,r_eigv,
     $     v_c_af, csmin, choice)
        implicit none
#include "fortran_types.def"
        integer(kind=4) choice
        R_PREC wa_un, wa_ut1,wa_ut2, wa_bn, wa_bt1, wa_bt2, rho_a, pre_a
        R_PREC l_eigv(8,8), r_eigv(8,8), v_eig(8), gamma
        R_PREC rho_a_inv, bb_a, vv_a, v_c_af, v_a_af,
     &       v_cf_af, v_cs_af,csmin
        R_PREC v_tmp1, v_alphaf, v_alphas, v_betay, v_betaz, tmp1
        R_PREC v_sqrt_rho_af
        R_PREC gm1, sign_bn_af, tmp2, tmp3, tmp4, tmp5
        R_PREC tmp6,tmp7,rc2, rhoag, rhoagm1
        R_PREC sign, gammaf, gammas, gammaa,wpar,sqhalf
        integer(kind=4) i
        integer(kind=4) printflag
        common /printff/printflag
!$omp threadprivate(/printff/)

        sqhalf = 0.7071067811865475244_RKIND
        gm1 = gamma - 1._RKIND
        rho_a_inv = 1._RKIND/rho_a
        bb_a = wa_bn*wa_bn + wa_bt1*wa_bt1 + wa_bt2*wa_bt2
        rhoagm1 = rhoag/rho_a
        v_c_af = gamma*pre_a*rho_a_inv
        v_a_af = wa_bn*wa_bn*rho_a_inv
        tmp2   = v_c_af + bb_a*rho_a_inv ! a^2 + b^2
        tmp3   = max(0._RKIND, tmp2*tmp2 - 4._RKIND*v_c_af*v_a_af)
        tmp3   = sqrt(tmp3)
        v_cf_af = sqrt(0.5_RKIND*(tmp2+tmp3))
        v_c_af  = sqrt(v_c_af)
        wpar = 1.0e-4_RKIND
        v_c_af  = max(v_c_af,max(abs(wa_un),abs(wa_ut1),
     $       abs(wa_ut2))*wpar)
        v_cf_af = max(v_cf_af, v_c_af)
c     Step 1: Fast magnetosonic eigenvalues (early return for choice=1).
        v_eig(5) = wa_un + v_cf_af
        v_eig(7) = wa_un - v_cf_af

        if (choice.eq.1) return

        sign_bn_af = sign(1._RKIND,wa_bn)
        v_eig(1) = wa_un
        v_eig(8) = wa_un
        v_a_af   = sign_bn_af*sqrt(v_a_af)
        v_eig(2) = wa_un + v_a_af
        v_eig(3) = wa_un - v_a_af
        v_cs_af  = max(0._RKIND,0.5_RKIND*(tmp2-tmp3))
        v_cs_af  = sqrt(v_cs_af)
        v_cs_af  = min(v_cs_af, v_c_af)
        v_eig(4) = wa_un + v_cs_af
        v_eig(6) = wa_un - v_cs_af

        vv_a = wa_un*wa_un + wa_ut1*wa_ut1 + wa_ut2*wa_ut2
c     Step 2: Brio-Wu scaling weights (alpha_f/s, beta_y/z).
        v_tmp1 = sqrt(wa_bt1*wa_bt1+wa_bt2*wa_bt2)
        if (v_tmp1.gt.0._RKIND) then
          v_betay = wa_bt1/v_tmp1
          v_betaz = wa_bt2/v_tmp1
        else
          v_betay = sqhalf
          v_betaz = sqhalf
        end if

        tmp3 = v_cf_af*v_cf_af - v_cs_af*v_cs_af
        if (tmp3 .gt. 0._RKIND) then
          v_alphaf = (v_c_af**2-v_cs_af*v_cs_af)/tmp3
        else
          v_alphaf = sqhalf
        end if
        v_alphas = 1._RKIND - v_alphaf

        v_alphaf = sqrt(v_alphaf)
        v_alphas = sqrt(v_alphas)

        v_sqrt_rho_af = sqrt(rho_a)
c     Step 3: Left eigenvectors in entropy-variable layout l_eigv(i, j).
        rc2 = 1_RKIND/(v_c_af*v_c_af)
        tmp1 = 1._RKIND/(2._RKIND*rho_a*v_c_af*v_c_af)
        tmp2 = 1._RKIND/(sqrt(2._RKIND)*rho_a)
        tmp3 = 1._RKIND/(v_sqrt_rho_af*sqrt(2._RKIND))
        tmp4 = sign_bn_af*(wa_ut1*v_betay+wa_ut2*v_betaz)
        gammaf = v_alphaf*wa_un*v_cf_af - v_alphas*v_cs_af*tmp4
        gammaa = v_betaz*wa_ut1 - v_betay*wa_ut2
        gammas = v_alphas*v_cs_af*wa_un + v_alphaf*v_cf_af*tmp4


        ! Left eigenvector for Entropy wave
        l_eigv(1,1) = 1._RKIND-rc2*gm1*pre_a/rho_a
        l_eigv(1,2) = 0._RKIND
        l_eigv(1,3) = 0._RKIND
        l_eigv(1,4) = 0._RKIND
        l_eigv(1,6) = 0._RKIND
        l_eigv(1,7) = 0._RKIND
        l_eigv(1,8) = -rc2*rhoagm1
        ! Left eigenvector for Alfven wave +
        l_eigv(2,1) = gammaa*tmp2
        l_eigv(2,2) = 0._RKIND
        l_eigv(2,3) = -(v_betaz*tmp2)
        l_eigv(2,4) =  (v_betay*tmp2)
        l_eigv(2,6) =  (v_betaz*tmp3)
        l_eigv(2,7) = -(v_betay*tmp3)
        l_eigv(2,8) = 0._RKIND
        ! Left eigenvector for Alfven wave -
        l_eigv(3,1) = gammaa*tmp2
        l_eigv(3,2) = 0._RKIND
        l_eigv(3,3) = -(v_betaz*tmp2)
        l_eigv(3,4) =  (v_betay*tmp2)
        l_eigv(3,6) = -(v_betaz*tmp3)
        l_eigv(3,7) =  (v_betay*tmp3)
        l_eigv(3,8) = 0._RKIND

        tmp2 = v_c_af*v_sqrt_rho_af
        tmp3 = v_betay*sign_bn_af
        tmp4 = v_betaz*sign_bn_af
        tmp5 = v_alphas*gm1*pre_a/rho_a
        tmp6 = tmp1*v_alphas
        tmp7 = tmp1*v_alphaf

        ! Left eigenvector for Slow magnetosonic wave +
        l_eigv(4,1) =  tmp1*(tmp5-gammas)
        l_eigv(4,2) =  tmp6*v_cs_af
        l_eigv(4,3) =  tmp7*v_cf_af*tmp3
        l_eigv(4,4) =  tmp7*v_cf_af*tmp4
        l_eigv(4,6) = -tmp7*v_betay*tmp2
        l_eigv(4,7) = -tmp7*v_betaz*tmp2
        l_eigv(4,8) =  tmp6*rhoagm1
        ! Left eigenvector for Slow magnetosonic wave -
        l_eigv(6,1) =   tmp1*(tmp5+gammas)
        l_eigv(6,2) = - tmp6*v_cs_af
        l_eigv(6,3) = - tmp7*v_cf_af*tmp3
        l_eigv(6,4) = - tmp7*v_cf_af*tmp4
        l_eigv(6,6) =   l_eigv(4,6)
        l_eigv(6,7) =   l_eigv(4,7)
        l_eigv(6,8) =   l_eigv(4,8)

        if (choice.eq.0) then
          tmp5 = v_alphaf*gm1*pre_a/rho_a
          ! Left eigenvector for Fast magnetosonic wave +
          l_eigv(5,1) =   tmp1*(tmp5-gammaf)
          l_eigv(5,2) =   tmp7*v_cf_af
          l_eigv(5,3) = - tmp6*v_cs_af*tmp3
          l_eigv(5,4) = - tmp6*v_cs_af*tmp4
          l_eigv(5,6) =   tmp6*tmp2*v_betay
          l_eigv(5,7) =   tmp6*tmp2*v_betaz
          l_eigv(5,8) =   tmp7*rhoagm1
          ! Left eigenvector for fast magnetosonic wave -
          l_eigv(7,1) =  tmp1*(tmp5+gammaf)
          l_eigv(7,2) = -tmp7*v_cf_af
          l_eigv(7,3) =  tmp6*v_cs_af*tmp3
          l_eigv(7,4) =  tmp6*v_cs_af*tmp4
          l_eigv(7,6) = l_eigv(5,6)
          l_eigv(7,7) = l_eigv(5,7)
          l_eigv(7,8) = l_eigv(5,8)
        end if
c     Step 4: Add divergence wave (B_n) and entropy row r_eigv(8, 1:8).
        do i = 1, 7
          l_eigv(i,5) = 0._RKIND
        end do
        ! Left eigenvector for Divergence wave
        l_eigv(8,1) = 0._RKIND
        l_eigv(8,2) = 0._RKIND
        l_eigv(8,3) = 0._RKIND
        l_eigv(8,4) = 0._RKIND
        l_eigv(8,5) = 1._RKIND
        l_eigv(8,6) = 0._RKIND
        l_eigv(8,7) = 0._RKIND
        l_eigv(8,8) = 0._RKIND
        ! Right eigenvector for Entropy wave
        tmp1 = - gm1*pre_a/rhoag
        tmp2 = 1._RKIND/rhoagm1
        r_eigv(8,1) = tmp1
        ! Right eigenvector for Alfven wave +
        r_eigv(8,2) =  0._RKIND
        ! Right eigenvector for Alfven wave -
        r_eigv(8,3) =  0._RKIND

        tmp3 = rho_a*v_alphas
        tmp4 = gamma*pre_a*v_alphas

        tmp5 = tmp1*tmp3 + tmp2*tmp4
        ! Right eigenvector for Slow magnetosonic wave+
        r_eigv(8,4) = tmp5
        ! Right eigenvector for Slow magnetosonic wave-
        r_eigv(8,6) = tmp5

        if (choice.eq.0) then
          tmp3 = rho_a*v_alphaf
          tmp4 = gamma*pre_a*v_alphaf
          tmp5 = tmp1*tmp3 + tmp2*tmp4
          ! Right eigenvector for Fast magnetosonic wave+
          r_eigv(8,5) = tmp5
          ! Right eigenvector for Fast magnetosonic wave-
          r_eigv(8,7) = tmp5
        end if
        ! Right eigenvector for Divergence wave
        r_eigv(8,8) = 0._RKIND

        return
      end

c=======================================================================
c     Routine: calc_fluxAI_mhd
c
c     Purpose:
c       Compute the 8-component ideal MHD numerical interface flux and
c       maximum wave speed cmax for one 1D sweep direction (index =
c       1, 2, or 3 for x, y, or z) in pde1dsolver_mhd.F.
c
c     Governing Equations & Flux Selectors:
c       Solves the 8-wave ideal MHD Riemann problem in Heaviside-Lorentz
c       magnetic units (p_mag = 0.5*B^2, no 4*pi factor) from lab-order
c       primitive states wl/wr = (rho, u_x, u_y, u_z, B_x, B_y, B_z, p).
c       Selector imeth chooses the approximate Riemann solver:
c         imeth < 2 : two-wave HLLE flux
c         imeth = 2 : Batten three-state MHD HLLC flux (contact wave am
c                     and HLL-averaged star B field with delB term)
c         imeth = 3 : HLLEM (HLLE plus anti-diffusion on non-fast waves)
c         imeth = 4 : 8-wave Roe flux with Harten-Hyman entropy fix
c         imeth > 4 : Roe flux with HLLE positivity fallback (ihll = 1)
c       Isothermal calls (|gamma - 1| <= 1e-12) omit p/(gamma - 1) from
c       total energy. cmax uses the mean-state speed |wa_un| + v_cf_af.
c
c     Algorithm:
c       Step 1: Cyclically permute L/R velocities and magnetic fields
c               into face-aligned (n, t1, t2) order.
c       Step 2: Compute L/R magnetosonic speeds (floored by csmin),
c               total energies, rotated fluxes, and jump vector del_u.
c       Step 3: Form arithmetic-mean state and call calc_eigv_mhd.
c       Step 4: Evaluate HLL/HLLC flux (imeth < 4) and optional HLLEM
c               anti-diffusion (imeth = 3); jump to Step 6.
c       Step 5: Apply Harten-Hyman entropy fix on acoustic eigenvalues,
c               evaluate Roe flux, and check star-state positivity.
c       Step 6: Inverse-permute flux(2:4) and flux(5:7) to lab order.
c
c     Units, Residency, & Invariants:
c       All inputs and outputs are in code units. In imeth = 2, pre_l
c       and pre_r are overwritten with total pressure p + 0.5*B^2.
c       Thread-safe aside from threadprivate /printff/.
c=======================================================================
      subroutine calc_fluxAI_mhd(gamma,wl,wr,flux,cmax,index,imeth
     $     ,csmin)
        implicit none
#include "fortran_types.def"
        integer(kind=4) index, imeth
        R_PREC gamma,wl(8),wr(8),flux(8),cmax
c
c...  local variable
        R_PREC wl_un, wr_un, wa_un, wl_ut1,wr_ut1,wa_ut1,wl_ut2,
     &       wr_ut2, wa_ut2,csmin
        R_PREC wl_bn, wr_bn, wa_bn, wl_bt1, wr_bt1, wa_bt1,
     &       wl_bt2, wr_bt2, wa_bt2
        R_PREC rho_l_inv, rho_r_inv, bb_l, bb_r, vv_l, vv_r
        R_PREC v_c_lf, v_c_rf, v_c_af, v_a_lf, v_a_rf,
     &         v_E_lf, v_E_rf, v_cf_lf, v_cf_rf, v_cs_lf, v_cs_rf
        R_PREC flux_l(8), flux_r(8), del_u(8), half
        R_PREC v_eig(8), gm1, l_eigv(8,8), r_eigv(8,8), alpha(8), sign
        R_PREC rho_l, rho_r, rho_a, pre_l, pre_r, pre_a, pre
        R_PREC ammx, ampx, am, am1, am2, am2_inv, am12, tmp1, B_hll
        R_PREC su(8), ustatel(8), ustater(8),flux1,delta1, delta2,ubar
        R_PREC delB, v_hll, w_hll, bt1_hll, bt2_hll, apmx, v_cf_af
        R_PREC rho_hll, mu_hll, mv_hll, mw_hll, B2, BxBy, BxBz, Bbv
        integer(kind=4) i,j, ihll
        integer(kind=4) printflag
        common /printff/printflag
!$omp threadprivate(/printff/)
        data half/0.5_RKIND/

        gm1 = gamma - 1.0_RKIND
c     Step 1: Permute lab (x,y,z) L/R states to face (n,t1,t2) order.
        if (index.eq. 1) then
c
c...  x-direction
          wl_un  = wl(2)
          wl_ut1 = wl(3)
          wl_ut2 = wl(4)
          wr_un  = wr(2)
          wr_ut1 = wr(3)
          wr_ut2 = wr(4)

          wl_bn  = wl(5)
          wl_bt1 = wl(6)
          wl_bt2 = wl(7)
          wr_bn  = wr(5)
          wr_bt1 = wr(6)
          wr_bt2 = wr(7)
        else if (index.eq.2) then
c
c...  y-direction
          wl_un  = wl(3)
          wl_ut1 = wl(4)
          wl_ut2 = wl(2)
          wr_un  = wr(3)
          wr_ut1 = wr(4)
          wr_ut2 = wr(2)

          wl_bn  = wl(6)
          wl_bt1 = wl(7)
          wl_bt2 = wl(5)
          wr_bn  = wr(6)
          wr_bt1 = wr(7)
          wr_bt2 = wr(5)
        else
c
c...  z-direction
          wl_un  = wl(4)
          wl_ut1 = wl(2)
          wl_ut2 = wl(3)
          wr_un  = wr(4)
          wr_ut1 = wr(2)
          wr_ut2 = wr(3)

          wl_bn  = wl(7)
          wl_bt1 = wl(5)
          wl_bt2 = wl(6)
          wr_bn  = wr(7)
          wr_bt1 = wr(5)
          wr_bt2 = wr(6)
        end if

        rho_r = wr(1)
c     Step 2: Compute L/R magnetosonic speeds (csmin floor) and energy.
        rho_l = wl(1)
        rho_l_inv = 1._RKIND/rho_l
        rho_r_inv = 1._RKIND/rho_r

        pre_l = wl(8)
        pre_r = wr(8)

        bb_l = wl_bn*wl_bn + wl_bt1*wl_bt1 + wl_bt2*wl_bt2
        bb_r = wr_bn*wr_bn + wr_bt1*wr_bt1 + wr_bt2*wr_bt2

        vv_l = wl_un*wl_un + wl_ut1*wl_ut1 + wl_ut2*wl_ut2
        vv_r = wr_un*wr_un + wr_ut1*wr_ut1 + wr_ut2*wr_ut2

        v_c_lf = max(csmin,gamma*pre_l*rho_l_inv)
        v_c_rf = max(csmin,gamma*pre_r*rho_r_inv)

        v_a_lf = wl_bn*wl_bn*rho_l_inv
        v_a_rf = wr_bn*wr_bn*rho_r_inv

        v_E_lf  = v_c_lf + bb_l*rho_l_inv
        v_cf_lf = max(0._RKIND, v_E_lf*v_E_lf - 4._RKIND*v_c_lf*v_a_lf)
        v_E_rf  = v_c_rf + bb_r*rho_r_inv
        v_cf_rf = max(0._RKIND, v_E_rf*v_E_rf - 4._RKIND*v_c_rf*v_a_rf)

        v_cf_lf = sqrt(v_cf_lf)
        v_cf_rf = sqrt(v_cf_rf)

        v_cs_lf = max(0._RKIND,half*(v_E_lf-v_cf_lf))
        v_cs_rf = max(0._RKIND,half*(v_E_rf-v_cf_rf))
        v_cs_lf = sqrt(v_cs_lf)
        v_cs_rf = sqrt(v_cs_rf)

        v_cf_lf = sqrt(half*(v_E_lf+v_cf_lf))
        v_cf_rf = sqrt(half*(v_E_rf+v_cf_rf))

        v_c_lf = sqrt(v_c_lf)
        v_c_rf = sqrt(v_c_rf)

        v_cs_lf = min(v_cs_lf, v_c_lf)
        v_cs_rf = min(v_cs_rf, v_c_rf)
        v_cf_lf = max(v_cf_lf, v_c_lf)
        v_cf_rf = max(v_cf_rf, v_c_rf)

        if (abs(gm1).gt.1e-12) then
          v_E_rf = pre_r/gm1 + half*rho_r*vv_r + half*bb_r
          v_E_lf = pre_l/gm1 + half*rho_l*vv_l + half*bb_l
        else
          v_E_rf = half*rho_r*vv_r + half*bb_r
          v_E_lf = half*rho_l*vv_l + half*bb_l
        end if
c     Compute face-aligned L/R fluxes (calc_flux1_mhd keeps (n,t1,t2)).
        call calc_flux1_mhd(8,wl,v_E_lf,flux_l,index)
        call calc_flux1_mhd(8,wr,v_E_rf,flux_r,index)
c
c...  state delta
        ustatel(1) = rho_l
        ustatel(2) = rho_l * wl_un
        ustatel(3) = rho_l * wl_ut1
        ustatel(4) = rho_l * wl_ut2
        ustatel(5) = wl_bn
        ustatel(6) = wl_bt1
        ustatel(7) = wl_bt2
        ustatel(8) = v_E_lf

        ustater(1) = rho_r
        ustater(2) = rho_r * wr_un
        ustater(3) = rho_r * wr_ut1
        ustater(4) = rho_r * wr_ut2
        ustater(5) = wr_bn
        ustater(6) = wr_bt1
        ustater(7) = wr_bt2
        ustater(8) = v_E_rf

        do i = 1, 8
          del_u(i) = ustater(i) - ustatel(i)
        end do
c     Step 3: Arithmetic-mean state and 8-wave eigensystem evaluation.
        rho_a =  half*(rho_l + rho_r)
        wa_un =  half*(wl_un + wr_un)
        wa_ut1 = half*(wl_ut1 + wr_ut1)
        wa_ut2 = half*(wl_ut2 + wr_ut2)
        wa_bn =  half*(wl_bn + wr_bn)
        wa_bt1 = half*(wl_bt1 + wr_bt1)
        wa_bt2 = half*(wl_bt2 + wr_bt2)
        pre_a  = half*(pre_l + pre_r)
c
c...  calculate the eigenvalue and eigenvector at interface.
        if (imeth.lt.3) then
          call calc_eigv_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &         wa_bt1, wa_bt2,pre_a, gamma, v_eig, l_eigv,r_eigv,
     &         v_c_af, v_cf_af, csmin, 1)
        else if (imeth.eq.3) then
          call calc_eigv_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &         wa_bt1, wa_bt2,pre_a, gamma, v_eig, l_eigv,r_eigv,
     &         v_c_af, v_cf_af, csmin, 2)
        else
          call calc_eigv_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &         wa_bt1, wa_bt2,pre_a, gamma, v_eig, l_eigv,r_eigv,
     &         v_c_af, v_cf_af, csmin, 0)
        end if
c
c...  maximum speed--------------???------------------------
c      cmax = max(abs(wl_un)+v_cf_lf, abs(wr_un)+v_cf_rf)
c-----------------------------------------------------------
        cmax = abs(wa_un) + v_cf_af

        if (imeth.lt.4) then
c     Step 4: Two-wave HLLE or Batten three-state HLLC flux (imeth < 4).
          ampx = max(v_eig(5), wr_un + v_cf_rf)
          ammx = min(v_eig(7), wl_un - v_cf_lf)

          if(ammx.ge.0._RKIND) then
            do i = 1, 8
              flux(i) = flux_l(i)
            end do
          else if (ampx.le.0._RKIND) then
            do i = 1, 8
              flux(i) = flux_r(i)
            end do
          else
            if (imeth.eq.2) then ! HLLC family
c
c...  three states HLLC family, Barten's algorithm
              pre_r = pre_r + 0.5_RKIND*bb_r
              pre_l = pre_l + 0.5_RKIND*bb_l
              apmx = ampx - ammx
              mu_hll = (ampx*ustater(2) - ammx*ustatel(2) + flux_l(2)-
     &             flux_r(2))/apmx
              mv_hll = (ampx*ustater(3) - ammx*ustatel(3) + flux_l(3)-
     &             flux_r(3))/apmx
              mw_hll = (ampx*ustater(4) - ammx*ustatel(4) + flux_l(4)-
     &             flux_r(4))/apmx
              rho_hll = (ampx*rho_r - ammx * rho_l + flux_l(1)-
     &             flux_r(1))/apmx

              am    = mu_hll/rho_hll
              v_hll = mv_hll/rho_hll
              w_hll = mw_hll/rho_hll

              delB = - (wr_bn-wl_bn)/apmx

              B_hll   = (ampx * wr_bn - ammx * wl_bn)/apmx + am*delB
              B2 = B_hll*B_hll
              Bt1_hll = (ampx*wr_bt1  - ammx * wl_bt1 + flux_l(6)-
     &             flux_r(6))/apmx + v_hll*delB
              Bt2_hll = (ampx*wr_bt2  - ammx * wl_bt2 + flux_l(7)-
     &             flux_r(7))/apmx + w_hll*delB
c
c...  middle state of the magnetic fields
              su(5) = B_hll
              su(6) = Bt1_hll
              su(7) = Bt2_hll
              BxBy = B_hll * Bt1_hll
              BxBz = B_hll * Bt2_hll
              Bbv  = B_hll*(am*B_hll + v_hll*Bt1_hll + w_hll*Bt2_hll)

              if (am .ge.0._RKIND) then
c
c...  calculate the middle state ul*
                am1 = ammx - wl_un
                am2 = ammx - am
                am2_inv = 1._RKIND/am2
                tmp1 = rho_l*am1
                pre  = tmp1*(am - wl_un) + pre_l + B2 - wl_bn*wl_bn

                am12 = am1*am2_inv
                su(1) = am12 * rho_l
                su(2) = su(1)*am
                su(3) = am12*ustatel(3)- (BxBy-wl_bn*wl_bt1)*am2_inv
                su(4) = am12*ustatel(4)- (BxBz-wl_bn*wl_bt2)*am2_inv
                su(8) = am12*ustatel(8)+ (pre*am-pre_l*wl_un)*am2_inv
     &               - (Bbv - wl_bn*(wl_bn*wl_un + wl_bt1*wl_ut1 +
     $               wl_bt2*wl_ut2)) * am2_inv
                do i = 1, 8
                  flux(i) = flux_l(i) + ammx*(su(i) - ustatel(i))
                end do
              else
c
c...  calculate the middle state ur*
                am1 = ampx - wr_un
                am2 = ampx - am
                am2_inv = 1._RKIND/am2
                tmp1 = rho_r*am1
                pre  = tmp1*(am - wr_un) + pre_r+ B2 - wr_bn*wr_bn

                am12 = am1*am2_inv
                su(1) = rho_r * am12
                su(2) = su(1)*am
                su(3) = am12*ustater(3)- (BxBy-wr_bn*wr_bt1)*am2_inv
                su(4) = am12*ustater(4)- (BxBz-wr_bn*wr_bt2)*am2_inv
                su(8) = am12*ustater(8)+ (pre*am-pre_r*wr_un)*am2_inv
     &               - (Bbv - wr_bn*(wr_bn*wr_un + wr_bt1*wr_ut1 +
     $               wr_bt2*wr_ut2))*am2_inv
                do i = 1, 8
                  flux(i) = flux_r(i) + ampx*(su(i) - ustater(i))
                end do
              end if           ! if (am)
            else
              do i = 1, 8
                flux(i) = (ampx*flux_l(i) - ammx*flux_r(i) +
     &               ampx*ammx*del_u(i))/(ampx - ammx)
              end do
            end if              ! if (imeth)
          end if                 ! if (ammx < 0 < ampx)
        end if

        if (imeth .lt. 3) goto 99
        if (imeth .eq. 3) then
c     HLLEM anti-diffusion for non-fast waves (i /= 5, 7) in subsonic zone.
          if (ammx .lt. 0._RKIND .and. ampx .gt. 0._RKIND) then
            tmp1 = v_c_af
            delta1 = (ampx*ammx)/(ampx - ammx)
            do i = 1, 8
              if (i.ne.5.and.i.ne.7) then
                delta2 = 0._RKIND
                do j = 1, 8
                  delta2 = delta2 + l_eigv(j,i)*del_u(j)
                end do
                ubar = half*(ampx+ammx) ! HLLEM method
                alpha(i) = delta1*delta2*(tmp1/(tmp1+abs(ubar)))
              end if
            end do
            do i = 1, 8
              flux1 = 0._RKIND
              do j = 1, 8
                if (j.ne.5.and.j.ne.7) then
                  flux1 = flux1 + alpha(j)*r_eigv(j,i)
                end if
              end do
              flux(i) = flux(i) - flux1
            end do
          end if
          goto 99
        end if

c     Step 5: Harten-Hyman entropy fix on slow/fast waves before Roe flux.
        tmp1 = (wr_un+v_cs_rf) - (wl_un+v_cs_lf)
        tmp1 = max(0._RKIND, 4.0_RKIND*tmp1)
        if (abs(v_eig(4)) .lt. tmp1*half) then
          v_eig(4) = sign(1._RKIND, v_eig(4)) *
     &         (v_eig(4)*v_eig(4)/tmp1 + tmp1*0.25_RKIND)
        end if
        !fast +
        tmp1 = (wr_un+v_cf_rf) - (wl_un+v_cf_lf)
        tmp1 = max(0._RKIND, 4._RKIND*tmp1)
        if (abs(v_eig(5)) .lt. tmp1*half) then
          v_eig(5) = sign(1._RKIND, v_eig(5)) *
     &         (v_eig(5)*v_eig(5)/tmp1 + tmp1*0.25_RKIND)
        end if
        !Slow -
        tmp1 = (wr_un-v_cs_rf) - (wl_un-v_cs_lf)
        tmp1 = max(0._RKIND, 4._RKIND*tmp1)
        if (abs(v_eig(6)) .lt. tmp1*half) then
          v_eig(6) = sign(1._RKIND, v_eig(6)) *
     &         (v_eig(6)*v_eig(6)/tmp1 + tmp1*0.25_RKIND)
        end if
        !fast -
        tmp1 = (wr_un-v_cf_rf) - (wl_un-v_cf_lf)
        tmp1 = max(0._RKIND, 4._RKIND*tmp1)
        if (abs(v_eig(7)) .lt. tmp1*half) then
          v_eig(7) = sign(1._RKIND, v_eig(7)) *
     &         (v_eig(7)*v_eig(7)/tmp1 + tmp1*0.25_RKIND)
        end if

        !Divergence
        v_eig(8) = v_eig(1)
        !\
        ! Alphas (elemental wave strengths)
        !/
        do i = 1, 8
          alpha(i) = 0._RKIND
          do j = 1, 8
            alpha(i) = alpha(i) + l_eigv(j,i)*del_u(j)
          end do
          alpha(i) = alpha(i) * abs(v_eig(i))
        end do
        !\
        ! Calculate the Roe Interface fluxes
        !/
        do i = 1, 8
          flux(i) = (flux_l(i)+flux_r(i))
          do j = 1, 8
            flux(i) = flux(i) - alpha(j)*r_eigv(j,i)
          end do
c...  LxF flux
          flux(i) = flux(i)*half
        enddo
c
c...  possible modification for imeth = 4 combined with HLL flux
        if (imeth.gt.4) then
          ampx = max(v_eig(5), wr_un + v_cf_rf)
          ammx = min(v_eig(7), wl_un - v_cf_lf)
          if (ammx .ge. 0) then
            do i = 1, 8
              flux(i) = flux_l(i)
            end do
            goto 99
          else if (ampx .le. 0) then
            do i = 1, 8
              flux(i) = flux_r(i)
            end do
            goto 99
          end if

c     Verify positivity of HLL left/right star density and gas pressure.
          do i = 1, 8
            su(i) = ustatel(i) + (flux(i) - flux_l(i))/ammx
          end do
          ihll = 0
          if (su(1).lt.0) ihll = 1
          if (ihll .eq. 0) then
            pre_l = (su(8) -
     &           0.5_RKIND*(su(2)*su(2)+su(3)*su(3)+su(4)*su(4))/su(1) -
     &           0.5_RKIND*(su(5)*su(5)+su(6)*su(6)+su(7)*su(7)))
            if (pre_l .lt. 0) ihll = 1
          end if
          if (ihll .eq. 0) then
            do i = 1, 8
              su(i) = ustater(i) + (flux(i) - flux_r(i))/ampx
            end do
            if (su(1) .lt. 0) ihll = 1
            if (ihll .eq. 0) then
              pre_r = (su(8) -
     &            0.5_RKIND*(su(2)*su(2)+su(3)*su(3)+su(4)*su(4))/su(1)
     &           -0.5_RKIND*(su(5)*su(5)+su(6)*su(6)+su(7)*su(7)))
              if (pre_r .lt. 0) ihll = 1
            end if
          end if
          if (ihll .eq. 1) then
            do i = 1, 8
              flux(i) = (ampx*flux_l(i) - ammx*flux_r(i) +
     &             ampx*ammx*del_u(i))/(ampx - ammx)
            end do
          end if
        end if
   99   continue
c     Step 6: Inverse-permute flux(2:4) and flux(5:7) back to lab (x,y,z).
        if (index.eq.2) then
          tmp1 = flux(2)
          flux(2) = flux(4)
          flux(4) = flux(3)
          flux(3) = tmp1
          tmp1 = flux(5)
          flux(5) = flux(7)
          flux(7) = flux(6)
          flux(6) = tmp1
        else if (index.eq.3) then
          tmp1 = flux(2)
          flux(2) = flux(3)
          flux(3) = flux(4)
          flux(4) = tmp1
          tmp1 = flux(5)
          flux(5) = flux(6)
          flux(6) = flux(7)
          flux(7) = tmp1
        end if
        return
      end

c=======================================================================
c     Routine: calc_fluxAIN1_mhd
c     Compute the 1D interface flux of modified entropy
c     S = p / rho^(gamma - 1) from lab-order primitive states wl/wr
c     (Heaviside-Lorentz B units, code units) along index (1=x, 2=y,
c     3=z). Uses HLL when iflux=1 or an HLLC-like contact wave am built
c     from total pressure p + 0.5*B^2 otherwise. Note: fast-speed
c     discriminant lacks a max(0, ...) roundoff guard. Thread-safe aside
c     from threadprivate /printff/.
c=======================================================================
      subroutine calc_fluxAIN1_mhd(gamma,wl,wr,flux,index,iflux,csmin)
        implicit none
#include "fortran_types.def"
        integer(kind=4) index,iflux
        R_PREC gamma,wl(8),wr(8),flux,csmin
c
c...  local variable
c
        R_PREC wl_un, wr_un, v_S_lf, v_S_rf, v_cf_lf, v_cf_rf
        R_PREC flux_l, flux_r, bb_l, bb_r, a2r,a2l,c2l,c2r
        R_PREC gm1,pr, pl
        R_PREC ampx, ammx, am
        R_PREC  denr, denl
        integer(kind=4) printflag
        common /printff/printflag
!$omp threadprivate(/printff/)

        gm1 = gamma - 1._RKIND

        denr = wr(1)
        denl = wl(1)

        wl_un = wl(index+1)
        wr_un = wr(index+1)
        bb_l = (wl(5)*wl(5) + wl(6)*wl(6) + wl(7)*wl(7))
        bb_r = (wr(5)*wr(5) + wr(6)*wr(6) + wr(7)*wr(7))

        pr = wr(8)
        pl = wl(8)

        c2l = max(csmin,gamma*pl/denl)
        c2r = max(csmin,gamma*pr/denr)

        a2l = wl(index+4)**2/denl
        a2r = wr(index+4)**2/denr

        v_cf_lf = sqrt(0.5_RKIND*(c2l+bb_l/denl + sqrt((c2l+bb_l/denl)**2
     $       -4._RKIND*c2l*a2l)))
        v_cf_rf = sqrt(0.5_RKIND*(c2r+bb_r/denr + sqrt((c2r+bb_r/denr)**2
     $       -4._RKIND*c2r*a2r)))

        v_S_rf = pr/(denr**gm1)
        v_S_lf = pl/(denl**gm1)
c
c...  calculate flux at right and left interface
c
        flux_l = v_S_lf*wl_un
        flux_r = v_S_rf*wr_un
c.... HLL family flux
        ampx = max(wl_un + v_cf_lf,  wr_un + v_cf_rf)
        ammx = min(wr_un - v_cf_rf,  wl_un - v_cf_lf)
        if (ammx.ge.0._RKIND) then
          flux = flux_l
        else if (ampx.le.0._RKIND) then
          flux = flux_r
        else
          if (iflux.eq.1) then
            flux = (ampx*flux_l - ammx*flux_r +
     &           ampx*ammx*(v_S_rf - v_S_lf))/(ampx - ammx)
          else
            pr = pr + 0.5_RKIND*bb_r
            pl = pl + 0.5_RKIND*bb_l
            am = (pr - pl
     $           + denl*wl_un*(ammx-wl_un)-denr*wr_un*(ampx-wr_un))/
     &           (denl*(ammx-wl_un) - denr*(ampx-wr_un))
            if (am .ge.0._RKIND) then
              flux = am*v_S_lf*(ammx - wl_un)/(ammx - am)
            else
              flux = am*v_S_rf*(ampx - wr_un)/(ampx - am)
            end if              ! if (am)
          end if

        end if
        return
      end
c
c=======================================================================
c     Routine: calc_fluxAIN2_mhd
c     Compute the 1D interface flux of thermal internal energy density
c     e_int = p / (gamma - 1) from lab-order primitive states wl/wr
c     (Heaviside-Lorentz B units, code units) along index (1=x, 2=y,
c     3=z). Identical HLL (iflux=1) / HLLC-like contact logic to
c     calc_fluxAIN1_mhd, but omits an isothermal (gamma = 1) guard and
c     a max(0, ...) roundoff guard in the fast-speed discriminant.
c     Thread-safe aside from threadprivate /printff/.
c=======================================================================
      subroutine calc_fluxAIN2_mhd(gamma,wl,wr,flux,index,iflux,csmin)
        implicit none
#include "fortran_types.def"
        integer(kind=4) index,iflux
        R_PREC gamma,wl(8),wr(8),flux,csmin
c
c...  local variable
c
        R_PREC wl_un, wr_un, v_S_lf, v_S_rf, v_cf_lf, v_cf_rf
        R_PREC flux_l, flux_r, bb_l, bb_r, a2r,a2l,c2l,c2r
        R_PREC gm1,pr, pl
        R_PREC ampx, ammx, am
        R_PREC  denr, denl
        integer(kind=4) printflag
        common /printff/printflag
!$omp threadprivate(/printff/)

        gm1 = gamma - 1._RKIND

        denr = wr(1)
        denl = wl(1)

        wl_un = wl(index+1)
        wr_un = wr(index+1)
        bb_l = (wl(5)*wl(5) + wl(6)*wl(6) + wl(7)*wl(7))
        bb_r = (wr(5)*wr(5) + wr(6)*wr(6) + wr(7)*wr(7))

        pr = wr(8)
        pl = wl(8)

        c2l = max(csmin,gamma*pl/denl)
        c2r = max(csmin,gamma*pr/denr)

        a2l = wl(index+4)**2/denl
        a2r = wr(index+4)**2/denr

        v_cf_lf = sqrt(0.5_RKIND*(c2l+bb_l/denl + sqrt((c2l+bb_l/denl)**2
     $       -4._RKIND*c2l*a2l)))
        v_cf_rf = sqrt(0.5_RKIND*(c2r+bb_r/denr + sqrt((c2r+bb_r/denr)**2
     $       -4._RKIND*c2r*a2r)))

        v_S_rf = pr/gm1
        v_S_lf = pl/gm1
c
c...  calculate flux at right and left interface
c
        flux_l = v_S_lf*wl_un
        flux_r = v_S_rf*wr_un
c.... HLL family flux
        ampx = max(wl_un + v_cf_lf,  wr_un + v_cf_rf)
        ammx = min(wr_un - v_cf_rf,  wl_un - v_cf_lf)
        if (ammx.ge.0._RKIND) then
          flux = flux_l
        else if (ampx.le.0._RKIND) then
          flux = flux_r
        else
          if (iflux.eq.1) then
            flux = (ampx*flux_l - ammx*flux_r +
     &           ampx*ammx*(v_S_rf - v_S_lf))/(ampx - ammx)
          else                   ! HLLC family
            pr = pr + 0.5_RKIND*bb_r
            pl = pl + 0.5_RKIND*bb_l
            am = (pr - pl
     $           + denl*wl_un*(ammx-wl_un)-denr*wr_un*(ampx-wr_un))/
     &           (denl*(ammx-wl_un) - denr*(ampx-wr_un))
            if (am .ge.0._RKIND) then
              flux = am*v_S_lf*(ammx - wl_un)/(ammx - am)
            else
              flux = am*v_S_rf*(ampx - wr_un)/(ampx - am)
            end if              ! if (am)
          end if
        end if
        return
      end
c=======================================================================
c     Routine: calc_fluxAIN_mhd
c
c     Purpose:
c       Compute the 1D interface flux fluxE of modified entropy
c       S = p / rho^(gamma - 1) for Enzo's dual-energy MHD solver
c       (pde1dsolver_mhd.F) using the 8-wave entropy-variable
c       eigensystem from calc_eigvN_mhd.
c
c     Governing Equations & Flux Selectors:
c       Accepts lab-order primitive states wl/wr = (rho, u_x, u_y, u_z,
c       B_x, B_y, B_z, p) in code units (Heaviside-Lorentz B units,
c       p_mag = 0.5*B^2). Selector imeth chooses the flux formula:
c         imeth < 2 : two-wave HLLE entropy flux
c         imeth = 2 : HLLC-like entropy flux via contact speed am
c         imeth = 3 : HLLEM (HLLE plus non-fast anti-diffusion terms)
c         imeth >= 4: 8-wave Roe entropy flux (no entropy fix applied)
c       del_u(1:7) holds conservative jumps (rho, rho*u, B) matching
c       calc_eigvN_mhd's left eigenvectors; del_u(8) holds S_R - S_L.
c       No isothermal (gamma = 1) guard is present.
c
c     Algorithm:
c       Step 1: Cyclically permute L/R states to face (n, t1, t2) order.
c       Step 2: Compute L/R fast speeds (csmin floor) and del_u(1:7).
c       Step 3: Form mean state, entropy states v_S_lf/rf, and invoke
c               calc_eigvN_mhd (choice = 1, 2, or 0).
c       Step 4: Evaluate HLL/HLLC flux (imeth < 4) and optional HLLEM
c               anti-diffusion (imeth = 3); jump to exit.
c       Step 5: Project del_u(1:8) onto l_eigv and assemble Roe fluxE.
c
c     Units, Residency, & Invariants:
c       All quantities are in code units. rhoag = rho_a^gamma and
c       pre_a = 0.5*(S_L + S_R)*rho_a^(gamma - 1). Thread-safe aside
c       from legacy threadprivate /printff/.
c=======================================================================
      subroutine calc_fluxAIN_mhd(gamma,wl,wr,fluxE,index,imeth,csmin)
        implicit none
#include "fortran_types.def"
        integer(kind=4) index, imeth
        R_PREC gamma,wl(8),wr(8),fluxE
c
c...  local variable
        R_PREC wl_un, wr_un, wa_un, wl_ut1,wr_ut1,wa_ut1,wl_ut2,
     &       wr_ut2, wa_ut2,csmin
        R_PREC wl_bn, wr_bn, wa_bn, wl_bt1, wr_bt1, wa_bt1,
     &       wl_bt2, wr_bt2, wa_bt2
        R_PREC rho_l_inv, rho_r_inv, bb_l, bb_r
        R_PREC v_c_lf, v_c_rf, v_c_af, v_a_lf, v_a_rf,
     &         v_E_lf, v_E_rf, v_cf_lf, v_cf_rf,
     &         v_S_lf, v_S_rf, v_S_af, rhoag
        R_PREC flux_l, flux_r, del_u(8), half
        R_PREC v_eig(8), gm1, l_eigv(8,8), r_eigv(8,8), alpha(8)
        R_PREC rho_l, rho_r, rho_a, pre_l, pre_r, pre_a
        R_PREC ammx, ampx, am, tmp1
        R_PREC ustatel(8), ustater(8),flux1,delta1, delta2,ubar
        integer(kind=4) i,j
        integer(kind=4) printflag
        common /printff/printflag
!$omp threadprivate(/printff/)
        data half/0.5_RKIND/

        gm1 = gamma - 1._RKIND
c     Step 1: Permute lab (x,y,z) L/R states to face (n,t1,t2) order.
        if (index.eq. 1) then
c
c...  x-direction
          wl_un  = wl(2)
          wl_ut1 = wl(3)
          wl_ut2 = wl(4)
          wr_un  = wr(2)
          wr_ut1 = wr(3)
          wr_ut2 = wr(4)

          wl_bn  = wl(5)
          wl_bt1 = wl(6)
          wl_bt2 = wl(7)
          wr_bn  = wr(5)
          wr_bt1 = wr(6)
          wr_bt2 = wr(7)
        else if (index.eq.2) then
c
c...  y-direction
          wl_un  = wl(3)
          wl_ut1 = wl(4)
          wl_ut2 = wl(2)
          wr_un  = wr(3)
          wr_ut1 = wr(4)
          wr_ut2 = wr(2)

          wl_bn  = wl(6)
          wl_bt1 = wl(7)
          wl_bt2 = wl(5)
          wr_bn  = wr(6)
          wr_bt1 = wr(7)
          wr_bt2 = wr(5)
        else
c
c...  z-direction
          wl_un  = wl(4)
          wl_ut1 = wl(2)
          wl_ut2 = wl(3)
          wr_un  = wr(4)
          wr_ut1 = wr(2)
          wr_ut2 = wr(3)

          wl_bn  = wl(7)
          wl_bt1 = wl(5)
          wl_bt2 = wl(6)
          wr_bn  = wr(7)
          wr_bt1 = wr(5)
          wr_bt2 = wr(6)
        end if

        rho_r = wr(1)
c     Step 2: Compute L/R fast magnetosonic speeds (csmin floor).
        rho_l = wl(1)
        rho_l_inv = 1._RKIND/rho_l
        rho_r_inv = 1._RKIND/rho_r

        pre_l = wl(8)
        pre_r = wr(8)

        bb_l = wl_bn*wl_bn + wl_bt1*wl_bt1 + wl_bt2*wl_bt2
        bb_r = wr_bn*wr_bn + wr_bt1*wr_bt1 + wr_bt2*wr_bt2

        v_c_lf = max(csmin,gamma*pre_l*rho_l_inv)
        v_c_rf = max(csmin,gamma*pre_r*rho_r_inv)

        v_a_lf = wl_bn*wl_bn*rho_l_inv
        v_a_rf = wr_bn*wr_bn*rho_r_inv

        v_E_lf  = v_c_lf + bb_l*rho_l_inv
        v_cf_lf = max(0._RKIND, v_E_lf*v_E_lf - 4._RKIND*v_c_lf*v_a_lf)
        v_E_rf  = v_c_rf + bb_r*rho_r_inv
        v_cf_rf = max(0._RKIND, v_E_rf*v_E_rf - 4._RKIND*v_c_rf*v_a_rf)

        v_cf_lf = sqrt(v_cf_lf)
        v_cf_rf = sqrt(v_cf_rf)

        v_cf_lf = sqrt(half*(v_E_lf+v_cf_lf))
        v_cf_rf = sqrt(half*(v_E_rf+v_cf_rf))

        v_c_lf = sqrt(v_c_lf)
        v_c_rf = sqrt(v_c_rf)

        v_cf_lf = max(v_cf_lf, v_c_lf)
        v_cf_rf = max(v_cf_rf, v_c_rf)
c
c...  state delta
        ustatel(1) = rho_l
        ustatel(2) = rho_l * wl_un
        ustatel(3) = rho_l * wl_ut1
        ustatel(4) = rho_l * wl_ut2
        ustatel(5) = wl_bn
        ustatel(6) = wl_bt1
        ustatel(7) = wl_bt2

        ustater(1) = rho_r
        ustater(2) = rho_r * wr_un
        ustater(3) = rho_r * wr_ut1
        ustater(4) = rho_r * wr_ut2
        ustater(5) = wr_bn
        ustater(6) = wr_bt1
        ustater(7) = wr_bt2

        do i = 1, 7
          del_u(i) = ustater(i) - ustatel(i)
        end do
c     Step 3: Mean state, entropy S = p/rho^(gamma-1), and eigensystem.
        rho_a =  half*(rho_l + rho_r)
        wa_un =  half*(wl_un + wr_un)
        wa_ut1 = half*(wl_ut1 + wr_ut1)
        wa_ut2 = half*(wl_ut2 + wr_ut2)
        wa_bn =  half*(wl_bn + wr_bn)
        wa_bt1 = half*(wl_bt1 + wr_bt1)
        wa_bt2 = half*(wl_bt2 + wr_bt2)
c
c...  calculate flux at right and left interface
c
        v_S_rf = pre_r/(rho_r**gm1)
        v_S_lf = pre_l/(rho_l**gm1)
        v_S_af = half*(v_S_rf+v_S_lf)
        rhoag = rho_a**gamma
        pre_a = v_S_af*rhoag/rho_a
        flux_l = v_S_lf*wl_un
        flux_r = v_S_rf*wr_un
c
c...  calculate the eigenvalue and eigenvector at interface.
        if (imeth.lt.3) then
          call calc_eigvN_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &         wa_bt1, wa_bt2,pre_a, rhoag, gamma, v_eig, l_eigv,r_eigv,
     &         v_c_af,csmin,1)
        else if (imeth.eq.3) then
          call calc_eigvN_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &         wa_bt1, wa_bt2,pre_a, rhoag, gamma, v_eig, l_eigv,r_eigv,
     &         v_c_af,csmin,2)
        else
          call calc_eigvN_mhd(rho_a,wa_un,wa_ut1,wa_ut2,wa_bn,
     &         wa_bt1, wa_bt2,pre_a, rhoag, gamma, v_eig, l_eigv,r_eigv,
     &         v_c_af,csmin,0)
        end if

        if (imeth.lt.4) then
c     Step 4: HLL/HLLC entropy flux (imeth < 4) and HLLEM (imeth = 3).
          ampx = max(v_eig(5), wr_un + v_cf_rf)
          ammx = min(v_eig(7), wl_un - v_cf_lf)
          if (ammx.ge.0._RKIND) then
            fluxE = flux_l
          else if (ampx.le.0._RKIND) then
            fluxE = flux_r
          else
            if (imeth.eq.2) then ! HLLC family
              pre_r = pre_r + 0.5_RKIND*bb_r
              pre_l = pre_l + 0.5_RKIND*bb_l
              am = (pre_r - pre_l + ustatel(2)*(ammx - wl_un) -
     $             ustater(2)*(ampx - wr_un))/
     &             (rho_l*(ammx-wl_un) - rho_r*(ampx-wr_un))
              if (am .ge.0._RKIND) then
                fluxE = am*v_S_lf*(ammx - wl_un)/(ammx - am)
              else
                fluxE = am*v_S_rf*(ampx - wr_un)/(ampx - am)
              end if           ! if (am)
            else
              fluxE = (ampx*flux_l - ammx*flux_r +
     &             ampx*ammx*(v_S_rf - v_S_lf))/
     $             (ampx - ammx)
            end if              ! if (imeth)
          end if                 ! if (ammx < am < ampx)
        end if

        if (imeth .lt. 3) goto 99
        del_u(8) = v_S_rf - v_S_lf
        if (imeth .eq. 3) then
c     HLLEM anti-diffusion for non-fast waves (i /= 5, 7) in subsonic zone.
          if (ammx .lt. 0._RKIND .and. ampx .gt. 0._RKIND) then
            tmp1 = v_c_af
            delta1 = (ampx*ammx)/(ampx - ammx)
            do i = 1, 8
              if (i.ne.5.and.i.ne.7) then
                delta2 = 0._RKIND
                do j = 1, 8
                  delta2 = delta2 + l_eigv(i,j)*del_u(j)
                end do
                ubar = half*(ampx+ammx) ! HLLEM method
                alpha(i) = delta1*delta2*(tmp1/(tmp1+abs(ubar)))
              end if
            end do
            flux1 = 0._RKIND
            do j = 1, 8
              if (j.ne.5.and.j.ne.7) then
                flux1 = flux1 + alpha(j)*r_eigv(8,j)
              end if
            end do
            fluxE = fluxE - flux1
          end if
          goto 99
        end if

c     Step 5: Project del_u onto l_eigv and assemble 8-wave Roe fluxE.
        do i = 1, 8
          alpha(i) = 0._RKIND
        end do
        do j = 1, 8
          do i = 1, 8
            alpha(i) = alpha(i) + l_eigv(i,j)*del_u(j)
          end do
        end do

        flux1 = flux_l+flux_r
        do j = 1, 8
          flux1 = flux1 - alpha(j)*abs(v_eig(j))*r_eigv(8,j)
        end do
        fluxE = half*flux1

   99   continue
        return
      end

c=======================================================================
c     Routine: char_limiter_MHD
c
c     Purpose:
c       Compute limited cell-centered half-slopes qx = 0.5 * h * dq/dx
c       for the 8 primitive ideal MHD variables (rho, u_x, u_y, u_z,
c       B_x, B_y, B_z, p) along sweep direction idir (1=x, 2=y, 3=z)
c       over cells lmin - 1 .. lmax + 1. Output is qx (not q); du is
c       caller-supplied scratch workspace.
c
c     Governing Equations & Limiting Scheme:
c       Uses the 8-wave primitive ideal MHD characteristic decomposition
c       in Heaviside-Lorentz B units with sound-speed-squared floor
c       csmin and sqhalf degeneracy fallbacks (c_f = c_s or B_perp = 0).
c       Applies minmod (theta = 1) to compressive fast/slow waves (and
c       to normal velocity/pressure in primitive mode) and sharper MC /
c       Woodward limiting (theta = 2) to linearly degenerate entropy,
c       Alfven, and divergence waves. Setting method = 4, or local Mach
c       number |u|/c > hmach (= 10), falls back to primitive limiting.
c
c     Algorithm:
c       Step 1: Map idir to normal/tangential indices and form undivided
c               differences du(i, j) = q(i + 1, j) - q(i, j).
c       Step 2: Apply primitive-only limiting and return if method = 4.
c       Step 3: Compute local wave speeds, Brio-Wu weights, and Mach
c               number (falling back to primitive limiting if Mach > 10).
c       Step 4: Project du onto the 8 primitive left eigenvectors and
c               limit wave amplitudes at1 .. at8.
c       Step 5: Reconstruct primitive half-slopes qx from at1 .. at8.
c
c     Units, Residency, & Invariants:
c       All quantities are in code units. Requires two ghost cells on
c       each side (q accessed on lmin - 2 .. lmax + 2). Thread-safe per
c       1D pencil with no shared mutable state.
c=======================================================================
      subroutine char_limiter_MHD(q,qx,ndx,nu,lmin,lmax,gamma,idir,
     $     method,du,csmin)
        implicit none
#include "fortran_types.def"
        integer(kind=4) ndx, nu,lmin, lmax, idir, method
        R_PREC  q(ndx,nu), qx(ndx,nu), du(ndx,nu)
        R_PREC  gamma,csmin
c
c...  local variables
        integer(kind=4) i, inorm, itan1, itan2,ibt1,ibt2,ibn,im1,j,hmach
        R_PREC rho,u,v,w,pr,cs,c2,at1,at2,at3,at4,
     $       at5, at6, at7, at8,tau,bn, bt1, bt2,hrc2,smach,dur,dul,
     $       cf,af,as,sqhalf,c,s,by,bz,sqtau, sqrho, sbn,
     $       t01, t02, t1,t2,t3,t4
        R_PREC sign
        data  hmach/10/
c     Step 1: Map sweep direction idir to (inorm, itan1, itan2).
        if (idir.eq.1) then
          inorm = 2
          itan1 = 3
          itan2 = 4
        else if(idir.eq.2) then
          inorm = 3
          itan1 = 4
          itan2 = 2
        else
          inorm = 4
          itan1 = 2
          itan2 = 3
        end if
c
c...  calculate the undivided difference
        do j = 1,nu
          do i = lmin-2, lmax+1
            du(i,j) = q(i+1,j)-q(i,j)
          end do
        end do

        if (method.eq.4) then
c     Step 2: Primitive-only limiting path (theta=1 for u_n/p, else 2).
          do i = lmin-1, lmax+1
            im1 = i - 1
c
c...  limited on the primitive variables
            do j = 1, nu
              dur = du(i,j)
              dul = du(im1,j)
              if (j.eq.inorm.or.j.eq.8) then
                at1 = 0.5_RKIND*(sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $                     min(abs(dul),0.5_RKIND*abs(dul+dur),abs(dur))
              else
                at1 = (sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $               min(abs(dul),0.25_RKIND*abs(dul+dur),abs(dur))
              end if
              qx(i,j) = 0.5_RKIND*at1
            end do
          end do
          return
        end if
        ibn  = inorm + 3
        ibt1 = itan1 + 3
        ibt2 = itan2 + 3
        sqhalf = sqrt(0.5_RKIND)
c     Step 3: Local MHD wave speeds and Brio-Wu weights per cell.
        do i = lmin-1, lmax+1
          im1 = i - 1
          rho = q(i,1)
          u   = q(i,inorm)
          v   = q(i,itan1)
          w   = q(i,itan2)
          bn  = q(i,ibn)
          bt1 = q(i,ibt1)
          bt2 = q(i,ibt2)
          pr  = q(i,nu)
          tau = 1._RKIND/rho

          sbn = sign(1._RKIND,bn)
          c2  = max(csmin,gamma*pr*tau)
          cf  = 0.5_RKIND*(c2+(bn*bn+bt1*bt1+bt2*bt2)*tau)
          cs  = abs(cf - sqrt(abs(cf*cf-c2*bn*bn*tau)))
          cf  = 2.0_RKIND*cf - cs
          hrc2 = 0.5_RKIND/c2
c
c...  renormalization coefficients
          if( cf .gt. cs ) then
            af = min(1._RKIND,max(0._RKIND,(c2-cs)/(cf-cs)))
            as = sqrt(1._RKIND-af)
            af = sqrt(af)
          else
            as = sqhalf
            af = sqhalf
          end if
          ! Fast, slow and sound speeds
          cf = sqrt(cf)
          cs = sqrt(cs)
          c  = sqrt(c2)
          s  = sqrt(bt1*bt1 + bt2*bt2)
          if (s .gt. 0._RKIND) then
            by = bt1/s
            bz = bt2/s
          else
            by = sqhalf
            bz = sqhalf
          end if
          sqrho = sqrt(rho)
          sqtau = 1._RKIND/sqrho
c
c...  Mach number
          smach = sqrt(u*u+v*v+w*w)/c
          if (smach.gt.hmach) then
c
c...  limited on the primitive variables
            do j = 1, nu
              dur = du(i,j)
              dul = du(im1,j)
              if (j.eq.inorm.or.j.eq.8) then
                at1 = 0.5_RKIND*(sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $                 min(abs(dul),0.5_RKIND*abs(dul+dur),abs(dur))
              else
                at1 = (sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $               min(abs(dul),0.25_RKIND*abs(dul+dur),abs(dur))
              end if
              qx(i,j) = 0.5_RKIND*at1
            end do
          else
c     Step 4: Left-going fast magnetoacoustic wave (u - cf, theta = 1).
            t01 = rho*cf
            t02 = rho*cs
            t1 = c*sqrho
            t2 = t02*sbn
            dul = hrc2*(af*(du(im1,nu)-t01*du(im1,inorm)) +
     $          as*(by*(t1*du(im1,ibt1)+t2*du(im1,itan1))+
     $              bz*(t1*du(im1,ibt2)+t2*du(im1,itan2))))
            dur = hrc2*(af*(du(i,nu)-t01*du(i,inorm)) +
     $           as*(by*(t1*du(i,ibt1)+t2*du(i,itan1))+
     $               bz*(t1*du(i,ibt2)+t2*du(i,itan2))))
            at1 = 0.5_RKIND*(sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $           min(abs(dul),0.5_RKIND*abs(dul+dur),abs(dur))
c
c...  Left-going Alfven wave u - ca
            t3 = (sbn*sqtau)
            dul = 0.5_RKIND*(-bz*(du(im1,itan1)+t3*du(im1,ibt1))+
     $                    by*(du(im1,itan2)+t3*du(im1,ibt2)))
            dur = 0.5_RKIND*(-bz*(du(i,itan1)+t3*du(i,ibt1))+
     $                    by*(du(i,itan2)+t3*du(i,ibt2)))
            at2 = (sign(1._RKIND,dul)+sign(1._RKIND,dur))*min(abs(dul),
     $           0.25_RKIND*abs(dul+dur),abs(dur))
c
c... Left-going slow magnetoacoustic wave u - cs
            t4 = t01*sbn
            dul = hrc2*(as*(du(im1,nu) - t02*du(im1,inorm))-
     $          af*(by*(t1*du(im1,ibt1) + t4*du(im1,itan1))+
     $              bz*(t1*du(im1,ibt2) + t4*du(im1,itan2))))
            dur = hrc2*(as*(du(i,nu) - t02*du(i,inorm))-
     $           af*(by*(t1*du(i,ibt1) + t4*du(i,itan1))+
     $               bz*(t1*du(i,ibt2) + t4*du(i,itan2))))
            at3 = 0.5_RKIND*(sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $           min(abs(dul),0.5_RKIND*abs(dul+dur),abs(dur))
c
c...  Entropy wave
            dul = du(im1,1) - du(im1,nu)/c2
            dur = du(i,1)   - du(i,nu)/c2
            at4 = (sign(1._RKIND,dul)+sign(1._RKIND,dur))*min(abs(dul),
     $           0.25_RKIND*abs(dul+dur),abs(dur))
c
c...  Divergence wave
            dul = du(im1,ibn)
            dur = du(i,ibn)
            at5 = (sign(1._RKIND,dul)+sign(1._RKIND,dur))*min(abs(dul),
     $           0.25_RKIND*abs(dul+dur),abs(dur))
c
c...  Right-going slow magnetoacoustic wave u+cs
            dul = hrc2*(as*(du(im1,nu) + t02*du(im1,inorm))-
     $          af*(by*(t1*du(im1,ibt1) - t4*du(im1,itan1))+
     $              bz*(t1*du(im1,ibt2) - t4*du(im1,itan2))))
            dur = hrc2*(as*(du(i,nu) + t02*du(i,inorm))-
     $           af*(by*(t1*du(i,ibt1) - t4*du(i,itan1))+
     $               bz*(t1*du(i,ibt2) - t4*du(i,itan2))))
            at6 = 0.5_RKIND*(sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $           min(abs(dul),0.5_RKIND*abs(dul+dur),abs(dur))
c
c...  Right-going Alfven wave u+ca
            dul = 0.5_RKIND*(-bz*(du(im1,itan1)-t3*du(im1,ibt1))+
     $                    by*(du(im1,itan2)-t3*du(im1,ibt2)))
            dur = 0.5_RKIND*(-bz*(du(i,itan1)-t3*du(i,ibt1))+
     $                    by*(du(i,itan2)-t3*du(i,ibt2)))
            at7 = (sign(1._RKIND,dul)+sign(1._RKIND,dur))*min(abs(dul),
     $           0.25_RKIND*abs(dul+dur),abs(dur))
c
c...  Right-going fast magnetoacoustic wave u+cf
            dul = hrc2*(af*(du(im1,nu) + t01*du(im1,inorm)) +
     $          as*(by*(t1*du(im1,ibt1) - t2*du(im1,itan1))+
     $              bz*(t1*du(im1,ibt2) - t2*du(im1,itan2))))
            dur = hrc2*(af*(du(i,nu) + t01*du(i,inorm)) +
     $           as*(by*(t1*du(i,ibt1) - t2*du(i,itan1))+
     $               bz*(t1*du(i,ibt2) - t2*du(i,itan2))))
            at8 = 0.5_RKIND*(sign(1._RKIND,dul)+sign(1._RKIND,dur))*
     $           min(abs(dul),0.5_RKIND*abs(dul+dur),abs(dur))

c     Step 5: Reconstruct primitive half-slopes qx from wave slopes at.
            t1 = as*cs*sbn*tau
            t2 = af*cf*sbn*tau
            t3 = c*sqtau
            t4 = (at1+at8)*af + (at3+at6)*as
            qx(i,1)     = 0.5_RKIND*(t4 + at4)
            qx(i,inorm)=0.5_RKIND*((at8-at1)*af*cf+(at6-at3)*as*cs)*tau
            qx(i,itan1) = 0.5_RKIND*((at1-at8)*t1*by - (at2+at7)*bz +
     $                           (at6-at3)*t2*by)
            qx(i,itan2) = 0.5_RKIND*((at1-at8)*t1*bz + (at2+at7)*by +
     $                           (at6-at3)*t2*bz)
            qx(i,ibt1)  = 0.5_RKIND*((at1+at8)*as*t3*by +
     $                           (at7-at2)*sbn*sqrho*bz -
     $                           (at6+at3)*af*t3*by)
            qx(i,ibt2)  = 0.5_RKIND*((at1+at8)*as*t3*bz +
     $                           (at2-at7)*sbn*sqrho*by -
     $                           (at6+at3)*af*t3*bz)
            qx(i,ibn)   = 0.5_RKIND*at5
            qx(i, nu)   = 0.5_RKIND*t4*c2
          end if
        end do

        return
      end

c=======================================================================
c     Routine: limiter1
c     Compute limited cell-centered half-slopes ux = 0.5 * h * du/dx
c     (and color slopes ucx for method = 1) along one 1D pencil of
c     length ndx over active range nxbe(2) - 1 .. nxbe(3) + 1 (requires
c     two ghost cells per side). method = 0 zeroes ux (1st order),
c     method = 1 applies generalized minmod xmic (theta=1 minmod,
c     theta=2 Woodward/MC) to u and uc, and method = 2 applies van Leer
c     limiting (1e-12 denominator softening) to u only. Thread-safe.
c=======================================================================
      subroutine limiter1(u,ndx,nu,nxbe,theta,ux,method
     $                     , uc, ucx, nc
     $                    )
        implicit none
#include "fortran_types.def"
        integer(kind=4) ndx,nu,nxbe(4),method
        R_PREC  u(ndx,nu),ux(ndx,nu),theta
        R_PREC  uc(ndx, nc), ucx(ndx, nc)
        integer(kind=4) nc
c
c...  local variable
        R_PREC  a,b,z,xmic, rhoa, du1,du2
        integer(kind=4) ix,iu,ic
        xmic(z,a,b)=0.25_RKIND*(sign(1._RKIND,a)+sign(1._RKIND,b))*
     $       min(z*abs(a),z*abs(b), 0.5_RKIND*abs(a+b))
        rhoa(a,b) = 0.25_RKIND*
     $   (2._RKIND*a*b+1.e-12_RKIND)/(a*a+b*b+1.e-12_RKIND)*(a+b)
c
c...  compute ux, uy
c
c...  compute ux, uy and construct the polynomial for u
        if (method.eq.1) then
c
c...  minmod limiter
          do iu = 1, nu
            ix = nxbe(2)-2
            du1 = u(ix+1,iu) - u(ix,iu)
            do ix = nxbe(2)-1, nxbe(3)+1
              du2 = u(ix+1,iu) - u(ix,iu)
              ux(ix,iu) = xmic(theta,du1,du2)
              du1 = du2
            end do
          end do
c        repeat for color fields
          do iu = 1, nc
            ix = nxbe(2)-2
            du1 = uc(ix+1,iu) - uc(ix,iu)
            do ix = nxbe(2)-1, nxbe(3)+1
              du2 = uc(ix+1,iu) - uc(ix,iu)
c               ucx(ix,iu) = 0.0 ! xmic(theta,du1,du2)
              ucx(ix,iu) =  xmic(theta,du1,du2)
              du1 = du2
            enddo
          enddo

c		call myprint( u, uc,ndx,1,1,0,ux,ucx)

c
c...  positivity preserving
c$$$         do iu = 1, nu, nu-1
c$$$            do ix = nxbe(2)-1, nxbe(3)+1
c$$$               ux1 = ux(ix,iu)
c$$$               u1  = u (ix,iu)
c$$$               if (u1-ux1 .le. 0._RKIND .or. u1+ux1 .le. 0._RKIND) then
c$$$                  ux(ix,iu) = 0._RKIND
c$$$               end if
c$$$            end do
c$$$         end do
        else if (method.eq.2) then
c
c...  van Leer's limiter
          do iu = 1, nu
            ix = nxbe(2)-2
            du1 = u(ix+1,iu) - u(ix,iu)
            do ix = nxbe(2)-1, nxbe(3)+1
              du2 = u(ix+1,iu) - u(ix,iu)
              ux(ix,iu) = rhoa(du1,du2)
              du1 = du2
            end do
          end do
        else if (method.eq.0) then
          do iu = 1, nu
            do ix = nxbe(2)-1, nxbe(3)+1
              ux(ix,iu) = 0._RKIND
            end do
          end do
        end if

        return
      end

c-----------------------------------------------------------------------------
c     piecewise-linear method (PLM) predictor
c-----------------------------------------------------------------------------
      subroutine plmpred_mhd(q,qx,ndx,nu,lmin,lmax,dt,dx,gamma,
     $     idir,ur,ul,smallp,smallr,csmin
     $     , qcn, qc, qcx, qcl, qcr
     $     )
c----------------------------------------------------------------------
c     piecewise-linear predictor (PLM)  -- qx = 0.5h*u_x
c     This routine uses limited construction on primitive variable,
c     which is input
c     ... and does the same to colours
c-----------------------------------------------------------------------
        implicit none
#include "fortran_types.def"
        integer(kind=4) ndx, nu,lmin, lmax, idir
        R_PREC  q(ndx,nu), qx(ndx,nu), ur(ndx,nu), ul(ndx,nu)
        R_PREC  dt, dx, gamma
        R_PREC smallp, smallr,csmin
        integer(kind=4) qcn
        R_PREC  qc(ndx,qcn), qcx(ndx,qcn), qcl(ndx,qcn), qcr(ndx,qcn)
c
c...  local variables
        integer(kind=4) cix
        integer(kind=4) i, inorm, itan1, itan2,ip1, ibt1,ibt2,ibn
        R_PREC gamma1,rho,u,v,w,pr,dtdx,cs,c2,at1,at2,at3,at4,
     $       at5, at6, at7, at8, off, rx,ux,vx,wx,px,tau,
     $       bn, bt1, bt2,bnx,btx1,btx2, cf,af,as,sqhalf,c,ca,s,by,
     $       bz,sqtau, sqrho, sbn
c      data smallp/1.e-15_RKIND/, smallr/1.e-10_RKIND/
c
c predictor step for variables at midtime at cell edges for muscl
c working on row number j
c
        gamma1 = gamma - 1._RKIND
        dtdx = dt/dx
        if (idir.eq.1) then
          inorm = 2
          itan1 = 3
          itan2 = 4
        else if(idir.eq.2) then
          inorm = 3
          itan1 = 4
          itan2 = 2
        else
          inorm = 4
          itan1 = 2
          itan2 = 3
        end if
        ibn  = inorm + 3
        ibt1 = itan1 + 3
        ibt2 = itan2 + 3

        sqhalf = sqrt(0.5_RKIND)

c     Preload left-side cell (lmin - 1) state and half-slopes before loop.
        i = lmin-1
        rho = q(i,1)
        u   = q(i,inorm)
        v   = q(i,itan1)
        w   = q(i,itan2)
        bn  = q(i,ibn)
        bt1 = q(i,ibt1)
        bt2 = q(i,ibt2)
        pr  = q(i,nu)
        rx  = qx(i,1)
        ux  = qx(i,inorm)
        vx  = qx(i,itan1)
        wx  = qx(i,itan2)
        bnx  = qx(i,ibn)
        btx1 = qx(i,ibt1)
        btx2 = qx(i,ibt2)
        px  = qx(i,nu)

        tau = 1._RKIND/rho

        sbn = sign(1._RKIND,bn)
        c2  = max(csmin,gamma*pr*tau)
        cf  = 0.5_RKIND*(c2+(bn*bn+bt1*bt1+bt2*bt2)*tau)
        cs  = abs(cf - sqrt(abs(cf*cf-c2*bn*bn*tau)))
        cf  = 2._RKIND*cf - cs
c
c...  renormalization coefficients
        if( cf .gt. cs ) then
          af = min(1._RKIND,max(0._RKIND,(c2-cs)/(cf-cs)))
          as = sqrt(1._RKIND-af)
          af = sqrt(af)
        else
          as = sqhalf
          af = sqhalf
        end if
        ! Fast, slow and sound speeds
        cf = sqrt(cf)
        cs = sqrt(cs)
        c  = sqrt(c2)
        ca = abs(bn)/sqrt(rho)
        s  = sqrt(bt1*bt1 + bt2*bt2)
        if (s .gt. 0._RKIND) then
          by = bt1/s
          bz = bt2/s
        else
          by = sqhalf
          bz = sqhalf
        end if
        sqrho = sqrt(rho)
        sqtau = 1._RKIND/sqrho
c
c     Sweep interfaces ip1 = i + 1 to predict left/right states ul/ur.
        do i = lmin-1,lmax
          ip1 = i + 1
c....from the left side----------------------------------------------
c
c...  entropy wave u
          if (u.le.0._RKIND) then
            at1 = 0._RKIND
          else
            at1 = dtdx*(rx - px/c2)*cf
          end if
c
c.... Alfven values +
          if (u+ca .le. 0._RKIND) then
            at2 = 0._RKIND
          else
            at2 = 0.5_RKIND*dtdx*(cf-ca)*(-bz*vx + by*wx +
     $           (bz*btx1 - by*btx2)*sbn*sqtau)
          end if
c
c.... Alfven values -
          if (u-ca .le. 0._RKIND) then
            at3 = 0._RKIND
          else
            at3 = 0.5_RKIND*dtdx*(cf+ca)*(-bz*vx + by*wx -
     $           (bz*btx1 - by*btx2)*sbn*sqtau)
          end if
c
c...  slow magnetosonic wave +
          if (u+cs.le.0._RKIND) then
            at4 = 0._RKIND
          else
            at4 = dtdx*(cf-cs)*(as*(cs*ux + tau*px) +
     $           af*(cf*sbn*(by*vx + bz*wx)-(by*btx1+bz*btx2)*sqtau*c))
     $           /(2._RKIND*c2)
          end if
c
c...  slow magnetosonic wave -
          if (u-cs.le.0._RKIND) then
            at6 = 0._RKIND
          else
            at6 = dtdx*(cf+cs)*(-as*(cs*ux - tau*px) -
     $           af*(cf*sbn*(by*vx + bz*wx)+(by*btx1+bz*btx2)*sqtau*c))
     $           /(2._RKIND*c2)
          end if
c
c...  fast magnetosonic wave +
          off = 1._RKIND - max(u+cf,0._RKIND)*dtdx
c
c...  fast magnetosonic wave -
          if (u-cf.le.0._RKIND) then
            at7 = 0._RKIND
          else
            at7 = dtdx*2._RKIND*cf*(-af*(cf*ux - tau*px) +
     $           as*(cs*sbn*(by*vx + bz*wx)+(by*btx1+bz*btx2)*sqtau*c))
     $           /(2._RKIND*c2)
          end if
c
c...  divergence wave u
          if (u.le.0._RKIND) then
            at8 = 0._RKIND
          else
            at8 = dtdx*cf*bnx
          end if
          off = 1._RKIND - max(u+cf,0._RKIND)*dtdx
c
          ul(ip1,1) = max(smallr,rho + at1 + (at4+at6)*rho*as +
     $         at7*rho*af + off*rx)
          ul(ip1,inorm) = u - at7*cf*af + as*cs*(at4-at6) + off*ux
          ul(ip1,itan1) = v - bz*(at2+at3) + as*cs*by*sbn*at7 +
     $         af*cf*by*sbn*(at4-at6) + off*vx
          ul(ip1,itan2) = w + by*(at2+at3) + as*cs*bz*sbn*at7 +
     $         af*cf*bz*sbn*(at4-at6) + off*wx
          ul(ip1,ibn)   = bn + at8 + off*bnx
          ul(ip1,ibt1)  = bt1 + sqrho*bz*sbn*(at2-at3) +
     $         as*c*by*sqrho*at7 - af*c*by*sqrho*(at4+at6) + off*btx1
          ul(ip1,ibt2)  = bt2 - sqrho*by*sbn*(at2-at3) +
     $         as*c*bz*sqrho*at7 - af*c*bz*sqrho*(at4+at6) + off*btx2
          ul(ip1,nu)    = max(smallp, pr + c2*rho*(af*at7 +
     $         as*(at4+at6)) + off*px)

          do cix = 1, qcn
c      rho = q(i,1)
c      rx  = qx(i,1)
c         ul(ip1,1) = max(smallr,rho + at1 + (at4+at6)*rho*as +
c     $        at7*rho*af + off*rx)
            qcl(ip1,cix) = max(0._RKIND,
     $          qc(i,cix) * ( 1 + (at4+at6)*as + at7*af)
     $          + off * qcx(i,cix) + at1
     $      )
          enddo


          rho = q(ip1,1)
          u   = q(ip1,inorm)
          v   = q(ip1,itan1)
          w   = q(ip1,itan2)
          bn  = q(ip1,ibn)
          bt1 = q(ip1,ibt1)
          bt2 = q(ip1,ibt2)
          pr  = q(ip1,nu)
          rx  = qx(ip1,1)
          ux  = qx(ip1,inorm)
          vx  = qx(ip1,itan1)
          wx  = qx(ip1,itan2)
          bnx  = qx(ip1,ibn)
          btx1 = qx(ip1,ibt1)
          btx2 = qx(ip1,ibt2)
          px  = qx(ip1,nu)

          tau = 1._RKIND/rho

          sbn = sign(1._RKIND,bn)
          c2  = max(csmin,gamma*pr*tau)
          cf  = 0.5_RKIND*(c2+(bn*bn+bt1*bt1+bt2*bt2)*tau)
          cs  = abs(cf - sqrt(abs(cf*cf-c2*bn*bn*tau)))
          cf  = 2._RKIND*cf - cs
c
c...  renormalization coefficients
          if( cf .gt. cs ) then
            af = min(1._RKIND,max(0._RKIND,(c2-cs)/(cf-cs)))
            as = sqrt(1._RKIND-af)
            af = sqrt(af)
          else
            as = sqhalf
            af = sqhalf
          end if
          ! Fast, slow and sound speeds
          cf = sqrt(cf)
          cs = sqrt(cs)
          c  = sqrt(c2)
          ca = abs(bn)/sqrt(rho)
          s  = sqrt(bt1*bt1 + bt2*bt2)
          if (s .gt. 0._RKIND) then
            by = bt1/s
            bz = bt2/s
          else
            by = sqhalf
            bz = sqhalf
          end if
          sqtau = sqrt(tau)
          sqrho = sqrt(rho)

c
c...  entropy wave u
          if (u.gt.0._RKIND) then
            at1 = 0._RKIND
          else
            at1 = - dtdx*(rx - px/c2)*cf
          end if
c
c.... Alfven values +
          if (u+ca .gt. 0._RKIND) then
            at2 = 0._RKIND
          else
            at2 =-0.5_RKIND*dtdx*(cf+ca)*(-bz*vx + by*wx +
     $           (bz*btx1 - by*btx2)*sbn*sqtau)
          end if
c
c.... Alfven values -
          if (u-ca .gt. 0._RKIND) then
            at3 = 0._RKIND
          else
            at3 = 0.5_RKIND*dtdx*(ca - cf)*(-bz*vx + by*wx -
     $           (bz*btx1 - by*btx2)*sbn*sqtau)
          end if
c
c...  slow magnetosonic wave +
          if (u+cs.gt.0._RKIND) then
            at4 = 0._RKIND
          else
            at4 = -dtdx*(cf+cs)*(as*(cs*ux + tau*px) +
     $           af*(cf*sbn*(by*vx + bz*wx)-(by*btx1+bz*btx2)*sqtau*c))
     $           /(2._RKIND*c2)
          end if
c
c...  slow magnetosonic wave -
          if (u-cs.gt.0._RKIND) then
            at6 = 0._RKIND
          else
            at6 = dtdx*(cs - cf)*(-as*(cs*ux - tau*px) -
     $           af*(cf*sbn*(by*vx + bz*wx)+(by*btx1+bz*btx2)*sqtau*c))
     $           /(2._RKIND*c2)
          end if
c
c...  fast magnetosonic wave -
          off = -(1._RKIND + min(u-cf,0._RKIND)*dtdx)
c
c...  fast magnetosonic wave +
          if (u+cf.gt.0._RKIND) then
            at5 = 0._RKIND
          else
            at5 = -dtdx*2._RKIND*cf*(af*(cf*ux + tau*px) -
     $           as*(cs*sbn*(by*vx + bz*wx)-(by*btx1+bz*btx2)*sqtau*c))
     $           /(2._RKIND*c2)
          end if
c
c...  divergence-wave
          if (u.gt.0._RKIND) then
            at8 = 0._RKIND
          else
            at8 = -dtdx*cf*bnx
          end if
c
          ur(ip1,1) = max(smallr,rho + at1 + (at4+at6)*rho*as +
     $         at5*rho*af + off*rx)
          ur(ip1,inorm) = u + at5*cf*af + as*cs*(at4-at6) + off*ux
          ur(ip1,itan1) = v - bz*(at2+at3) - as*cs*by*sbn*at5 +
     $         af*cf*by*sbn*(at4-at6) + off*vx
          ur(ip1,itan2) = w - by*(at2+at3) - as*cs*bz*sbn*at5 +
     $         af*cf*bz*sbn*(at4-at6) + off*wx
          ur(ip1,ibn)   = bn + at8 + off*bnx
          ur(ip1,ibt1)  = bt1 + sqrho*bz*sbn*(at2-at3) +
     $         as*c*by*sqrho*at5 - af*c*by*sqrho*(at4+at6) + off*btx1
          ur(ip1,ibt2)  = bt2 - sqrho*by*sbn*(at2-at3) +
     $         as*c*bz*sqrho*at5 - af*c*bz*sqrho*(at4+at6) + off*btx2
          ur(ip1,nu)    = max(smallp, pr + c2*rho*(af*at5 +
     $         as*(at4+at6)) + off*px)

          do cix = 1, qcn
c         ur(ip1,1) = max(smallr,rho + at1 + (at4+at6)*rho*as +
c     $        at5*rho*af + off*rx)
            qcr(ip1,cix) = max(0._RKIND,
     $          qc(ip1,cix) * ( 1 + (at4+at6)*as + at5*af)
     $          + off * qcx(ip1,cix) + at1
     $      )
          enddo

        end do
c
        return
      end
c
c=======================================================================
c     Routine: hncokpred_mhd
c
c     Purpose:
c       Advance cell-centered primitive MHD variables q and advected
c       color densities uc by half a timestep (0.5 * dt) to predict
c       left/right interface states ul, ur (and qcl, qcr) at cell face
c       i + 1/2 (stored at ip1 = i + 1) for the MUSCL-Hancock (MHM)
c       scheme in pde1dsolver_mhd.F.
c
c     Governing Equations & Discretization:
c       Evaluates the quasi-linear 1D ideal MHD primitive system in
c       face-aligned (n, t1, t2) order (Heaviside-Lorentz B units,
c       cs2 = rho * max(csmin, gamma * p / rho)). Because input slopes
c       qx = 0.5 * h * dq/dx and ucx = 0.5 * h * duc/dx already carry
c       the factor 0.5, dtdx = dt / dx yields the half-step increments
c       at = 0.5 * dt * A * dq/dx directly. Normal induction includes
c       the 8-wave u * dB_n/dx term; colors follow conservative density
c       advection d(uc)/dt + d(uc * u)/dx = 0.
c
c     Algorithm:
c       Step 1: Map sweep index idir to normal/tangential indices.
c       Step 2: Preload cell lmin - 1 state, colors, and half-step
c               increments at1 .. at8 and atc.
c       Step 3: Sweep interfaces ip1 = i + 1 to build left-side states
c               ul(ip1) (floored at smallr/smallp) and qcl(ip1).
c       Step 4: Load cell ip1, compute its half-step increments, and
c               build right-side states ur(ip1) and qcr(ip1).
c
c     Units, Residency, & Invariants:
c       All quantities are in code units. Unlike plmpred_mhd, qcl/qcr
c       are not floored at zero here. Uses automatic arrays sized by
c       nc. Thread-safe per 1D pencil with no shared mutable state.
c=======================================================================
      subroutine hncokpred_mhd(q,qx,ndx,nu,lmin,lmax,dt,dx,gamma,
     $     idir,ur,ul,smallp, smallr,csmin, uc, ucx, nc, qcl, qcr)
        implicit none
#include "fortran_types.def"
        integer(kind=4) ndx, nu,lmin, lmax, idir, nc, ic
        R_PREC  q(ndx,nu), qx(ndx,nu), ur(ndx,nu), ul(ndx,nu)
        R_PREC uc(ndx, nc), ucx(ndx, nc)
        R_PREC  dt, dx, gamma
        R_PREC smallp, smallr,csmin
        R_PREC qcl(ndx, nc), qcr(ndx,nc)
c
c...  local variables
        integer(kind=4) i, inorm, itan1, itan2,ip1, ibn, ibt1, ibt2
        R_PREC gamma1,rho,u,v,w,pr,dtdx,cs2,at1,at2,at3,at4,
     $       at5,at6,at7,at8, rx,ux,vx,wx,px,bnx,btx1,btx2,
     $       tau,bn,bt1,bt2
        R_PREC uctemp(nc), ucxtemp(nc), atc(nc)
        R_PREC total, total2, total3
c     Step 1: Map sweep direction idir to (inorm, itan1, itan2) and B.
        gamma1 = gamma - 1._RKIND
        dtdx = dt/dx
        if (idir.eq.1) then
          inorm = 2
          itan1 = 3
          itan2 = 4
        else if(idir.eq.2) then
          inorm = 3
          itan1 = 4
          itan2 = 2
        else
          inorm = 4
          itan1 = 2
          itan2 = 3
        end if
        ibn  = inorm + 3
        ibt1 = itan1 + 3
        ibt2 = itan2 + 3

c     Step 2: Preload cell lmin - 1 and compute half-step increments at.
        i = lmin - 1
        rho = q(i,1)
        u   = q(i,inorm)
        v   = q(i,itan1)
        w   = q(i,itan2)
        bn  = q(i,ibn)
        bt1 = q(i,ibt1)
        bt2 = q(i,ibt2)
        pr  = q(i,nu)
        rx  = qx(i,1)
        ux  = qx(i,inorm)
        vx  = qx(i,itan1)
        wx  = qx(i,itan2)
        bnx  = qx(i,ibn)
        btx1 = qx(i,ibt1)
        btx2 = qx(i,ibt2)
        px  = qx(i,nu)
        do ic=1,nc
          uctemp(ic) = uc(i,ic)
          ucxtemp(ic) = ucx(i,ic)
          atc(ic) = dtdx*(uctemp(ic)*ux + ucxtemp(ic)*u)
        end do



        tau = 1._RKIND/rho
        cs2 = max(csmin,gamma*pr*tau)*rho

        at1 = dtdx*(u*rx + rho*ux)
        at2 = dtdx*(u*ux + tau*(px + bt1*btx1 + bt2*btx2))
        at3 = dtdx*(u*vx - bn*tau*btx1)
        at4 = dtdx*(u*wx - bn*tau*btx2)
        at5 = dtdx*(bnx*u)
        at6 = dtdx*(bt1*ux - bn*vx + btx1*u)
        at7 = dtdx*(bt2*ux - bn*wx + btx2*u)
        at8 = dtdx*(cs2*ux + u*px)

c     Step 3: Build left-side interface state at face i + 1/2 (ip1).
        do i = lmin-1,lmax
          ip1 = i + 1
c
          ul(ip1,1)     = max(smallr,rx - at1 + rho )
          ul(ip1,inorm) = ux - at2 + u
          ul(ip1,itan1) = vx - at3 + v
          ul(ip1,itan2) = wx - at4 + w
          ul(ip1,ibn)   = bnx  - at5 + bn
          ul(ip1,ibt1)  = btx1 - at6 + bt1
          ul(ip1,ibt2)  = btx2 - at7 + bt2
          ul(ip1,nu)    = max(smallp, px - at8 + pr)

          do ic=1,nc
            qcl(ip1,ic) = ucxtemp(ic) - atc(ic) + uctemp(ic)
          end do
c     Step 4: Load right cell ip1 and colors for face i + 1/2 state ur.
          rho = q(ip1,1)
          u   = q(ip1,inorm)
          v   = q(ip1,itan1)
          w   = q(ip1,itan2)
          bn  = q(ip1,ibn)
          bt1 = q(ip1,ibt1)
          bt2 = q(ip1,ibt2)
          pr  = q(ip1,nu)
          rx  = qx(ip1,1)
          ux  = qx(ip1,inorm)
          vx  = qx(ip1,itan1)
          wx  = qx(ip1,itan2)
          bnx  = qx(ip1,ibn)
          btx1 = qx(ip1,ibt1)
          btx2 = qx(ip1,ibt2)
          px  = qx(ip1,nu)
          do ic=1,nc
            uctemp(ic) = uc(ip1,ic)
            ucxtemp(ic) = ucx(ip1,ic)
            atc(ic) = dtdx*(uctemp(ic)*ux + ucxtemp(ic)*u)
          end do

          tau = 1._RKIND/rho
          cs2 = max(csmin,gamma*pr*tau)*rho
c     Compute right-cell quasi-linear MHD increments (0.5 absorbed in qx).
          at1 = dtdx*(u*rx + rho*ux)
          at2 = dtdx*(u*ux + tau*(px + bt1*btx1 + bt2*btx2))
          at3 = dtdx*(u*vx - bn*tau*btx1)
          at4 = dtdx*(u*wx - bn*tau*btx2)
          at5 = dtdx*(bnx*u)
          at6 = dtdx*(bt1*ux - bn*vx + btx1*u)
          at7 = dtdx*(bt2*ux - bn*wx + btx2*u)
          at8 = dtdx*(cs2*ux + u*px)
c
          ur(ip1,1)     = max(smallr, -(rx+at1) + rho)
          ur(ip1,inorm) = -(ux+at2) + u
          ur(ip1,itan1) = -(vx+at3) + v
          ur(ip1,itan2) = -(wx+at4) + w
          ur(ip1,ibn)   = -(bnx  + at5) + bn
          ur(ip1,ibt1)  = -(btx1 + at6) + bt1
          ur(ip1,ibt2)  = -(btx2 + at7) + bt2
          ur(ip1,nu)    = max(smallp, -(px+at8) + pr)
          do ic=1,nc
            qcr(ip1,ic) = -(ucxtemp(ic)+atc(ic)) + uctemp(ic)
          end do
        end do
c
        return
      end
c=======================================================================
c     Routine: calc_flux1_mhd
c     Evaluate the 8-component ideal MHD physical flux from lab-order
c     primitive state w = (rho, u_x, u_y, u_z, B_x, B_y, B_z, p) and
c     caller-supplied total energy density eng (code units, Heaviside-
c     Lorentz B with p_mag = 0.5*B^2). Outputs momentum (flux(2:4)) and
c     induction (flux(5:7)) in face-aligned cyclic (n, t1, t2) order
c     with flux(5) = 0, matching calc_fluxAI_mhd's inverse rotation
c     (unlike calc_flux2_mhd/calc_flux_mhd7, which use lab order). Pure.
c=======================================================================
      subroutine calc_flux1_mhd(nu,w,eng,flux,index)
        implicit none
#include "fortran_types.def"
        integer(kind=4) nu, index
        R_PREC w(nu), flux(nu), eng
        R_PREC den, pre, bb, ub, ux,uy,uz,bx,by,bz,hbb

        den = w(1)
        ux  = w(2)
        uy  = w(3)
        uz  = w(4)
        bx  = w(5)
        by  = w(6)
        bz  = w(7)
        pre = w(8)
        bb  = bx*bx + by*by + bz*bz
        hbb = 0.5_RKIND*bb
        ub  = ux*bx + uy*by + uz*bz

        if (index .eq. 1) then
c
c...  x-direction

          flux(1) = den*ux
          flux(2) = den*ux*ux + pre + hbb - bx*bx
          flux(3) = den*ux*uy             - bx*by
          flux(4) = den*ux*uz             - bx*bz
          flux(5) = 0._RKIND
          flux(6) = ux*by - bx*uy
          flux(7) = ux*bz - bx*uz
          flux(8) = ux*(pre + hbb + eng)  - bx*ub
        else if (index .eq. 2) then
c
c...  y-direction
          flux(1) = den*uy
          flux(4) = den*uy*ux             - by*bx
          flux(2) = den*uy*uy + pre + hbb - by*by
          flux(3) = den*uy*uz             - by*bz
          flux(7) = uy*bx - by*ux
          flux(5) = 0._RKIND
          flux(6) = uy*bz - by*uz
          flux(8) = uy*(pre + hbb + eng)  - by*ub
c
c... z-direction
        else if (index .eq. 3) then
          flux(1) = den*uz
          flux(3) = den*uz*ux             - bz*bx
          flux(4) = den*uz*uy             - bz*by
          flux(2) = den*uz*uz + pre + hbb - bz*bz
          flux(6) = uz*bx - bz*ux
          flux(7) = uz*by - bz*uy
          flux(5) = 0._RKIND
          flux(8) = uz*(pre + hbb + eng)  - bz*ub
        end if

        return
      end
c
c=======================================================================
c     Routine: calc_flux2_mhd
c     Evaluate the 8-component ideal MHD physical flux from lab-order
c     primitive state w = (rho, u_x, u_y, u_z, B_x, B_y, B_z, p) and
c     gm1 = gamma - 1 (code units, Heaviside-Lorentz B, p_mag=0.5*B^2).
c     Computes total energy density eng internally (omitting p/gm1 for
c     gm1 <= 1e-12). Unlike calc_flux1_mhd, outputs momentum and
c     induction components directly in lab (x, y, z) order with
c     flux(index + 4) = 0. Pure and thread-safe.
c=======================================================================
      subroutine calc_flux2_mhd(nu,w,flux,gm1,index)
        implicit none
#include "fortran_types.def"
        integer(kind=4) nu, index
        R_PREC w(nu), flux(nu), gm1, eng
        R_PREC den, pre, bb, ub, ux,uy,uz,bx,by,bz,hbb,uu

        den = w(1)
        ux  = w(2)
        uy  = w(3)
        uz  = w(4)
        bx  = w(5)
        by  = w(6)
        bz  = w(7)
        pre = w(8)
        bb  = bx*bx + by*by + bz*bz
        hbb = 0.5_RKIND*bb
        ub  = ux*bx + uy*by + uz*bz
        uu  = ux*ux + uy*uy + uz*uz
        if (gm1 .gt. 1.e-12_RKIND) then
          eng = pre/gm1 + hbb + 0.5_RKIND*den*uu
        else
          eng = hbb + 0.5_RKIND*den*uu
        end if

        if (index .eq. 1) then
c
c...  x-direction

          flux(1) = den*ux
          flux(2) = den*ux*ux + pre + hbb - bx*bx
          flux(3) = den*ux*uy             - bx*by
          flux(4) = den*ux*uz             - bx*bz
          flux(5) = 0._RKIND
          flux(6) = ux*by - bx*uy
          flux(7) = ux*bz - bx*uz
          flux(8) = ux*(pre + hbb + eng)  - bx*ub
        else if (index .eq. 2) then
c
c...  y-direction
          flux(1) = den*uy
          flux(2) = den*uy*ux             - by*bx
          flux(3) = den*uy*uy + pre + hbb - by*by
          flux(4) = den*uy*uz             - by*bz
          flux(5) = uy*bx - by*ux
          flux(6) = 0._RKIND
          flux(7) = uy*bz - by*uz
          flux(8) = uy*(pre + hbb + eng)  - by*ub
c
c... z-direction
        else if (index .eq. 3) then
          flux(1) = den*uz
          flux(2) = den*uz*ux             - bz*bx
          flux(3) = den*uz*uy             - bz*by
          flux(4) = den*uz*uz + pre + hbb - bz*bz
          flux(5) = uz*bx - bz*ux
          flux(6) = uz*by - bz*uy
          flux(7) = 0._RKIND
          flux(8) = uz*(pre + hbb + eng)  - bz*ub
        end if
        return
      end
c

c=======================================================================
c     Routine: calc_flux_mhd7
c     Evaluate only the first 7 ideal MHD flux components (mass,
c     momentum, and magnetic induction; total energy flux(8) is omitted
c     and gm1 is unused) from lab-order primitive state w (code units,
c     Heaviside-Lorentz B, p_mag = 0.5*B^2). Outputs components in lab
c     (x, y, z) order with flux(index + 4) = 0. Pure and thread-safe.
c=======================================================================
      subroutine calc_flux_mhd7(nu,w,flux,gm1,index)
        implicit none
#include "fortran_types.def"
        integer(kind=4) nu, index
        R_PREC w(nu), flux(nu), gm1
        R_PREC den, pre, bb, ux,uy,uz,bx,by,bz,hbb

        den = w(1)
        ux  = w(2)
        uy  = w(3)
        uz  = w(4)
        bx  = w(5)
        by  = w(6)
        bz  = w(7)
        pre = w(8)
        bb  = bx*bx + by*by + bz*bz
        hbb = 0.5_RKIND*bb

        if (index .eq. 1) then
c
c...  x-direction

          flux(1) = den*ux
          flux(2) = den*ux*ux + pre + hbb - bx*bx
          flux(3) = den*ux*uy             - bx*by
          flux(4) = den*ux*uz             - bx*bz
          flux(5) = 0._RKIND
          flux(6) = ux*by - bx*uy
          flux(7) = ux*bz - bx*uz
        else if (index .eq. 2) then
c
c...  y-direction
          flux(1) = den*uy
          flux(2) = den*uy*ux             - by*bx
          flux(3) = den*uy*uy + pre + hbb - by*by
          flux(4) = den*uy*uz             - by*bz
          flux(5) = uy*bx - by*ux
          flux(6) = 0._RKIND
          flux(7) = uy*bz - by*uz
c
c... z-direction
        else if (index .eq. 3) then
          flux(1) = den*uz
          flux(2) = den*uz*ux             - bz*bx
          flux(3) = den*uz*uy             - bz*by
          flux(4) = den*uz*uz + pre + hbb - bz*bz
          flux(5) = uz*bx - bz*ux
          flux(6) = uz*by - bz*uy
          flux(7) = 0._RKIND
        end if
        return
      end

c=======================================================================
c     Routine: prim2consv_mhd
c     Convert primitive w = (rho, u_x, u_y, u_z, B_x, B_y, B_z, p) to
c     conservative u = (rho, rho*u, B, E) in code units (Heaviside-
c     Lorentz magnetic energy 0.5*B^2) with gamm1 = gamma - 1 > 0. Pure.
c=======================================================================
      subroutine prim2consv_mhd(nu,w,u,gamm1)
        implicit none
#include "fortran_types.def"
        integer(kind=4) nu
        R_PREC  w(nu), u(nu), gamm1
        R_PREC  rho

        rho = w(1)
        u(1) = rho
c---  Momentum
        u(2) = rho*w(2)
        u(3) = rho*w(3)
        u(4) = rho*w(4)
c---  magnetic field
        u(5) = w(5)
        u(6) = w(6)
        u(7) = w(7)
c---  total energy
        u(8) = w(8)/gamm1+0.5_RKIND*rho*(w(2)*w(2)+w(3)*w(3)+w(4)*w(4)) +
     *       0.5_RKIND*(w(5)*w(5)+w(6)*w(6)+w(7)*w(7))

        return
      end

c=======================================================================
c     Routine: consv2prim_mhd
c     Convert conservative u = (rho, rho*u, B, E) to primitive
c     w = (rho, u_x, u_y, u_z, B_x, B_y, B_z, p) in code units
c     (Heaviside-Lorentz magnetic energy 0.5*B^2) with gamm1 = gamma - 1
c     and rho > 0 (no positivity or isothermal guard). Pure.
c=======================================================================
      subroutine consv2prim_mhd(nu,u,w,gamm1)
        implicit none
#include "fortran_types.def"
        integer(kind=4) nu
        R_PREC  w(nu), u(nu), gamm1
        R_PREC  rho

        rho = u(1)
        w(1) = rho
c---  Velocity
        w(2) = u(2)/rho
        w(3) = u(3)/rho
        w(4) = u(4)/rho
c---  magnetic field
        w(5) = u(5)
        w(6) = u(6)
        w(7) = u(7)
c---  total energy
        w(8) =gamm1*(u(8)-0.5_RKIND*rho*(w(2)*w(2)+w(3)*w(3)+w(4)*w(4)) -
     *       0.5_RKIND*(w(5)*w(5)+w(6)*w(6)+w(7)*w(7)))

        return
      end
c=========================================================================
