#include "fortran.def"
#include "phys_const.def"

!=======================================================================
!////////////////  SHARED STAR MAKER & FEEDBACK KERNELS  ///////////////
!
!  Single-source Fortran helpers shared across Cen-Ostriker / Kravtsov
!  star_maker*.F and star_feedback*.F routines.
!
!=======================================================================

subroutine sm_vel_div(nx, ny, nz, u, v, w, i, j, k, imethod, dvx, dvy, dvz, div)
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  integer(kind=4), intent(in) :: nx, ny, nz, i, j, k, imethod
  R_PREC, intent(in) :: u(nx, ny, nz), v(nx, ny, nz), w(nx, ny, nz)
  R_PREC, intent(out) :: dvx, dvy, dvz, div

  if (imethod .eq. 2) then
    dvx = u(i + 1, j, k) - u(i, j, k)
    dvy = v(i, j + 1, k) - v(i, j, k)
    dvz = w(i, j, k + 1) - w(i, j, k)
  else
    dvx = u(i + 1, j, k) - u(i - 1, j, k)
    dvy = v(i, j + 1, k) - v(i, j - 1, k)
    dvz = w(i, j, k + 1) - w(i, j, k - 1)
  end if
  div = dvx + dvy + dvz
end subroutine sm_vel_div

!-----------------------------------------------------------------------

! Computes Hopkins et al. (2013) virial self-binding parameter alpha from
! velocity-gradient components and cell baryon density rho_cell (code units).
! imethod == 2 selects ZEUS face-staggered differences (step dx) over centered
! differences (step 2*dx); d1, x1, v1 convert code units to CGS.
subroutine sm_hopkins_selfbound(dvx, dvy, dvz, div, rho_cell, d1, x1, v1, dx, imethod, alpha)
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  R_PREC, intent(in) :: dvx, dvy, dvz, div, rho_cell, d1, x1, v1, dx
  integer(kind=4), intent(in) :: imethod
  R_PREC, intent(out) :: alpha

  R_PREC, parameter :: betaprime = 0.5_RKIND
  R_PREC :: gradscale, divvel2, curlvel2

  if (imethod .eq. 2) then
    gradscale = (v1/(x1*dx))**2
  else
    gradscale = 0.25_RKIND*(v1/(x1*dx))**2
  end if
  divvel2 = div*div*gradscale
  curlvel2 = 2.0_RKIND*gradscale* &
             (dvx*dvx + dvy*dvy + dvz*dvz - dvy*dvz - dvx*dvz - dvy*dvx)
  alpha = betaprime*(divvel2 + curlvel2)/(GravConst*rho_cell*d1)
end subroutine sm_hopkins_selfbound

!-----------------------------------------------------------------------

! Computes local free-fall dynamical time tdyn (code units) from combined
! baryon and dark-matter density, cell baryon mass bmass (Msun), and isothermal
! Jeans mass jeanmass (Msun) at temp_cell (K), using code-to-CGS d1, x1, t1.
subroutine sm_tdyn_and_jeans(rho_b, rho_dm, temp_cell, dx, d1, x1, t1, tdyn, bmass, jeanmass)
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
#include "fortran_types.def"

  R_PREC, intent(in) :: rho_b, rho_dm, temp_cell, dx, d1, x1, t1
  R_PREC, intent(out) :: tdyn, bmass, jeanmass

  R_PREC :: dtot, isosndsp2

  dtot = (rho_b + rho_dm)*d1
  tdyn = sqrt(3.0_RKIND*pi_val/32.0_RKIND/GravConst/dtot)/t1
  bmass = rho_b*real(d1, kind=real64)*real(x1*dx, kind=real64)**3/SolarMass
  isosndsp2 = sndspdC*temp_cell
  jeanmass = pi_val/(6.0_RKIND*sqrt(rho_b*real(d1, kind=real64)))* &
             real(pi_val*isosndsp2/GravConst, kind=real64)**1.5_RKIND &
             /SolarMass
end subroutine sm_tdyn_and_jeans

!-----------------------------------------------------------------------

! Decides whether a candidate cell forms a star particle against minimum mass
! smthresh (Msun). When starfraction * bmass < smthresh and use_stochastic == 1,
! unresolved mass accumulates in caller-maintained sformsum (Msun) until it
! reaches smthresh, capping starfraction at 0.5 and decrementing sformsum.
! Pure scalar helper; caller manages thread-locality of sformsum.
subroutine sm_star_fraction_threshold(bmass, smthresh, use_stochastic, &
                                      starfraction, sformsum, make_star)
  implicit none
#include "fortran_types.def"

  R_PREC, intent(in) :: bmass, smthresh
  integer(kind=4), intent(in) :: use_stochastic
  R_PREC, intent(inout) :: starfraction, sformsum
  integer(kind=4), intent(out) :: make_star

  make_star = 1
  if (starfraction*bmass .lt. smthresh) then
    if (use_stochastic .eq. 1) then
      sformsum = sformsum + starfraction*bmass
      if (sformsum .lt. smthresh) then
        make_star = 0
      else
        starfraction = min(smthresh/bmass, 0.5_RKIND)
        sformsum = sformsum - starfraction*bmass
      end if
    else
      make_star = 0
    end if
  end if
end subroutine sm_star_fraction_threshold

!-----------------------------------------------------------------------

! Populates a new star particle at cell center (i, j, k) from origin
! (xstart, ystart, zstart) and zone width dx (code units), and depletes cell
! density d(i, j, k) by starfraction. Sets particle mass to
! starfraction * mass_scale * d(i, j, k), creation time t (narrowed to RKIND),
! dynamical time tdyn, face-averaged velocity for ZEUS (imethod == 2) or
! cell-centered velocity otherwise, and metallicity when imetal == 1.
subroutine sm_populate_new_star(nx, ny, nz, d, u, v, w, metal, i, j, k, &
                                imetal, imethod, dx, t, xstart, ystart, zstart, &
                                starfraction, mass_scale, tdyn, &
                                xp_out, yp_out, zp_out, up_out, vp_out, wp_out, &
                                mp_out, tcp_out, tdp_out, metalf_out)
  implicit none
#include "fortran_types.def"

  integer(kind=4), intent(in) :: nx, ny, nz, i, j, k, imetal, imethod
  R_PREC, intent(inout) :: d(nx, ny, nz)
  R_PREC, intent(in) :: u(nx, ny, nz), v(nx, ny, nz), w(nx, ny, nz), metal(nx, ny, nz)
  R_PREC, intent(in) :: dx, starfraction, mass_scale, tdyn
  P_PREC, intent(in) :: t, xstart, ystart, zstart
  P_PREC, intent(out) :: xp_out, yp_out, zp_out
  R_PREC, intent(out) :: up_out, vp_out, wp_out, mp_out, tcp_out, tdp_out, metalf_out

  mp_out = starfraction*mass_scale*d(i, j, k)
  tcp_out = real(t, kind=RKIND)
  tdp_out = tdyn
  xp_out = xstart + (real(i, kind=RKIND) - 0.5_RKIND)*dx
  yp_out = ystart + (real(j, kind=RKIND) - 0.5_RKIND)*dx
  zp_out = zstart + (real(k, kind=RKIND) - 0.5_RKIND)*dx
  if (imethod .eq. 2) then
    up_out = 0.5_RKIND*(u(i, j, k) + u(i + 1, j, k))
    vp_out = 0.5_RKIND*(v(i, j, k) + v(i, j + 1, k))
    wp_out = 0.5_RKIND*(w(i, j, k) + w(i, j, k + 1))
  else
    up_out = u(i, j, k)
    vp_out = v(i, j, k)
    wp_out = w(i, j, k)
  end if
  if (imetal .eq. 1) then
    metalf_out = metal(i, j, k)
  else
    metalf_out = 0.0_RKIND
  end if
  d(i, j, k) = (1.0_RKIND - starfraction)*d(i, j, k)
end subroutine sm_populate_new_star

!-----------------------------------------------------------------------

! Computes the density-weighted average velocity (up_out, vp_out, wp_out) in
! code units over host cell (i, j, k) and its six face-adjacent neighbors.
! For ZEUS (imethod == 2), averages bracketing staggered faces per neighbor,
! accessing up to i+2, j+2, and k+2 (caller must guarantee stencil bounds).
! Read-only helper with no shared-state mutation.
subroutine sm_avg_neighbor_vel(nx, ny, nz, d, u, v, w, i, j, k, imethod, &
                               up_out, vp_out, wp_out)
  implicit none
#include "fortran_types.def"

  integer(kind=4), intent(in) :: nx, ny, nz, i, j, k, imethod
  R_PREC, intent(in) :: d(nx, ny, nz), u(nx, ny, nz), v(nx, ny, nz), w(nx, ny, nz)
  R_PREC, intent(out) :: up_out, vp_out, wp_out

  R_PREC :: dsum

  dsum = d(i, j, k) + d(i - 1, j, k) + d(i + 1, j, k) + &
         d(i, j - 1, k) + d(i, j + 1, k) + &
         d(i, j, k - 1) + d(i, j, k + 1)

  ! ZEUS (imethod == 2) stores face-staggered velocities; average bracketing
  ! faces for each cell in the 7-cell density-weighted stencil.
  if (imethod .eq. 2) then
    up_out = (0.5_RKIND*(u(i, j, k) + u(i + 1, j, k))*d(i, j, k) + &
              0.5_RKIND*(u(i - 1, j, k) + u(i, j, k))*d(i - 1, j, k) + &
              0.5_RKIND*(u(i + 1, j, k) + u(i + 2, j, k))*d(i + 1, j, k) + &
              0.5_RKIND*(u(i, j + 1, k) + u(i + 1, j + 1, k))*d(i, j + 1, k) + &
              0.5_RKIND*(u(i, j - 1, k) + u(i + 1, j - 1, k))*d(i, j - 1, k) + &
              0.5_RKIND*(u(i, j, k + 1) + u(i + 1, j, k + 1))*d(i, j, k + 1) + &
              0.5_RKIND*(u(i, j, k - 1) + u(i + 1, j, k - 1))*d(i, j, k - 1))/dsum

    vp_out = (0.5_RKIND*(v(i, j, k) + v(i, j + 1, k))*d(i, j, k) + &
              0.5_RKIND*(v(i - 1, j, k) + v(i - 1, j + 1, k))*d(i - 1, j, k) + &
              0.5_RKIND*(v(i + 1, j, k) + v(i + 1, j + 1, k))*d(i + 1, j, k) + &
              0.5_RKIND*(v(i, j + 1, k) + v(i, j + 2, k))*d(i, j + 1, k) + &
              0.5_RKIND*(v(i, j - 1, k) + v(i, j, k))*d(i, j - 1, k) + &
              0.5_RKIND*(v(i, j, k + 1) + v(i, j + 1, k + 1))*d(i, j, k + 1) + &
              0.5_RKIND*(v(i, j, k - 1) + v(i, j + 1, k - 1))*d(i, j, k - 1))/dsum

    wp_out = (0.5_RKIND*(w(i, j, k) + w(i, j, k + 1))*d(i, j, k) + &
              0.5_RKIND*(w(i - 1, j, k) + w(i - 1, j, k + 1))*d(i - 1, j, k) + &
              0.5_RKIND*(w(i + 1, j, k) + w(i + 1, j, k + 1))*d(i + 1, j, k) + &
              0.5_RKIND*(w(i, j + 1, k) + w(i, j + 1, k + 1))*d(i, j + 1, k) + &
              0.5_RKIND*(w(i, j - 1, k) + w(i, j - 1, k + 1))*d(i, j - 1, k) + &
              0.5_RKIND*(w(i, j, k + 1) + w(i, j, k + 2))*d(i, j, k + 1) + &
              0.5_RKIND*(w(i, j, k - 1) + w(i, j, k))*d(i, j, k - 1))/dsum
    ! Collocated hydro schemes store cell-centered velocities directly on the
    ! 7-cell stencil.
  else
    up_out = (u(i, j, k)*d(i, j, k) + &
              u(i - 1, j, k)*d(i - 1, j, k) + u(i + 1, j, k)*d(i + 1, j, k) + &
              u(i, j - 1, k)*d(i, j - 1, k) + u(i, j + 1, k)*d(i, j + 1, k) + &
              u(i, j, k - 1)*d(i, j, k - 1) + u(i, j, k + 1)*d(i, j, k + 1))/dsum

    vp_out = (v(i, j, k)*d(i, j, k) + &
              v(i - 1, j, k)*d(i - 1, j, k) + v(i + 1, j, k)*d(i + 1, j, k) + &
              v(i, j - 1, k)*d(i, j - 1, k) + v(i, j + 1, k)*d(i, j + 1, k) + &
              v(i, j, k - 1)*d(i, j, k - 1) + v(i, j, k + 1)*d(i, j, k + 1))/dsum

    wp_out = (w(i, j, k)*d(i, j, k) + &
              w(i - 1, j, k)*d(i - 1, j, k) + w(i + 1, j, k)*d(i + 1, j, k) + &
              w(i, j - 1, k)*d(i, j - 1, k) + w(i, j + 1, k)*d(i, j + 1, k) + &
              w(i, j, k - 1)*d(i, j, k - 1) + w(i, j, k + 1)*d(i, j, k + 1))/dsum
  end if
end subroutine sm_avg_neighbor_vel

!-----------------------------------------------------------------------

! Evaluates the Cen & Ostriker (1992) exponential-delay feedback mass formed
! over timestep dt (code units) for a star particle of mass mp_val (code
! density), creation time tcp_val, and dynamical time tdp_val with total ejecta
! fraction m_eject. Exits with active = 0 when (t - tcp_val)/tdp_val > 12;
! otherwise recovers minitial and caps mform at mp_val (floored at 0 if
! clamp_zero == 1). Pure scalar helper.
subroutine sf_cen_ostriker_mform(t, dt, tcp_val, tdp_val, mp_val, m_eject, &
                                 clamp_zero, minitial, mform, active)
  implicit none
#include "fortran_types.def"

  P_PREC, intent(in) :: t
  R_PREC, intent(in) :: dt, tcp_val, tdp_val, mp_val, m_eject
  integer(kind=4), intent(in) :: clamp_zero
  R_PREC, intent(out) :: minitial, mform
  integer(kind=4), intent(out) :: active

  R_PREC :: xv1, xv2

  xv1 = real((t - tcp_val)/tdp_val, kind=RKIND)
  if (xv1 .gt. 12.0_RKIND) then
    minitial = 0.0_RKIND
    mform = 0.0_RKIND
    active = 0
    return
  end if
  xv2 = real((t + dt - tcp_val)/tdp_val, kind=RKIND)
  minitial = mp_val/ &
             (1.0_RKIND - m_eject*(1.0_RKIND - (1.0_RKIND + xv1)*exp(-xv1)))
  mform = minitial*((1.0_RKIND + xv1)*exp(-xv1) - &
                    (1.0_RKIND + xv2)*exp(-xv2))
  if (clamp_zero .eq. 1) then
    mform = max(min(mform, mp_val), 0.0_RKIND)
  else
    mform = min(mform, mp_val)
  end if
  active = 1
end subroutine sf_cen_ostriker_mform

!-----------------------------------------------------------------------

! Maps star position (xp_val, yp_val, zp_val) in code units to 1-based Fortran
! host cell indices (i, j, k) given grid origin (xstart, ystart, zstart) and
! zone width dx. Sets in_bounds = 1 inside [1..nx, 1..ny, 1..nz], else 0.
subroutine sf_locate_host_cell(xp_val, yp_val, zp_val, xstart, ystart, zstart, &
                               dx, nx, ny, nz, i, j, k, in_bounds)
  implicit none
#include "fortran_types.def"

  P_PREC, intent(in) :: xp_val, yp_val, zp_val, xstart, ystart, zstart
  R_PREC, intent(in) :: dx
  integer(kind=4), intent(in) :: nx, ny, nz
  integer(kind=4), intent(out) :: i, j, k, in_bounds

  i = int((xp_val - xstart)/dx, kind=4) + 1
  j = int((yp_val - ystart)/dx, kind=4) + 1
  k = int((zp_val - zstart)/dx, kind=4) + 1

  if (i .lt. 1 .or. i .gt. nx .or. j .lt. 1 .or. j .gt. ny &
      .or. k .lt. 1 .or. k .gt. nz) then
    in_bounds = 0
  else
    in_bounds = 1
  end if
end subroutine sf_locate_host_cell

!-----------------------------------------------------------------------

! Clamps distributed-feedback stencil center (i, j, k) inward when
! distrad > 0 so the cube of half-width distrad fits inside the non-buffer
! active domain [1 + ibuff + distrad, n - ibuff - distrad].
subroutine sf_clamp_dist_center(i, j, k, nx, ny, nz, ibuff, distrad)
  implicit none
#include "fortran_types.def"

  integer(kind=4), intent(inout) :: i, j, k
  integer(kind=4), intent(in) :: nx, ny, nz, ibuff, distrad

  if (distrad .gt. 0) then
    i = max(1 + ibuff + distrad, min(nx - ibuff - distrad, i))
    j = max(1 + ibuff + distrad, min(ny - ibuff - distrad, j))
    k = max(1 + ibuff + distrad, min(nz - ibuff - distrad, k))
  end if
end subroutine sf_clamp_dist_center

!-----------------------------------------------------------------------

! Deposits ejecta mass density dm_cell and momentum dm_cell * (up, vp, wp)
! into one cell (code units) and updates cell-centered velocity. For non-ZEUS
! dual-energy runs (imethod /= 2, idual == 1), resets te_cell from kinetic
! energy plus ge_cell (hydro-only; MHD callers must preserve 0.5*B^2/rho).
subroutine sf_deposit_momentum_and_te(d_cell, u_cell, v_cell, w_cell, te_cell, ge_cell, &
                                      dm_cell, up_val, vp_val, wp_val, idual, imethod)
  implicit none
#include "fortran_types.def"

  R_PREC, intent(inout) :: d_cell, u_cell, v_cell, w_cell, te_cell
  R_PREC, intent(in) :: ge_cell, dm_cell, up_val, vp_val, wp_val
  integer(kind=4), intent(in) :: idual, imethod

  u_cell = u_cell*d_cell + dm_cell*up_val
  v_cell = v_cell*d_cell + dm_cell*vp_val
  w_cell = w_cell*d_cell + dm_cell*wp_val
  d_cell = d_cell + dm_cell
  u_cell = u_cell/d_cell
  v_cell = v_cell/d_cell
  w_cell = w_cell/d_cell

  ! Note: hydro-only (no B field in signature); if UseMHD != 0, preserve 0.5*B^2/rho separately.
  if (imethod .ne. 2 .and. idual .eq. 1) then
    te_cell = 0.5_RKIND*(u_cell**2 + v_cell**2 + w_cell**2) + ge_cell
  end if
end subroutine sf_deposit_momentum_and_te

!-----------------------------------------------------------------------

! Deposits mass density dm_cell, specific energy energy_spec, metal density
! delta_metal (if imetal == 1), and momentum at (up_val, vp_val, wp_val) into
! one cell (code units). Existing te_cell/ge_cell dilute by
! d_cell / (d_cell + dm_cell) before adding energy_spec; momentum and
! dual-energy te_cell consistency delegate to sf_deposit_momentum_and_te.
subroutine sf_deposit_cell_feedback(d_cell, u_cell, v_cell, w_cell, te_cell, ge_cell, &
                                    metal_cell, dm_cell, energy_spec, delta_metal, &
                                    up_val, vp_val, wp_val, idual, imetal, imethod)
  implicit none
#include "fortran_types.def"

  R_PREC, intent(inout) :: d_cell, u_cell, v_cell, w_cell, te_cell, ge_cell, metal_cell
  R_PREC, intent(in) :: dm_cell, energy_spec, delta_metal, up_val, vp_val, wp_val
  integer(kind=4), intent(in) :: idual, imetal, imethod

  R_PREC :: dratio

  dratio = d_cell/(d_cell + dm_cell)
  te_cell = te_cell*dratio + energy_spec
  if (idual .eq. 1) then
    ge_cell = ge_cell*dratio + energy_spec
  end if
  if (imetal .eq. 1) then
    metal_cell = (metal_cell*d_cell + delta_metal)/(d_cell + dm_cell)
  end if
  call sf_deposit_momentum_and_te(d_cell, u_cell, v_cell, w_cell, te_cell, ge_cell, &
                                  dm_cell, up_val, vp_val, wp_val, idual, imethod)
end subroutine sf_deposit_cell_feedback

!-----------------------------------------------------------------------

! Deposits distributed feedback mass density distmass, energy density energy,
! metal densities delta_metal / delta_metal_snia, and momentum into one stencil
! cell (code units). If crmodel > 0, routes fraction crfeedback of energy to
! cosmic-ray energy density cr_cell (undiluted) and the rest to thermal/total
! specific energy. Mirrors metal_cell to z1_cell/z2_cell when imulti_metals == 1,
! then calls sf_deposit_momentum_and_te.
subroutine sf_deposit_dist_cell(d_cell, te_cell, ge_cell, u_cell, v_cell, w_cell, &
                                metal_cell, z1_cell, z2_cell, snia_cell, cr_cell, &
                                distmass, energy, delta_metal, delta_metal_snia, &
                                up_val, vp_val, wp_val, idual, imetal, imulti_metals, &
                                imetalSNIa, imethod, crmodel, crfeedback)
  implicit none
#include "fortran_types.def"

  R_PREC, intent(inout) :: d_cell, te_cell, ge_cell, u_cell, v_cell, w_cell
  R_PREC, intent(inout) :: metal_cell, z1_cell, z2_cell, snia_cell, cr_cell
  R_PREC, intent(in) :: distmass, energy, delta_metal, delta_metal_snia
  R_PREC, intent(in) :: up_val, vp_val, wp_val, crfeedback
  integer(kind=4), intent(in) :: idual, imetal, imulti_metals, imetalSNIa, imethod, crmodel

  R_PREC :: dratio, thermal_energy

  dratio = 1.0_RKIND/(d_cell + distmass)
  if (crmodel .gt. 0) then
    thermal_energy = energy*(1.0_RKIND - crfeedback)
    cr_cell = cr_cell + energy*crfeedback
  else
    thermal_energy = energy
  end if
  te_cell = ((te_cell*d_cell) + thermal_energy)*dratio
  if (idual .eq. 1) then
    ge_cell = ((ge_cell*d_cell) + thermal_energy)*dratio
  end if

  if (imetalSNIa .eq. 1) then
    snia_cell = (snia_cell*d_cell + delta_metal_snia)*dratio
  end if
  if (imetal .eq. 1) then
    metal_cell = (metal_cell*d_cell + delta_metal)*dratio
    if (imulti_metals .eq. 1) then
      z1_cell = metal_cell
      z2_cell = metal_cell
    end if
  end if

  call sf_deposit_momentum_and_te(d_cell, u_cell, v_cell, w_cell, te_cell, ge_cell, &
                                  distmass, up_val, vp_val, wp_val, idual, imethod)
end subroutine sf_deposit_dist_cell

!-----------------------------------------------------------------------

! Applies sf_deposit_dist_cell over the 3D diamond stencil centered at
! (i, j, k) with cubic half-width distrad and Manhattan radius <= diststep.
! Deposits identical per-cell quantities (distmass, energy, delta_metal,
! delta_metal_snia, code units) and particle velocity (up_val, vp_val, wp_val).
! Caller must clamp (i, j, k) via sf_clamp_dist_center before invocation.
subroutine sf_deposit_distributed_feedback(nx, ny, nz, d, te, ge, u, v, w, &
                                           metal, zfield1, zfield2, metalSNIa, cr, &
                                           i, j, k, distrad, diststep, &
                                           distmass, energy, delta_metal, delta_metal_snia, &
                                           up_val, vp_val, wp_val, idual, imetal, &
                                           imulti_metals, imetalSNIa, imethod, &
                                           crmodel, crfeedback)
  implicit none
#include "fortran_types.def"

  integer(kind=4), intent(in) :: nx, ny, nz, i, j, k, distrad, diststep
  integer(kind=4), intent(in) :: idual, imetal, imulti_metals, imetalSNIa, imethod, crmodel
  R_PREC, intent(inout) :: d(nx, ny, nz), te(nx, ny, nz), ge(nx, ny, nz)
  R_PREC, intent(inout) :: u(nx, ny, nz), v(nx, ny, nz), w(nx, ny, nz)
  R_PREC, intent(inout) :: metal(nx, ny, nz), zfield1(nx, ny, nz), zfield2(nx, ny, nz)
  R_PREC, intent(inout) :: metalSNIa(nx, ny, nz), cr(nx, ny, nz)
  R_PREC, intent(in) :: distmass, energy, delta_metal, delta_metal_snia
  R_PREC, intent(in) :: up_val, vp_val, wp_val, crfeedback

  integer(kind=4) :: ic, jc, kc, stepk, stepj, cellstep

  do kc = k - distrad, k + distrad
    stepk = abs(kc - k)
    do jc = j - distrad, j + distrad
      stepj = stepk + abs(jc - j)
      do ic = i - distrad, i + distrad
        cellstep = stepj + abs(ic - i)
        if (cellstep .le. diststep) then
          call sf_deposit_dist_cell(d(ic, jc, kc), te(ic, jc, kc), ge(ic, jc, kc), &
                                    u(ic, jc, kc), v(ic, jc, kc), w(ic, jc, kc), &
                                    metal(ic, jc, kc), zfield1(ic, jc, kc), &
                                    zfield2(ic, jc, kc), metalSNIa(ic, jc, kc), &
                                    cr(ic, jc, kc), distmass, energy, delta_metal, &
                                    delta_metal_snia, up_val, vp_val, wp_val, &
                                    idual, imetal, imulti_metals, imetalSNIa, &
                                    imethod, crmodel, crfeedback)
        end if
      end do
    end do
  end do
end subroutine sf_deposit_distributed_feedback
