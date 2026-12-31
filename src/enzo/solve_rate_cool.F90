#include "fortran.def"
#include "phys_const.def"
#include "error.def"

!=======================================================================
!=====================  SUBROUTINE SOLVE_RATE  =========================

  subroutine solve_rate_cool( &
    d, e, ge, u, v, w, de, &
    HI, HII, HeI, HeII, HeIII, &
    in, jn, kn, nratec, iexpand, imethod, &
    idual, ispecies, imetal, imcool, idust, idim, &
    is, js, ks, ie, je, ke, imax, ih2co, ipiht, igammah, &
    dx, dt, aye, redshift, temstart, temend, &
    utem, uxyz, uaye, urho, utim, &
    eta1, eta2, gamma, fh, dtoh, z_solar, &
    k1a, k2a, k3a, k4a, k5a, k6a, k7a, k8a, k9a, k10a, &
    k11a, k12a, k13a, k13dda, k14a, k15a, &
    k16a, k17a, k18a, k19a, k22a, &
    k24, k25, k26, k27, k28, k29, k30, k31, &
    k50a, k51a, k52a, k53a, k54a, k55a, k56a, &
    ndratec, dtemstart, dtemend, h2dusta, &
    ncrna, ncrd1a, ncrd2a, &
    ceHIa, ceHeIa, ceHeIIa, ciHIa, ciHeIa, &
    ciHeISa, ciHeIIa, reHIIa, reHeII1a, &
    reHeII2a, reHeIIIa, brema, compa, gammaha, &
    comp_xraya, comp_temp, piHI, piHeI, piHeII, &
    HM, H2I, H2II, DI, DII, HDI, metal, &
    hyd01ka, h2k01a, vibha, rotha, rotla, &
    gpldla, gphdla, hdltea, hdlowa, &
    gaHIa, gaH2a, gaHea, gaHpa, gaela, &
    gasgra, metala, n_xe, xe_start, xe_end, &
    inutot, iradtype, nfreq, imetalregen, &
    iradshield, avgsighp, avgsighep, avgsighe2p, &
    iradtrans, iradcoupled, iradstep, ierr, irt_honly, &
    kphHI, kphHeI, kphHeII, kdissH2I, photogamma, &
    ih2optical, ih2limiter, iciecool, ithreebody, ciecoa, &
    icmbTfloor, iClHeat, &
    clEleFra, clGridRank, clGridDim, &
    clPar1, clPar2, clPar3, clPar4, clPar5, &
    clDataSize, clCooling, clHeating)
!
!  SOLVE MULTI-SPECIES RATE EQUATIONS AND RADIATIVE COOLING
!
!  written by: Yu Zhang, Peter Anninos and Tom Abel
!  date:
!  modified1:  January, 1996 by Greg Bryan; converted to KRONOS
!  modified2:  October, 1996 by GB; adapted to AMR
!  modified3:  May,     1999 by GB and Tom Abel, 3bodyH2, solver, HD
!  modified4:  June,    2005 by GB to solve rate & cool at same time
!  modified5:  April,   2009 by JHW to include radiative transfer
!  modified6:  September, 2009 by BDS to include cloudy cooling
!  modified7:  June,    2011 by JHW conversion to F90
!
!  PURPOSE:
!    Solve the multi-species rate and cool equations.
!
!  INPUTS:
!    in,jn,kn - dimensions of 3D fields
!
!    d        - total density field
!    de       - electron density field
!    HI,HII   - H density fields (neutral & ionized)
!    HeI/II/III - He density fields
!    DI/II    - D density fields (neutral & ionized)
!    HDI      - neutral HD molecule density field
!    HM       - H- density field
!    H2I      - H_2 (molecular H) density field
!    H2II     - H_2+ density field
!    kph*     - photoionization fields
!    gamma*   - photoheating fields
!
!    is,ie    - start and end indices of active region (zero based)
!    idual    - dual energy formalism flag (0 = off, 1 = on)
!    iexpand  - comoving coordinates flag (0 = off, 1 = on)
!    idim     - dimensionality (rank) of problem
!    ispecies - chemistry module (1 - H/He only, 2 - molecular H, 3 - D)
!    iradshield - flag for crude radiative shielding correction
!    iradtype - type of radiative field (only used if = 8)
!    imetal   - flag if metal field is active (0 = no, 1 = yes)
!    imcool   - flag if there is metal cooling
!    idust    - flag for H2 formation on dust grains
!    imethod  - Hydro method (0 = PPMDE, 2 = ZEUS-type)
!    ih2co    - flag to include H2 cooling (1 = on, 0 = off)
!    ipiht    - flag to include photoionization heating (1 = on, 0 = off)
!    iradtrans - flag to include radiative transfer (1 = on, 0 = off)
!    iradcoupled - flag to indicate coupled radiative transfer
!    iradstep - flag to indicate intermediate coupled radiative transfer timestep
!
!    fh       - Hydrogen mass fraction (typically 0.76)
!    dtoh     - Deuterium to H mass ratio
!    z_solar  - Solar metal mass fraction
!    dt       - timestep to integrate over
!    aye      - expansion factor (in code units)
!
!    utim     - time units (i.e. code units to CGS conversion factor)
!    uaye     - expansion factor conversion factor (uaye = 1/(1+zinit))
!    urho     - density units
!    uxyz     - length units
!    utem     - temperature(-like) units
!
!    temstart, temend - start and end of temperature range for rate table
!    nratec   - dimensions of chemical rate arrays (functions of temperature)
!    dtemstart, dtemend - start and end of dust temperature range
!    ndratec  - extra dimension for H2 formation on dust rate (dust temperature)
!
!    icmbTfloor - flag to include temperature floor from cmb
!    iClHeat    - flag to include cloudy heating
!    clEleFra   - parameter to account for additional electrons from metals
!    clGridRank - rank of cloudy cooling data grid
!    clGridDim  - array containing dimensions of cloudy data
!    clPar1, clPar2, clPar3, clPar4, clPar5 - arrays containing cloudy grid parameter values
!    clDataSize - total size of flattened 1D cooling data array
!    clCooling  - cloudy cooling data
!    clHeating  - cloudy heating data
!
!  OUTPUTS:
!    update chemical rate densities (HI, HII, etc)
!
!  PARAMETERS:
!    itmax   - maximum allowed sub-cycle iterations
!    mh      - H mass in cgs units
!
!-----------------------------------------------------------------------

    use, intrinsic :: iso_fortran_env, only: error_unit, real64, output_unit
    implicit none
#include "fortran_types.def"

!  General Arguments

    integer(kind=4), intent(in) :: in, jn, kn, is, js, ks, ie, je, ke, nratec, &
                                   imethod, idual, iexpand, ih2co, ipiht, ispecies, imetal, idim, &
                                   iradtype, nfreq, imetalregen, iradshield, iradtrans, &
                                   iradcoupled, iradstep, n_xe, imcool, idust, irt_honly, &
                                   igammah, ih2optical, ih2limiter, iciecool, ithreebody, imax, &
                                   ndratec
    R_PREC, intent(in) :: dx
    R_PREC, intent(in) :: dt, aye, temstart, temend, eta1, eta2, gamma, &
      utim, uxyz, uaye, urho, utem, fh, dtoh, xe_start, xe_end, &
      dtemstart, dtemend, z_solar, redshift
    integer(kind=4), intent(out) :: ierr

!  Density, energy and velocity fields fields

    R_PREC, intent(inout), dimension(in, jn, kn) :: &
      de, HI, HII, HeI, HeII, HeIII, HM, H2I, H2II, DI, DII, HDI, &
      d, ge, e, u, v, w, metal

!  Radiation fields

    R_PREC, intent(in), dimension(in, jn, kn) :: &
      kphHI, kphHeI, kphHeII, kdissH2I, photogamma

!  Cooling tables (coolings rates as a function of temperature)

    R_PREC, intent(in), dimension(nratec) :: &
      hyd01ka, h2k01a, vibha, rotha, rotla, gpldla, gphdla, hdltea, &
      hdlowa, gaHIa, gaH2a, gaHea, gaHpa, gaela, ciecoa, ceHIa, &
      ceHeIa, ceHeIIa, ciHIa, ciHeIa, ciHeISa, ciHeIIa, reHIIa, &
      reHeII1a, reHeII2a, reHeIIIa, brema, gasgra
    R_PREC, intent(in), dimension(nratec, n_xe) :: metala
    R_PREC, intent(in) :: inutot(nfreq)
    R_PREC, intent(in) :: compa, piHI, piHeI, piHeII, comp_xraya, comp_temp, &
      avgsighp, avgsighep, avgsighe2p, gammaha

!  Chemistry tables (rates as a function of temperature)

    R_PREC, intent(in), dimension(nratec) :: &
      k1a, k2a, k3a, k4a, k5a, k6a, k7a, k8a, k9a, &
      k10a, k11a, k12a, k13a, k14a, k15a, k16a, k17a, k18a, &
      k19a, k22a, k50a, k51a, k52a, k53a, k54a, k55a, k56a, &
      ncrna, ncrd1a, ncrd2a
    R_PREC, intent(in) :: k13dda(nratec, 7)
    R_PREC, intent(in) :: k24, k25, k26, k27, k28, k29, k30, k31
    R_PREC, intent(in) :: h2dusta(nratec, ndratec)

!  Cloudy cooling data

    integer(kind=4), intent(in) :: icmbTfloor, iClHeat, clGridRank, clDataSize
    integer(kind=4), intent(in) :: clGridDim(clGridRank)
    R_PREC, intent(in) :: clEleFra
    R_PREC, intent(in) :: clPar1(clGridDim(1)), clPar2(clGridDim(2)), &
      clPar3(clGridDim(3)), clPar4(clGridDim(4)), &
      clPar5(clGridDim(5))
    R_PREC, intent(in), dimension(clDataSize) :: clCooling, clHeating

!  Parameters

    integer(kind=4), parameter :: itmax = 10000

#ifdef CONFIG_BFLOAT_4
    R_PREC, parameter :: tolerance = 1.0e-5_RKIND
#endif

#ifdef CONFIG_BFLOAT_8
    R_PREC, parameter :: tolerance = 1.0e-10_RKIND
#endif

!  Locals

    integer(kind=4) :: i, j, k, iter, nthreads
!$  integer(kind=4), external :: enzo_omp_inner_threads
    integer(kind=4) :: clGridDim1, clGridDim2, clGridDim3, clGridDim4, clGridDim5
    logical(kind=4) :: rescaled_de
    R_PREC :: ttmin, dom, energy, comp1, comp2, olddtit, &
      hm_denom, hm_eff, h2_sc, h2_ac, h2_dot_abs, h2_eps_eff, h2_denom, &
      dt_cool_val, k13_lo, k13_hi, k13_mid, s13, w13, sens, &
      metalfree_sub, totalH_sub, targetH_sub, cH_sub, &
      totalHe_sub, targetHe_sub, cHe_sub
    real(kind=real64) :: coolunit, dbase1, tbase1, xbase1, chunit, uvel
    real(kind=real64) :: box_proper_cgs, dx_proper_cgs
    real(kind=real64) :: heq1, heq2, eqk221, eqk222, eqk131, eqk132, &
                         eqt1, eqt2, eqtdef, dheq, heq, dlogtem

    !  row temporaries (persistent per-thread contiguous 2D workspaces
    !  to cut 85+ threadprivate allocatable descriptors down to 5)

    integer(kind=4), parameter :: WS_T1 = 1, WS_T2 = 2, WS_LOGTEM = 3, WS_TDEF = 4, &
                                WS_DTIT = 5, WS_TTOT = 6, WS_P2D = 7, WS_TGAS = 8, WS_TGASOLD = 9, &
                                  WS_TDUST = 10, WS_METAL = 11, WS_RHOH = 12, &
                           WS_HIP = 13, WS_HIIP = 14, WS_HEIP = 15, WS_HEIIP = 16, WS_HEIIIP = 17, &
                             WS_HMP = 18, WS_H2IP = 19, WS_H2IIP = 20, WS_DEP = 21, WS_DEDOT = 22, &
                       WS_HIDOT = 23, WS_DEDOT_PREV = 24, WS_DIP = 25, WS_DIIP = 26, WS_HDIP = 27, &
                       WS_HIDOT_PREV = 28, WS_K24S = 29, WS_K25S = 30, WS_K26S = 31, WS_K31S = 32, &
                                  WS_H2DUST = 33, WS_NCRN = 34, WS_NCRD1 = 35, WS_NCRD2 = 36, &
                           WS_K1 = 37, WS_K2 = 38, WS_K3 = 39, WS_K4 = 40, WS_K5 = 41, WS_K6 = 42, &
                        WS_K7 = 43, WS_K8 = 44, WS_K9 = 45, WS_K10 = 46, WS_K11 = 47, WS_K12 = 48, &
                     WS_K13 = 49, WS_K14 = 50, WS_K15 = 51, WS_K16 = 52, WS_K17 = 53, WS_K18 = 54, &
                     WS_K19 = 55, WS_K22 = 56, WS_K50 = 57, WS_K51 = 58, WS_K52 = 59, WS_K53 = 60, &
                                  WS_K54 = 61, WS_K55 = 62, WS_K56 = 63, &
                          WS_HYD01K = 64, WS_H2K01 = 65, WS_VIBH = 66, WS_ROTH = 67, WS_ROTL = 68, &
                                  WS_GPLDL = 69, WS_GPHDL = 70, WS_HDLTE = 71, WS_HDLOW = 72, &
                                  WS_DE_OLD = 73, NUM_R_WS = 73

    integer(kind=4), parameter :: LWS_CEHI = 1, LWS_CEHEI = 2, LWS_CEHEII = 3, &
                       LWS_CIHI = 4, LWS_CIHEI = 5, LWS_CIHEIS = 6, LWS_CIHEII = 7, LWS_REHII = 8, &
                               LWS_REHEII1 = 9, LWS_REHEII2 = 10, LWS_REHEIII = 11, LWS_BREM = 12, &
                                  LWS_EDOT = 13, LWS_CIECO = 14, &
                                  NUM_L_WS = 14

    integer(kind=4), save :: row_buf_cap = 0
    integer(kind=4), allocatable, save :: indixe(:)
    R_PREC, allocatable, save :: r_ws(:, :), k13dd(:, :)
    real(kind=real64), allocatable, save :: l_ws(:, :)
    logical(kind=4), allocatable, save :: itmask(:)
!$omp threadprivate(row_buf_cap, indixe, r_ws, k13dd, l_ws, itmask)
!
!\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\/////////////////////////////////
!=======================================================================

!     Set error indicator

    ierr = 0

!     Set units

    dom = urho*(aye**3)/mass_h
    tbase1 = utim
    xbase1 = uxyz/(aye*uaye)  ! uxyz is [x]*a      = [x]*[a]*a'        '
    box_proper_cgs = real(uxyz, real64)
    dx_proper_cgs = real(dx, real64)*box_proper_cgs
    dbase1 = urho*(aye*uaye)**3  ! urho is [dens]/a^3 = [dens]/([a]*a')^3 '
    coolunit = (uaye**5*xbase1**2*mass_h**2)/(tbase1**3*dbase1)
    uvel = uxyz/utim
!      chunit = (7.17775e-12_RKIND)/(2._RKIND*uvel*uvel*mh)   ! 4.5 eV per H2 formed
    chunit = (ev2erg)/(2.0_RKIND*uvel*uvel*mass_h)  ! 1 eV per H2 formed

    dlogtem = (log(temend) - log(temstart))/real(nratec - 1, RKIND)

!  Convert densities from comoving to proper

    call scale_fields(d, de, HI, HII, HeI, HeII, HeIII, &
                      HM, H2I, H2II, DI, DII, HDI, metal, &
                      is, ie, js, je, ks, ke, &
                      in, jn, kn, ispecies, imetal, aye**(-3))

    call ceiling_species(d, de, HI, HII, HeI, HeII, HeIII, &
                         HM, H2I, H2II, DI, DII, HDI, metal, &
                         is, ie, js, je, ks, ke, &
                         in, jn, kn, ispecies, imetal)

    nthreads = 1
    if ((ke - ks + 1) .ge. 4 .and. &
        (imcool .ne. 2 .or. imetalregen .eq. 0)) then
!$    nthreads = enzo_omp_inner_threads()
    end if

!  Loop over zones, and do an entire i-column in one go

!$omp parallel if (nthreads .gt. 1) num_threads(nthreads) &
!$omp& default(shared) &
!$omp& private(i, j, k, iter, ttmin, energy, comp1, comp2, olddtit, &
!$omp& hm_denom, hm_eff, h2_sc, h2_ac, h2_dot_abs, h2_eps_eff, h2_denom, &
!$omp& dt_cool_val, k13_lo, k13_hi, k13_mid, s13, w13, sens, &
!$omp& heq1, heq2, eqk221, eqk222, eqk131, eqk132, eqt1, eqt2, eqtdef, &
!$omp& dheq, heq)
    if (row_buf_cap .lt. imax) then
      if (allocated(indixe)) then
        deallocate (indixe, r_ws, k13dd, l_ws, itmask)
      end if
      row_buf_cap = max(imax, 128)
      allocate (indixe(row_buf_cap))
      allocate (r_ws(row_buf_cap, NUM_R_WS))
      allocate (k13dd(row_buf_cap, 7))
      allocate (l_ws(row_buf_cap, NUM_L_WS))
      allocate (itmask(row_buf_cap))
    end if

!$omp do schedule(dynamic, 1)
    do k = ks + 1, ke + 1
    do j = js + 1, je + 1

!       tolerance = 1.e-6_RKIND * dt

!       Set iteration mask to include only cells with radiation in the
!       intermediate coupled chemistry / energy step

      if (iradcoupled .eq. 1 .and. iradstep .eq. 1) then
        do i = is + 1, ie + 1
          if (kphHI(i, j, k) .gt. 0.0_RKIND) then
            itmask(i) = .true.
          else
            itmask(i) = .false.
          end if
        end do
      end if

!     Normal rate solver, but don't double-count the cells with radiation

      if (iradcoupled .eq. 1 .and. iradstep .eq. 0) then
        do i = is + 1, ie + 1
          if (kphHI(i, j, k) .gt. 0) then
            itmask(i) = .false.
          else
            itmask(i) = .true.
          end if
        end do
      end if

!     No radiation timestep coupling

      if (iradcoupled .eq. 0 .or. iradtrans .eq. 0) then
        do i = is + 1, ie + 1
          itmask(i) = .true.
        end do
      end if

!        Set time elapsed to zero for each cell in 1D section

      do i = is + 1, ie + 1
        r_ws(i, WS_TTOT) = 0.0_RKIND
      end do

!        ------------------ Loop over subcycles ----------------

      do iter = 1, itmax

!           Compute the cooling rate, tgas, tdust, and metallicity for this row

        call cool1d_multi( &
          d, e, ge, u, v, w, de, HI, HII, HeI, HeII, HeIII, &
          in, jn, kn, nratec, idual, imethod, &
          iexpand, ispecies, imetal, imcool, idust, idim, &
          is, ie, j, k, ih2co, ipiht, iter, igammah, &
          aye, redshift, temstart, temend, z_solar, &
          utem, uxyz, uaye, urho, utim, &
          eta1, eta2, gamma, &
          ceHIa, ceHeIa, ceHeIIa, ciHIa, ciHeIa, &
          ciHeISa, ciHeIIa, reHIIa, reHeII1a, &
          reHeII2a, reHeIIIa, brema, compa, gammaha, &
          comp_xraya, comp_temp, &
          piHI, piHeI, piHeII, comp1, comp2, &
          HM, H2I, H2II, DI, DII, HDI, metal, &
          hyd01ka, h2k01a, vibha, rotha, rotla, &
          r_ws(:, WS_HYD01K), r_ws(:, WS_H2K01), r_ws(:, WS_VIBH), &
          r_ws(:, WS_ROTH), r_ws(:, WS_ROTL), &
          gpldla, gphdla, r_ws(:, WS_GPLDL), r_ws(:, WS_GPHDL), &
          hdltea, hdlowa, r_ws(:, WS_HDLTE), r_ws(:, WS_HDLOW), &
          gaHIa, gaH2a, gaHea, gaHpa, gaela, &
          gasgra, metala, n_xe, xe_start, xe_end, &
          l_ws(:, LWS_CEHI), l_ws(:, LWS_CEHEI), l_ws(:, LWS_CEHEII), &
          l_ws(:, LWS_CIHI), l_ws(:, LWS_CIHEI), l_ws(:, LWS_CIHEIS), &
          l_ws(:, LWS_CIHEII), l_ws(:, LWS_REHII), l_ws(:, LWS_REHEII1), &
          l_ws(:, LWS_REHEII2), l_ws(:, LWS_REHEIII), l_ws(:, LWS_BREM), &
          indixe, r_ws(:, WS_T1), r_ws(:, WS_T2), r_ws(:, WS_LOGTEM), &
          r_ws(:, WS_TDEF), l_ws(:, LWS_EDOT), &
          r_ws(:, WS_TGAS), r_ws(:, WS_TGASOLD), r_ws(:, WS_P2D), &
          r_ws(:, WS_TDUST), r_ws(:, WS_METAL), r_ws(:, WS_RHOH), &
          inutot, iradtype, nfreq, imetalregen, &
          iradshield, avgsighp, avgsighep, avgsighe2p, &
          iradtrans, photogamma, &
          ih2optical, iciecool, ciecoa, l_ws(:, LWS_CIECO), &
          icmbTfloor, iClHeat, &
          clEleFra, clGridRank, clGridDim, &
          clPar1, clPar2, clPar3, clPar4, clPar5, &
          clDataSize, clCooling, clHeating, &
          itmask)

!        Look-up rates as a function of temperature for 1D set of zones
!         (maybe should add itmask to this call)

        call lookup_cool_rates1d(temstart, temend, nratec, j, k, &
                                 is, ie, imax, iradtype, iradshield, ithreebody, &
                                 in, jn, kn, ispecies, idust, &
                                 r_ws(:, WS_TGAS), d, HI, HII, HeI, HeII, H2I, &
                                 r_ws(:, WS_TDUST), r_ws(:, WS_METAL), &
                                 k1a, k2a, k3a, k4a, k5a, k6a, k7a, k8a, k9a, k10a, &
                                 k11a, k12a, k13a, k13dda, k14a, k15a, k16a, &
                                 k17a, k18a, k19a, k22a, &
                                 k50a, k51a, k52a, k53a, k54a, k55a, k56a, &
                                 ndratec, dtemstart, dtemend, h2dusta, &
                                 ncrna, ncrd1a, ncrd2a, &
                                 avgsighp, avgsighep, avgsighe2p, piHI, piHeI, &
                                 r_ws(:, WS_K1), r_ws(:, WS_K2), r_ws(:, WS_K3), &
                                 r_ws(:, WS_K4), r_ws(:, WS_K5), r_ws(:, WS_K6), &
                                 r_ws(:, WS_K7), r_ws(:, WS_K8), r_ws(:, WS_K9), &
                                 r_ws(:, WS_K10), r_ws(:, WS_K11), r_ws(:, WS_K12), &
                                 r_ws(:, WS_K13), r_ws(:, WS_K14), r_ws(:, WS_K15), &
                                 r_ws(:, WS_K16), r_ws(:, WS_K17), r_ws(:, WS_K18), &
                                 r_ws(:, WS_K19), r_ws(:, WS_K22), &
                                 k24, k25, k26, k31, &
                                 r_ws(:, WS_K50), r_ws(:, WS_K51), r_ws(:, WS_K52), &
                                 r_ws(:, WS_K53), r_ws(:, WS_K54), r_ws(:, WS_K55), &
                                 r_ws(:, WS_K56), k13dd, &
                                 r_ws(:, WS_K24S), r_ws(:, WS_K25S), &
                                 r_ws(:, WS_K26S), r_ws(:, WS_K31S), &
                                 r_ws(:, WS_H2DUST), r_ws(:, WS_NCRN), &
                                 r_ws(:, WS_NCRD1), r_ws(:, WS_NCRD2), &
                                 r_ws(:, WS_T1), r_ws(:, WS_T2), r_ws(:, WS_TDEF), &
                                 r_ws(:, WS_LOGTEM), indixe, &
                                 dom, coolunit, tbase1, box_proper_cgs, dx_proper_cgs, iradtrans, &
                                 kdissH2I, itmask)

!           Compute dedot and HIdot, the rates of change of de and HI
!             (should add itmask to this call)

        call rate_timestep(r_ws(:, WS_DEDOT), r_ws(:, WS_HIDOT), ispecies, idust, &
                           de, HI, HII, HeI, HeII, HeIII, d, &
                           HM, H2I, H2II, &
                           in, jn, kn, is, ie, j, k, &
                           r_ws(:, WS_K1), r_ws(:, WS_K2), r_ws(:, WS_K3), &
                           r_ws(:, WS_K4), r_ws(:, WS_K5), r_ws(:, WS_K6), &
                           r_ws(:, WS_K7), r_ws(:, WS_K8), r_ws(:, WS_K9), &
                           r_ws(:, WS_K10), r_ws(:, WS_K11), r_ws(:, WS_K12), &
                           r_ws(:, WS_K13), r_ws(:, WS_K14), r_ws(:, WS_K15), &
                           r_ws(:, WS_K16), r_ws(:, WS_K17), r_ws(:, WS_K18), &
                           r_ws(:, WS_K19), r_ws(:, WS_K22), &
                           k24, k25, k26, k27, k28, k29, k30, &
                           r_ws(:, WS_K50), r_ws(:, WS_K51), r_ws(:, WS_K52), &
                           r_ws(:, WS_K53), r_ws(:, WS_K54), r_ws(:, WS_K55), &
                           r_ws(:, WS_K56), &
                           r_ws(:, WS_H2DUST), r_ws(:, WS_NCRN), &
                           r_ws(:, WS_NCRD1), r_ws(:, WS_NCRD2), r_ws(:, WS_RHOH), &
                           r_ws(:, WS_K24S), r_ws(:, WS_K25S), &
                           r_ws(:, WS_K26S), r_ws(:, WS_K31S), &
                           iradtrans, irt_honly, kphHI, kphHeI, kphHeII, &
                           itmask, l_ws(:, LWS_EDOT), chunit, dom)

!           Find timestep that keeps relative chemical changes below 10%

        do i = is + 1, ie + 1
          if (itmask(i)) then
!              Bound from below to prevent numerical errors

            if (abs(r_ws(i, WS_DEDOT)) .lt. tiny) then
              r_ws(i, WS_DEDOT) = min(tiny, de(i, j, k))
            end if
            if (abs(r_ws(i, WS_HIDOT)) .lt. tiny) then
              r_ws(i, WS_HIDOT) = min(tiny, HI(i, j, k))
            end if

!              If the net rate is almost perfectly balanced then set
!                  it to zero (since it is zero to available precision)

            if (min(abs(r_ws(i, WS_K1)*de(i, j, k)*HI(i, j, k)), &
                    abs(r_ws(i, WS_K2)*HII(i, j, k)*de(i, j, k)))/ &
                max(abs(r_ws(i, WS_DEDOT)), abs(r_ws(i, WS_HIDOT))) .gt. 1.0e6_RKIND) then
              r_ws(i, WS_DEDOT) = tiny
              r_ws(i, WS_HIDOT) = tiny
            end if

!              If the iteration count is high then take the smaller of
!                the calculated dedot and last time step's actual dedot.
!                This is intended to get around the problem of a low
!                electron or HI fraction which is in equilibrium with high
!                individual terms (which all nearly cancel).

            if (iter .gt. 50) then
              r_ws(i, WS_DEDOT) = min(abs(r_ws(i, WS_DEDOT)), abs(r_ws(i, WS_DEDOT_PREV)))
              r_ws(i, WS_HIDOT) = min(abs(r_ws(i, WS_HIDOT)), abs(r_ws(i, WS_HIDOT_PREV)))
            end if

!              compute minimum rate timestep

            olddtit = r_ws(i, WS_DTIT)
            r_ws(i, WS_DTIT) = min(abs(0.1_RKIND*de(i, j, k)/r_ws(i, WS_DEDOT)), &
                                   abs(0.1_RKIND*HI(i, j, k)/r_ws(i, WS_HIDOT)), &
                                   dt - r_ws(i, WS_TTOT), 0.5_RKIND*dt)

!              Implicit-aware H2 subcycle limiter (9/12-species), matching RateCoolKernels.h
            if (ih2limiter .ne. 0 .and. ispecies .gt. 1 .and. iter .le. 50) then
              hm_denom = (r_ws(i, WS_K8) + r_ws(i, WS_K15))*HI(i, j, k) + &
                         (r_ws(i, WS_K16) + r_ws(i, WS_K17))*HII(i, j, k) + &
                         r_ws(i, WS_K14)*de(i, j, k) + k27
              if (hm_denom .gt. tiny) then
                hm_eff = max(HM(i, j, k), (r_ws(i, WS_K7)*HI(i, j, k)*de(i, j, k))/hm_denom)
              else
                hm_eff = HM(i, j, k)
              end if
              h2_sc = 2.0_RKIND*(r_ws(i, WS_K8)*hm_eff*HI(i, j, k) + &
                                 0.5_RKIND*r_ws(i, WS_K10)*H2II(i, j, k)*HI(i, j, k) + &
                                 0.5_RKIND*r_ws(i, WS_K19)*H2II(i, j, k)*hm_eff + &
                                 r_ws(i, WS_K22)*HI(i, j, k)*HI(i, j, k)*HI(i, j, k))
              if (idust .gt. 0) then
                h2_sc = h2_sc + 2.0_RKIND*r_ws(i, WS_H2DUST)*r_ws(i, WS_RHOH)*HI(i, j, k)
              end if
              h2_ac = r_ws(i, WS_K13)*HI(i, j, k) + r_ws(i, WS_K11)*HII(i, j, k) + &
                      r_ws(i, WS_K12)*de(i, j, k) + k29 + r_ws(i, WS_K31S)
              h2_dot_abs = abs(h2_sc - h2_ac*H2I(i, j, k))
              h2_eps_eff = 0.1_RKIND*max(H2I(i, j, k), 1.0e-6_RKIND*r_ws(i, WS_RHOH))
              h2_denom = h2_dot_abs - h2_ac*h2_eps_eff
              if (h2_denom .gt. tiny) then
                r_ws(i, WS_DTIT) = min(r_ws(i, WS_DTIT), h2_eps_eff/h2_denom)
              end if
            end if

            if (d(i, j, k)*dom .gt. 1.0e8_RKIND .and. l_ws(i, LWS_EDOT) .gt. 0.0_RKIND .and. &
                ispecies .gt. 1 .and. (iradtrans .eq. 0 .or. &
                                       (iradtrans .eq. 1 .and. kphHI(i, j, k) .lt. 0.0_RKIND))) then
              ! Equilibrium value for H is:
              !  H = (-1.0 / (4*k22)) * (k13 - sqrt(8 k13 k22 rho + k13^2))
              ! We now want this to change by 10% or less, but we're only
              ! differentiating by dT.  We have de/dt.  We need dT/de.
              ! T = (g-1)*p2d*utem/N; tgas == (g-1)(p2d*utem/N)
              ! dH_eq / dt = (dH_eq/dT) * (dT/de) * (de/dt)
              !   dH_eq / dT (see above; we can calculate the derivative here)
              !   dT / de = utem * (gamma - 1.0) / N == tgas / p2d
              !   de / dt = edot
              ! Now we use our estimate of dT/de to get the estimated
              ! difference in the equilibrium
              eqt2 = min(log(r_ws(i, WS_TGAS)) + 0.1_RKIND*dlogtem, r_ws(i, WS_T2))
              eqtdef = (eqt2 - r_ws(i, WS_T1))/(r_ws(i, WS_T2) - r_ws(i, WS_T1))
              eqk222 = k22a(indixe(i)) + &
                       (k22a(indixe(i) + 1) - k22a(indixe(i)))*eqtdef
              eqk132 = k13a(indixe(i)) + &
                       (k13a(indixe(i) + 1) - k13a(indixe(i)))*eqtdef
              heq2 = (-1.0_RKIND/(4.0_RKIND*eqk222))*(eqk132 - &
                                    sqrt(8.0_RKIND*eqk132*eqk222*fh*d(i, j, k) + eqk132**2.0_RKIND))

              eqt1 = max(log(r_ws(i, WS_TGAS)) - 0.1_RKIND*dlogtem, r_ws(i, WS_T1))
              eqtdef = (eqt1 - r_ws(i, WS_T1))/(r_ws(i, WS_T2) - r_ws(i, WS_T1))
              eqk221 = k22a(indixe(i)) + &
                       (k22a(indixe(i) + 1) - k22a(indixe(i)))*eqtdef
              eqk131 = k13a(indixe(i)) + &
                       (k13a(indixe(i) + 1) - k13a(indixe(i)))*eqtdef
              heq1 = (-1.0_RKIND/(4.0_RKIND*eqk221))*(eqk131 - &
                                    sqrt(8.0_RKIND*eqk131*eqk221*fh*d(i, j, k) + eqk131**2.0_RKIND))

              dheq = (abs(heq2 - heq1)/(exp(eqt2) - exp(eqt1))) &
                     *(r_ws(i, WS_TGAS)/r_ws(i, WS_P2D))*l_ws(i, LWS_EDOT)
              heq = (-1.0_RKIND/(4.0_RKIND*r_ws(i, WS_K22)))*(r_ws(i, WS_K13) - &
                                    sqrt(8.0_RKIND*r_ws(i, WS_K13)*r_ws(i, WS_K22)*fh*d(i, j, k) + &
                                                                   r_ws(i, WS_K13)**2.0_RKIND))
              if (d(i, j, k)*dom .gt. 1.0e18_RKIND .and. i .eq. 4) write (error_unit, *) &
                HI(i, j, k)/heq, l_ws(i, LWS_EDOT), r_ws(i, WS_TGAS)
              r_ws(i, WS_DTIT) = min(r_ws(i, WS_DTIT), 0.1_RKIND*heq/dheq)
            end if
            if (iter .gt. 10) r_ws(i, WS_DTIT) = min(olddtit*1.5_RKIND, r_ws(i, WS_DTIT))

#define DONT_WRITE_COOLING_DEBUG
#ifdef WRITE_COOLING_DEBUG
!              Output some debugging information if required
!$omp critical
            if (r_ws(i, WS_DTIT)/dt .gt. 1.0e-2_RKIND .and. iter .gt. 800 .and. &
                abs((dt - r_ws(i, WS_TTOT))/dt) .gt. 1.0e-3_RKIND) then
              write (4, 1000) iter, i, j, k, r_ws(i, WS_DTIT), &
                r_ws(i, WS_TTOT), dt, de(i, j, k), r_ws(i, WS_DEDOT), HI(i, j, k), &
                r_ws(i, WS_HIDOT), r_ws(i, WS_TGAS), r_ws(i, WS_DEDOT_PREV), r_ws(i, WS_HIDOT_PREV)
              write (4, 1100) HI(i, j, k), HII(i, j, k), &
                HeI(i, j, k), HeII(i, j, k), HeIII(i, j, k), &
                HM(i, j, k), H2I(i, j, k), H2II(i, j, k), de(i, j, k)
            end if
!$omp end critical

1000        format(i5, 3(i3, 1x), 1p, 11(e11.3))
1100        format(1p, 20(e11.3))
#endif /* WRITE_COOLING_DEBUG */
          else  ! itmask
            r_ws(i, WS_DTIT) = dt
          end if
        end do  ! end loop over i

!           Compute maximum timestep for cooling/heating

        do i = is + 1, ie + 1
          if (itmask(i)) then
!              Set energy per unit volume of this cell based in the pressure
!              (the gamma used here is the right one even for H2 since p2d
!               is calculated with this gamma).

            energy = max(r_ws(i, WS_P2D)/(gamma - 1.0_RKIND), tiny)

!              If the temperature is at the bottom of the temperature look-up
!              table and edot < 0, then shut off the cooling.

            if (r_ws(i, WS_TGAS) .le. 1.01_RKIND*temstart .and. &
                l_ws(i, LWS_EDOT) .lt. 0.0_RKIND) then
              l_ws(i, LWS_EDOT) = tiny
            end if
            if (abs(l_ws(i, LWS_EDOT)) .lt. tiny) l_ws(i, LWS_EDOT) = tiny

!              Compute timestep for 10% change

            dt_cool_val = real(abs(0.1_RKIND*energy/l_ws(i, LWS_EDOT)), RKIND)
            r_ws(i, WS_DTIT) = min(dt_cool_val, dt - r_ws(i, WS_TTOT), r_ws(i, WS_DTIT))

!              Collisional-dissociation equilibrium cooling limiter (matching RateCoolKernels.h)
            if (ih2limiter .ne. 0 .and. ispecies .gt. 1 .and. &
                l_ws(i, LWS_EDOT) .lt. 0.0_real64 .and. iter .le. 50) then
              h2_ac = r_ws(i, WS_K13)*HI(i, j, k) + r_ws(i, WS_K11)*HII(i, j, k) + &
                      r_ws(i, WS_K12)*de(i, j, k) + k29 + r_ws(i, WS_K31S)
              if (h2_ac .gt. tiny) then
                k13_lo = k13a(indixe(i))
                k13_hi = k13a(indixe(i) + 1)
                k13_mid = 0.5_RKIND*(k13_lo + k13_hi)
                if (k13_mid .gt. tiny) then
                  s13 = abs(k13_hi - k13_lo)/(k13_mid*real(dlogtem, RKIND))
                  w13 = (r_ws(i, WS_K13)*HI(i, j, k))/h2_ac
                  sens = w13*s13
                  if (sens .gt. 1.0_RKIND) then
                    r_ws(i, WS_DTIT) = min(r_ws(i, WS_DTIT), (1.0_RKIND/sens)*dt_cool_val)
                  end if
                end if
              end if
            end if

            if (r_ws(i, WS_DTIT) .ne. r_ws(i, WS_DTIT)) then  !#####
!$omp critical
              write (output_unit, *) "HUGE dtit :: ", energy, l_ws(i, LWS_EDOT), &
                r_ws(i, WS_DTIT), dt, r_ws(i, WS_TTOT), &
                abs(0.1_RKIND*energy/l_ws(i, LWS_EDOT)), &
                real(abs(0.1_RKIND*energy/l_ws(i, LWS_EDOT)), RKIND)
!$omp end critical
            end if

#define NO_FORTRAN_DEBUG
#ifdef FORTRAN_DEBUG
            if (ge(i, j, k) .le. 0.0_RKIND .and. idual .eq. 1) &
              write (output_unit, *) "a", ge(i, j, k), energy, d(i, j, k), e(i, j, k), iter
            if (idual .eq. 1 .and. &
                ge(i, j, k) + l_ws(i, LWS_EDOT)/d(i, j, k)*r_ws(i, WS_DTIT) .le. 0.0_RKIND) &
              write (output_unit, *) i, j, k, iter, ge(i, j, k), l_ws(i, LWS_EDOT), &
              r_ws(i, WS_TGAS), energy, de(i, j, k), r_ws(i, WS_TTOT), d(i, j, k), e(i, j, k)
#endif /* FORTRAN_DEBUG */

#ifdef WRITE_COOLING_DEBUG
!              If the timestep is too small, then output some debugging info
!$omp critical
            if (((r_ws(i, WS_DTIT)/dt .lt. 1.0e-2_RKIND .and. iter .gt. 800) &
                 .or. iter .gt. itmax - 100) .and. &
                abs((dt - r_ws(i, WS_TTOT))/dt) .gt. 1.0e-3_RKIND) &
              write (3, 2000) i, j, k, iter, ge(i, j, k), l_ws(i, LWS_EDOT), r_ws(i, WS_TGAS), &
              energy, de(i, j, k), r_ws(i, WS_TTOT), d(i, j, k), e(i, j, k), r_ws(i, WS_DTIT)
!$omp end critical
2000        format(4(i4, 1x), 1p, 10(e14.3))
#endif /* WRITE_COOLING_DEBUG */
          end if  ! itmask
        end do  ! end loop over i

!           Update total and gas energy

        do i = is + 1, ie + 1
          if (itmask(i)) then
            e(i, j, k) = e(i, j, k) + l_ws(i, LWS_EDOT)/d(i, j, k)*r_ws(i, WS_DTIT)
#ifdef WRITE_COOLING_DEBUG
            if (e(i, j, k) .ne. e(i, j, k)) &
              write (3, *) l_ws(i, LWS_EDOT), d(i, j, k), r_ws(i, WS_DTIT)
#endif /* WRITE_COOLING_DEBUG */

!              If using the dual energy formalism, there are 2 energy fields

            if (idual .eq. 1) then
              ge(i, j, k) = ge(i, j, k) + l_ws(i, LWS_EDOT)/d(i, j, k)*r_ws(i, WS_DTIT)
#ifdef WRITE_COOLING_DEBUG
              if (ge(i, j, k) .le. 0.0_RKIND) write (3, *) &
                "a", ge(i, j, k), energy, d(i, j, k), e(i, j, k), iter
#endif /* WRITE_COOLING_DEBUG */
            end if
          end if  ! itmask
        end do

!           Save pre-step electron density so drift-guarded species
!           renormalization below refreshes WS_DEDOT_PREV consistently
!           with RateCoolKernels.h.

        do i = is + 1, ie + 1
          if (itmask(i)) then
            r_ws(i, WS_DE_OLD) = de(i, j, k)
          end if
        end do

!           Solve rate equations with one linearly implicit Gauss-Seidel
!           sweep of a backward Euler method ---

        call step_rate(de, HI, HII, HeI, HeII, HeIII, d, &
                       HM, H2I, H2II, DI, DII, HDI, r_ws(:, WS_DTIT), &
                       in, jn, kn, is, ie, j, k, ispecies, idust, &
                       r_ws(:, WS_K1), r_ws(:, WS_K2), r_ws(:, WS_K3), &
                       r_ws(:, WS_K4), r_ws(:, WS_K5), r_ws(:, WS_K6), &
                       r_ws(:, WS_K7), r_ws(:, WS_K8), r_ws(:, WS_K9), &
                       r_ws(:, WS_K10), r_ws(:, WS_K11), r_ws(:, WS_K12), &
                       r_ws(:, WS_K13), r_ws(:, WS_K14), r_ws(:, WS_K15), &
                       r_ws(:, WS_K16), r_ws(:, WS_K17), r_ws(:, WS_K18), &
                       r_ws(:, WS_K19), r_ws(:, WS_K22), &
                       k24, k25, k26, k27, k28, k29, k30, &
                       r_ws(:, WS_K50), r_ws(:, WS_K51), r_ws(:, WS_K52), &
                       r_ws(:, WS_K53), r_ws(:, WS_K54), r_ws(:, WS_K55), &
                       r_ws(:, WS_K56), &
                       r_ws(:, WS_H2DUST), r_ws(:, WS_RHOH), &
                       r_ws(:, WS_K24S), r_ws(:, WS_K25S), &
                       r_ws(:, WS_K26S), r_ws(:, WS_K31S), &
                       r_ws(:, WS_HIP), r_ws(:, WS_HIIP), r_ws(:, WS_HEIP), &
                       r_ws(:, WS_HEIIP), r_ws(:, WS_HEIIIP), r_ws(:, WS_DEP), &
                       r_ws(:, WS_HMP), r_ws(:, WS_H2IP), r_ws(:, WS_H2IIP), &
                       r_ws(:, WS_DIP), r_ws(:, WS_DIIP), r_ws(:, WS_HDIP), &
                       r_ws(:, WS_DEDOT_PREV), r_ws(:, WS_HIDOT_PREV), &
                       iradtrans, irt_honly, kphHI, kphHeI, kphHeII, &
                       itmask)

!           Drift-guarded H/He mass conservation during stiff subcycles

        do i = is + 1, ie + 1
          if (itmask(i)) then
            if (imetal == 1) then
              metalfree_sub = d(i, j, k) - metal(i, j, k)
            else
              metalfree_sub = d(i, j, k)
            end if
            if (metalfree_sub > tiny) then
              rescaled_de = .false.
              totalH_sub = HI(i, j, k) + HII(i, j, k)
              if (ispecies > 1) then
                totalH_sub = totalH_sub + HM(i, j, k) + H2I(i, j, k) + H2II(i, j, k)
              end if
              targetH_sub = fh*metalfree_sub
              if (targetH_sub > tiny .and. totalH_sub > tiny .and. &
                  (totalH_sub > 1.01_RKIND*targetH_sub .or. &
                   totalH_sub < 0.99_RKIND*targetH_sub)) then
                cH_sub = targetH_sub/totalH_sub
                HI(i, j, k) = HI(i, j, k)*cH_sub
                HII(i, j, k) = HII(i, j, k)*cH_sub
                if (ispecies > 1) then
                  HM(i, j, k) = HM(i, j, k)*cH_sub
                  H2I(i, j, k) = H2I(i, j, k)*cH_sub
                  H2II(i, j, k) = H2II(i, j, k)*cH_sub
                end if
                rescaled_de = .true.
              end if
              totalHe_sub = HeI(i, j, k) + HeII(i, j, k) + HeIII(i, j, k)
              targetHe_sub = (1.0_RKIND - fh)*metalfree_sub
              if (targetHe_sub > tiny .and. totalHe_sub > tiny .and. &
                  (totalHe_sub > 1.01_RKIND*targetHe_sub .or. &
                   totalHe_sub < 0.99_RKIND*targetHe_sub)) then
                cHe_sub = targetHe_sub/totalHe_sub
                HeI(i, j, k) = HeI(i, j, k)*cHe_sub
                HeII(i, j, k) = HeII(i, j, k)*cHe_sub
                HeIII(i, j, k) = HeIII(i, j, k)*cHe_sub
                rescaled_de = .true.
              end if
              if (rescaled_de) then
                de(i, j, k) = HII(i, j, k) + 0.25_RKIND*HeII(i, j, k) + 0.5_RKIND*HeIII(i, j, k)
                if (ispecies > 1) then
                  de(i, j, k) = de(i, j, k) - HM(i, j, k) + 0.5_RKIND*H2II(i, j, k)
                end if
                r_ws(i, WS_DEDOT_PREV) = abs(de(i, j, k) - r_ws(i, WS_DE_OLD))/ &
                                         max(r_ws(i, WS_DTIT), tiny)
              end if
            end if
          end if
        end do

!           Add the timestep to the elapsed time for each cell and find
!            minimum elapsed time step in this row

        ttmin = huge
        do i = is + 1, ie + 1
          r_ws(i, WS_TTOT) = min(r_ws(i, WS_TTOT) + r_ws(i, WS_DTIT), dt)
          if (abs(dt - r_ws(i, WS_TTOT)) .lt. 0.001_RKIND*dt) itmask(i) = .false.
          if (r_ws(i, WS_TTOT) .lt. ttmin) ttmin = r_ws(i, WS_TTOT)
        end do

!           If all cells are done (on this slice), then exit

        if (abs(dt - ttmin) .lt. tolerance*dt) goto 9999

!           Next subcycle iteration

      end do

9999  continue

!       Abort if iteration count exceeds maximum

      if (iter .gt. itmax) then
!$omp critical
        write (error_unit, *) "inside if statement solve rate cool:", is, ie
        write (output_unit, *) "MULTI_COOL iter > ", itmax, " at j,k =", j, k
        write (error_unit, *) "FATAL error (2) in MULTI_COOL"
        write (error_unit, '(" dt = ",1pe10.3," ttmin = ",1pe10.3)') dt, ttmin
        write (error_unit, "((16(1pe8.1)))") (r_ws(i, WS_DTIT), i=is + 1, ie + 1)
        write (error_unit, "((16(1pe8.1)))") (r_ws(i, WS_TTOT), i=is + 1, ie + 1)
        write (error_unit, "((16(1pe8.1)))") (l_ws(i, LWS_EDOT), i=is + 1, ie + 1)
        write (error_unit, "((16(l3)))") (itmask(i), i=is + 1, ie + 1)
        WARNING_MESSAGE
!$omp end critical
      end if

      if (iter .gt. itmax/2) then
!$omp critical
        write (output_unit, *) "MULTI_COOL iter,j,k =", iter, j, k
!$omp end critical
      end if
!
!     Next j,k
!
    end do
    end do
!$omp end do
!$omp end parallel

!     Convert densities back to comoving from proper

    call scale_fields(d, de, HI, HII, HeI, HeII, HeIII, &
                      HM, H2I, H2II, DI, DII, HDI, metal, &
                      is, ie, js, je, ks, ke, &
                      in, jn, kn, ispecies, imetal, aye**3)

!     Correct the species to ensure consistency (i.e. type conservation)

    call make_consistent(de, HI, HII, HeI, HeII, HeIII, &
                         HM, H2I, H2II, DI, DII, HDI, metal, &
                         d, is, ie, js, je, ks, ke, &
                         in, jn, kn, imax, ispecies, imetal, fh, dtoh)

  end subroutine solve_rate_cool
