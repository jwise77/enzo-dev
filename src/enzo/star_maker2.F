#include "fortran.def"
#include "phys_const.def"
#include "error.def"

c=======================================================================
c////////////////////////  SUBROUTINE STAR_MAKER \\\\\\\\\\\\\\\\\\\\\\\
c
      subroutine star_maker2(nx, ny, nz,
     &                      d, dm, temp, u, v, w, h2, cooltime,
     &                      dt, r, metal, dx, t, z, procnum,
     &                      d1, x1, v1, t1,
     &                      nmax, xstart, ystart, zstart, ibuff,
     &                      imetal, imethod, tindsf, mintdyn,
     &                      veldivcrit, selfboundcrit, thermalcrit,
     &                      usejeans, h2crit,
     &                      odthresh, masseff, smthresh, tempthresh,
     &                      level, np,
     &                      xp, yp, zp, up, vp, wp,
     &                      mp, tdp, tcp, metalf,
     &                      imetalSNIa, metalSNIa, metalfSNIa)

c
c  CREATES GALAXY PARTICLES
c
c  written by: Chris Loken
c  date:       3 March 1997
c  modified1: 2 March 1999 by Brian O''Shea
c    2 inputs were added: odthresh and masseff, and the star creation
c    code was implemented
c  modified2: 18 May 1999 by Brian O''Shea
c    1 input added: smthresh, and star particle selection code added
c  modified3: 26 July 2002 by BWO
c    this version of star_maker2.src is hereby certified to be free of
c    the various bugs that Greg Bryan and I discovered in April 2002
c  modified4: 13 November 2002 by BWO
c    turned OFF stochastic star formation (changed ifdef) and cleaned
c    up code, added comments.
c  modified5: 20 Feb 2008 by M. Ryan Joung
c    added metalSNIa & metalfSNIa; included feedback from SN Ia/PN
c
c
c  INPUTS:
c
c    d     - density field
c    dm    - dark matter field
c    temp  - temperature field
c    u,v,w - velocity fields
c    cooltime - cooling time in code units
c    r     - refinement field (non-zero if zone is further refined)
c    dt    - current timestep
c    dx    - zone size (code units)
c    t     - current time
c    z     - current redshift
c    d1,x1,v1,t1 - factors to convert d,dx,v,t to physical units
c    nx,ny,nz - dimensions of field arrays
c    ibuff    - number of buffer zones at each end of grid
c    imethod  - Hydro method (0/1 -- PPM DE/LR, 2 - ZEUS)
c    tindsf   - if true, remove dt/t_dyn term in starfraction
c    veldivcrit - if true, require converging gas velocity
c    selfboundcrit - if true, require gas in a cell to be gravitationally bound
c    thermalcrit - if true, require the gas to be rapidly cooling or have a
c                  temperature lower than tempthresh
C    usejeans - use jeans mass check
c    h2crit - if true, require the H2 fraction to be sufficiently high
c    tempthresh - maximum gas temperature for star formation if thermalcrit is
c                 true
c    odthresh - overdensity threshold (some number * avg. density)
c    masseff - gas-to-mass conversion efficiency ( 0<=masseff<=1 )
c    smthresh - star mass threshold (only creates stars with mass >
c        smthresh unless (random number) < starmass/smthresh )
c    mintdyn  - minimum dynamical time, in years
c    level - current level of refinement
c    procnum - processor number (for output)
c    imetalSNIa - SN Ia metallicity flag (0 - none, 1 - yes)
c
c  OUTPUTS:
c
c    np   - number of particles created
c    x/y/z start - starting position of grid origin
c    xp,yp,zp - positions of created particles
c    up,vp,wp - velocities of created particles
c    mp       - mass of new particles
c    tdp      - dynamical time of zone in which particle created
c    tcp      - creation time of particle
c    metalf   - metallicity fraction of particle
c    metalfSNIa - metallicity fraction of particle (from SN Ia)
c    nmax     - particle array size specified by calling routine
c
c
c-----------------------------------------------------------------------
        implicit none
#include "fortran_types.def"
c-----------------------------------------------------------------------
c
c  Arguments
c
        integer(kind=4) nx, ny, nz, ibuff, nmax, np, level, imetal, imethod
        integer(kind=4) imetalSNIa, procnum, tindsf
        integer(kind=4) usejeans, veldivcrit, selfboundcrit, thermalcrit, h2crit
        R_PREC    d(nx,ny,nz), dm(nx,ny,nz), temp(nx,ny,nz)
        R_PREC    u(nx,ny,nz), v(nx,ny,nz), w(nx,ny,nz), h2(nx,ny,nz)
        R_PREC    r(nx,ny,nz), cooltime(nx,ny,nz), metal(nx,ny,nz)
        R_PREC    metalSNIa(nx,ny,nz)
        R_PREC    dt, dx, z
        R_PREC    d1, x1, v1, t1
        P_PREC xstart, ystart, zstart, t
        P_PREC xp(nmax), yp(nmax), zp(nmax)
        R_PREC    up(nmax), vp(nmax), wp(nmax)
        R_PREC    mp(nmax), tdp(nmax), tcp(nmax), metalf(nmax),
     &       metalfSNIa(nmax)
        R_PREC    odthresh, masseff, smthresh, mintdyn, tempthresh
c
        R_PREC   sformsum
        save   sformsum
        data   sformsum/0/
!$omp threadprivate(sformsum)
c
c  Locals:
c
        integer(kind=4)  i, j, k, ii, make_star
        R_PREC   div, tdyn
        R_PREC   dvx, dvy, dvz
        R_PREC   alpha
        R_PREC   thish2frac, h2mass
        R_PREC   starfraction, bmass, jeanmass
c
        ii = np
c
c  for each zone, : "star" particle is created if answers to all the
c  following questions are affirmative:
c
c    is this the finest level of refinement ?
c    is the density greater than a critical density ?
c    is the flow convergent ?
c    is the cooling time less than a dynamical time ?
c    is the gas mass greater than the Jeans mass?
c
        do k=1+ibuff,nz-ibuff
          do j=1+ibuff,ny-ibuff
            do i=1+ibuff,nx-ibuff
              thish2frac = 1
c
c              1) is this finest level of refinement?
c
              if (r(i,j,k) .ne. 0._RKIND) goto 10
c
c              2) is density greater than threshold?
c
              if (d(i,j,k) .lt. odthresh) goto 10
c
c              3) is divergence negative?
c
              if (veldivcrit .eq. 1 .or. selfboundcrit .eq. 1) then
                call sm_vel_div(nx, ny, nz, u, v, w, i, j, k, imethod,
     &                          dvx, dvy, dvz, div)
                if (veldivcrit .eq. 1 .and. div .ge. 0._RKIND) goto 10
              endif
c
c              4) t_cool < t_free-fall (if T < TempThresh skip this check)
c              5) is M > M_Jeans?
c
              call sm_tdyn_and_jeans(d(i,j,k), dm(i,j,k), temp(i,j,k),
     &                               dx, d1, x1, t1, tdyn, bmass,
     &                               jeanmass)

              if (thermalcrit .eq. 1) then
                if (tdyn .lt. cooltime(i,j,k) .and.
     &              temp(i,j,k) .gt. tempthresh) goto 10
              endif

              if (usejeans .eq. 1) then
                if (bmass .lt. jeanmass) goto 10
              endif
c
c              6) gravitationally self-bound? (from Hopkins et al 2013 eq 3)
c
              if (selfboundcrit .eq. 1) then
                call sm_hopkins_selfbound(dvx, dvy, dvz, div, d(i,j,k),
     &               d1, x1, v1, dx, imethod, alpha)
                if (alpha .ge. 1._RKIND) goto 10
              endif
c
c              7) have enough H2?
c
              if (h2crit .eq. 1) then
                h2mass = h2(i,j,k) * bmass
                if (h2mass .lt. smthresh) goto 10
                thish2frac = h2(i,j,k)
              endif
c
c              8) Check to see if star is above threshold (given
c                 in units of M_solar)
c

              if (tindsf .eq. 1) then
                starfraction = masseff
                tdyn = mintdyn*yr_s/t1
              else
                starfraction = min(masseff*dt/tdyn, 0.9_RKIND)
                tdyn = max(tdyn, mintdyn*yr_s/t1)
              endif

              call sm_star_fraction_threshold(bmass, smthresh, 0,
     &             starfraction, sformsum, make_star)
              if (make_star .eq. 0) goto 10
c
c              Create a star particle
c
              ii = ii + 1
              call sm_populate_new_star(nx, ny, nz, d, u, v, w, metal,
     &             i, j, k, imetal, imethod, dx, t,
     &             xstart, ystart, zstart,
     &             starfraction, thish2frac, tdyn,
     &             xp(ii), yp(ii), zp(ii), up(ii), vp(ii), wp(ii),
     &             mp(ii), tcp(ii), tdp(ii), metalf(ii))

c              Metallicity from Type Ia SNe

              if (imetalSNIa .eq. 1) then
                metalfSNIa(ii) = metalSNIa(i,j,k)    ! in here metal is a fraction
              endif
c
c               write(7+procnum,1000) level,bmass*starfraction,tcp(ii),
c     &                           tdp(ii)*t1,d(i,j,k)*d1,z,metalf(ii)
c
c
c              Do not generate more star particles than available
c
              if (ii .eq. nmax) goto 20

   10         continue

            enddo
          enddo
        enddo
   20   continue
c
        if (ii .ge. nmax) then
          write(6,*) 'star_maker2: reached max new particle count'
          ERROR_MESSAGE
        endif
        np = ii
c
c      if (np .ne. 0) then
c         write(6,*) 'Stars created: number,time,level: ', np, t, level
c      endif
cc
        return
      end
c
c=======================================================================
c/////////////////////  SUBROUTINE STAR_FEEDBACK \\\\\\\\\\\\\\\\\\\\\\\
c
      subroutine star_feedback2(nx, ny, nz,
     &                      d, dm, te, ge, u, v, w, metal,
     &                      idual, imetal, imethod, dt, r, dx, t, z,
     &                      d1, x1, v1, t1, sn_param, m_eject, yield,
     &                      distrad, diststep, distcells,
     &                      npart, xstart, ystart, zstart, ibuff,
     &                      xp, yp, zp, up, vp, wp,
     &                      mp, tdp, tcp, metalf, type, justburn,
     &                      crmodel, crfeedback, cr)

c
c  RELEASES "STAR" PARTICLE ENERGY, MASS AND METALS
c
c  written by: Chris Loken & Greg Bryan
c  date:       3 March 1997
c  modified1:  BWO
c              13 Nov 2002
c              Many changes have been made between the date of
c              initial creation and today - all of them unlogged,
c              unfortunately.  Bugs were fixed in calculation of
c              total energy and conservation of metal and gas density.
c              The code has been cleaned up in general to enhance
c              readability.  This is the stable version - star_maker1
c              and star_maker3 should be used for experimentation.
c
c  INPUTS:
c
c    d     - density field
c    dm    - dark matter field
c    te,ge - total energy and gas energy fields
c    u,v,w - velocity fields
c    metal - metallicity density field
c    r     - refinement field (0 if zone is further refined)
c    dt    - current timestep
c    dx    - zone size (code units)
c    t     - current time
c    z     - current redshift
c    d1,x1,v1,t1 - factors to convert d,dx,v,t to physical units
c    nx,ny,nz - dimensions of field arrays
c    ibuff    - number of buffer zones at each end of grid
c    idual    - dual energy flag
c    imetal   - metallicity flag (0 - none, 1 - yes)
c    imethod  - hydro method (0 - PPMDE, 1 - PPMLR, 2 - ZEUS)
c
c    x/y/z start - starting position of grid origin
c    xp,yp,zp - positions of created particles
c    up,vp,wp - velocities of created particles
c    mp       - mass of new particles
c    tdp      - dynamical time of zone in which particle created
c    tcp      - creation time of particle (-1 if not a star particle)
c    metalf   - star particle metal fraction
c    npart    - particle array size specified by calling routine
c    sn_param - fraction of stellar rest mass that goes to feedback
c    m_eject  - fraction of stellar mass ejected back to gas
c    yield    - fraction of stellar mass that is converted to metals
c    distrad  - feedback distribution radius in cells
c    diststep - distance in walking steps to deposit feedback
c    distcells - total number of cells over which to distribute feedback
c    crmodel   - boolean: 1 = include cosmic ray physics, 0 = no cosmic ray physics
c    crfeedback - fraction of thermal supernova energy to return as cosmic rays
c    cr         - Cosmic ray BaryonField
c
c  OUTPUTS:
c    d,u,v,w,ge,e - modified field
c    justburn     - time-weighted mass of star formation (code units)
c
c
c-----------------------------------------------------------------------
        implicit none
#include "fortran_types.def"
c-----------------------------------------------------------------------
c
c  Arguments
c
        integer(kind=4) nx, ny, nz, ibuff, npart, idual, imetal, imethod,
     &        distrad, diststep, distcells
        R_PREC    d(nx,ny,nz), dm(nx,ny,nz), te(nx,ny,nz)
        R_PREC    u(nx,ny,nz), v(nx,ny,nz), w(nx,ny,nz)
        R_PREC    r(nx,ny,nz), metal(nx,ny,nz), ge(nx,ny,nz)
        R_PREC    dt, dx, z
        R_PREC    d1, x1, v1, t1, justburn
        P_PREC xstart, ystart, zstart, t
        P_PREC xp(npart), yp(npart), zp(npart)
        R_PREC    up(npart), vp(npart), wp(npart)
        R_PREC    mp(npart), tdp(npart), tcp(npart), metalf(npart)
        integer(kind=4) type(npart)
        integer(kind=4) crmodel
        R_PREC cr(nx,ny,nz)
        R_PREC crfeedback
c
c  Locals
c    (msolar_e51 is one solar rest mass energy divided by 10^51 erg)
c
        integer(kind=4) i, j, k, n, ic, jc, kc, stepk, stepj, cellstep
        integer(kind=4) nthreads, gimin, gimax, gjmin, gjmax, gkmin, gkmax
        integer(kind=4) timin, timax, tjmin, tjmax, tkmin, tkmax
        integer(kind=4) bimin, bimax, bjmin, bjmax, bkmin, bkmax
        integer(kind=4) nactive, bcells, ncomp, iz, icr, active, in_bounds
!$      integer(kind=4) enzo_omp_inner_threads
!$      external enzo_omp_inner_threads
        R_PREC mform, energy, sn_param,
     &       m_eject, yield, minitial, xv1, xv2, dratio,
     &       distmass, delta_metal, e1, e2, e_th, e_cr, z_add, d0, dnew,
     &       px_add, py_add, pz_add
        R_PREC, allocatable :: delta(:,:,:,:), ldelta(:,:,:,:)
c
c-----------------------------------------------------------------------
c
c     Fast active-star pre-scan to skip empty grids and tighten the
c     conserved-delta bounding box to only cells touched by active stars.
c
c     Initialize active-star pre-scan bounding box and query inner
c     OpenMP thread budget for the dense-accumulation heuristic.
        nactive = 0
        bimin = nx + 1
        bimax = 0
        bjmin = ny + 1
        bjmax = 0
        bkmin = nz + 1
        nthreads = 1
!$      nthreads = enzo_omp_inner_threads()

        bkmax = 0
!$omp parallel do if (nthreads .gt. 1 .and.
!$omp& npart .ge. 8192)
!$omp& default(shared) private(n, xv1, i, j, k)
!$omp& reduction(+:nactive)
!$omp& reduction(min:bimin, bjmin, bkmin)
!$omp& reduction(max:bimax, bjmax, bkmax) schedule(static)
        do n = 1, npart
          if (tcp(n) .gt. 0 .and. mp(n) .gt. 0 .and.
     &        type(n) .eq. 2) then
c           Skip stars older than 12 dynamical times (negligible SN).
            xv1 = (t - tcp(n))/tdp(n)
            if (xv1 .gt. 12._RKIND) cycle
            i = int((xp(n) - xstart)/dx,4) + 1
            j = int((yp(n) - ystart)/dx,4) + 1
            k = int((zp(n) - zstart)/dx,4) + 1
            if (i .lt. 1 .or. i .gt. nx .or. j .lt. 1 .or.
     &          j .gt. ny .or. k .lt. 1 .or. k .gt. nz) cycle
            nactive = nactive + 1
c           Clamp feedback stencil center inside active grid margins.
            if (distrad .gt. 0) then
              i = max((1 + ibuff + distrad),
     &             min((nx - ibuff - distrad), i))
              j = max((1 + ibuff + distrad),
     &             min((ny - ibuff - distrad), j))
              k = max((1 + ibuff + distrad),
     &             min((nz - ibuff - distrad), k))
            endif
            if (i - distrad .lt. bimin) bimin = i - distrad
            if (i + distrad .gt. bimax) bimax = i + distrad
            if (j - distrad .lt. bjmin) bjmin = j - distrad
            if (j + distrad .gt. bjmax) bjmax = j + distrad
            if (k - distrad .lt. bkmin) bkmin = k - distrad
            if (k + distrad .gt. bkmax) bkmax = k + distrad
          endif
        enddo

        if (nactive .eq. 0) return

c       Clamp tight active-star bounding box to grid array bounds.
        bimin = max(1, bimin)
        bimax = min(nx, bimax)
        bjmin = max(1, bjmin)
        bjmax = min(ny, bjmax)
        bkmin = max(1, bkmin)
        bkmax = min(nz, bkmax)
        bcells = (bimax - bimin + 1) *
     &           (bjmax - bjmin + 1) *
     &           (bkmax - bkmin + 1)

c       Use conserved-delta buffer only when star density amortizes
c       zeroing and reducing the bounding slab (cap: 131072 cells).
        if (nactive .ge. 64 .and.
     &      bcells .le. 131072 .and.
     &      ((nthreads .gt. 1 .and.
     &        (nactive * 32 .ge. nthreads * bcells .or.
     &         (nactive .ge. 64 .and.
     &          bcells .le. 8192))) .or.
     &       (nthreads .eq. 1 .and.
     &        nactive * 4 .ge. bcells))) then
c         Allocate global conserved-delta slab: (dm, e_th, px, py, pz)
c         plus optional metal (iz) and cosmic-ray energy (icr) planes.
          ncomp = 5
          iz = 0
          icr = 0
          if (imetal .eq. 1) then
            ncomp = ncomp + 1
            iz = ncomp
          endif
          if (crmodel .gt. 0) then
            ncomp = ncomp + 1
            icr = ncomp
          endif
          allocate(delta(ncomp, bimin:bimax, bjmin:bjmax, bkmin:bkmax))
          delta = 0._RKIND
          gimin = bimax + 1
          gimax = bimin - 1
          gjmin = bjmax + 1
          gjmax = bjmin - 1
          gkmin = bkmax + 1
          gkmax = bkmin - 1

          if (nthreads .gt. 1) then
!$omp parallel default(shared)
!$omp& private(n, xv1, xv2, e1, e2, minitial, mform, i, j, k,
!$omp& distmass, energy, e_th, e_cr, z_add, px_add, py_add, pz_add,
!$omp& kc, jc, ic, stepk, stepj, cellstep,
!$omp& timin, timax, tjmin, tjmax, tkmin, tkmax, ldelta)
!$omp& reduction(+:justburn)
c           Allocate private per-thread accumulation slab to avoid
c           atomics and cache-line contention inside the stencil loop.
            allocate(ldelta(ncomp, bimin:bimax, bjmin:bjmax,
     &                      bkmin:bkmax))
            ldelta = 0._RKIND
            timin = bimax + 1
            timax = bimin - 1
            tjmin = bjmax + 1
            tjmax = bjmin - 1
            tkmin = bkmax + 1
            tkmax = bkmin - 1

!$omp do schedule(guided)
            do n = 1, npart
              if (tcp(n) .gt. 0 .and. mp(n) .gt. 0 .and.
     &            type(n) .eq. 2) then
                xv1 = (t - tcp(n))/tdp(n)
                if (xv1 .gt. 12._RKIND) cycle
c               Reconstruct initial birth mass from remaining mp(n)
c               and integrate Cen & Ostriker mass formed across dt.
                xv2 = (t + dt - tcp(n))/tdp(n)
                e1 = exp(-xv1)
                e2 = exp(-xv2)
                minitial = mp(n) /
     &               (1._RKIND - m_eject*(1._RKIND -
     &               (1._RKIND + xv1)*e1))
                mform = minitial * ((1._RKIND + xv1)*e1 -
     &                              (1._RKIND + xv2)*e2)
                mform = max(min(mform, mp(n)), 0._RKIND)

                i = int((xp(n) - xstart)/dx,4) + 1
                j = int((yp(n) - ystart)/dx,4) + 1
                k = int((zp(n) - zstart)/dx,4) + 1
                if (i .lt. 1 .or. i .gt. nx .or. j .lt. 1 .or.
     &              j .gt. ny .or. k .lt. 1 .or. k .gt. nz) then
                  write(6,*) 'warning: star particle out of grid',i,j,k
                  cycle
                endif
                if (mform/d(i,j,k) .lt. 1.e-10_RKIND) cycle

c               Update particle mass, justburn diagnostic (code units),
c               and split SN rest-mass energy into thermal and CR pools.
                distmass = (mform * m_eject) / distcells
                if (distrad .gt. 0) then
                  i = max((1 + ibuff + distrad),
     &                 min((nx - ibuff - distrad), i))
                  j = max((1 + ibuff + distrad),
     &                 min((ny - ibuff - distrad), j))
                  k = max((1 + ibuff + distrad),
     &                 min((nz - ibuff - distrad), k))
                endif

                mp(n) = mp(n) - mform * m_eject
                justburn = justburn + mform * dt * dx**3

                energy = sn_param * mform * (c_light/v1)**2/distcells
#ifdef SHARE_ENERGY
                energy = energy*mform*m_eject/
     &               (mform*m_eject + minitial*e2*(1._RKIND + xv2))
#endif
                if (crmodel .gt. 0) then
                  e_th = energy * (1._RKIND - crfeedback)
                  e_cr = energy * crfeedback
                else
                  e_th = energy
                  e_cr = 0._RKIND
                endif
                if (imetal .eq. 1) then
                  z_add = (mform / distcells) *
     &                 (yield * (1._RKIND - metalf(n)) +
     &                 m_eject * metalf(n))
                else
                  z_add = 0._RKIND
                endif
                px_add = distmass * up(n)
                py_add = distmass * vp(n)
                pz_add = distmass * wp(n)

c               Accumulate conserved increments onto the Manhattan-norm
c               stencil (|di| + |dj| + |dk| <= diststep) in ldelta.
                if (i - distrad .lt. timin) timin = i - distrad
                if (i + distrad .gt. timax) timax = i + distrad
                if (j - distrad .lt. tjmin) tjmin = j - distrad
                if (j + distrad .gt. tjmax) tjmax = j + distrad
                if (k - distrad .lt. tkmin) tkmin = k - distrad
                if (k + distrad .gt. tkmax) tkmax = k + distrad

                do kc = k-distrad, k+distrad
                  stepk = abs(kc-k)
                  do jc = j-distrad, j+distrad
                    stepj = stepk + abs(jc-j)
                    do ic = i-distrad, i+distrad
                      cellstep = stepj + abs(ic-i)
                      if (cellstep .le. diststep) then
                        ldelta(1,ic,jc,kc) = ldelta(1,ic,jc,kc)
     &                       + distmass
                        ldelta(2,ic,jc,kc) = ldelta(2,ic,jc,kc) + e_th
                        ldelta(3,ic,jc,kc) = ldelta(3,ic,jc,kc) + px_add
                        ldelta(4,ic,jc,kc) = ldelta(4,ic,jc,kc) + py_add
                        ldelta(5,ic,jc,kc) = ldelta(5,ic,jc,kc) + pz_add
                        if (imetal .eq. 1) then
                          ldelta(iz,ic,jc,kc) = ldelta(iz,ic,jc,kc)
     &                         + z_add
                        endif
                        if (crmodel .gt. 0) then
                          ldelta(icr,ic,jc,kc) = ldelta(icr,ic,jc,kc)
     &                         + e_cr
                        endif
                      endif
                    enddo
                  enddo
                enddo
              endif
            enddo
!$omp end do

c           Reduce each thread's non-empty touched sub-box into delta.
            if (timin .le. timax) then
!$omp critical(star_fb2_reduce)
              if (timin .lt. gimin) gimin = timin
              if (timax .gt. gimax) gimax = timax
              if (tjmin .lt. gjmin) gjmin = tjmin
              if (tjmax .gt. gjmax) gjmax = tjmax
              if (tkmin .lt. gkmin) gkmin = tkmin
              if (tkmax .gt. gkmax) gkmax = tkmax
              do kc = tkmin, tkmax
                do jc = tjmin, tjmax
                  do ic = timin, timax
c                   Skip untouched cells while merging thread-local sums.
                    if (ldelta(1,ic,jc,kc) .gt. 0._RKIND) then
                      delta(1,ic,jc,kc) = delta(1,ic,jc,kc)
     &                     + ldelta(1,ic,jc,kc)
                      delta(2,ic,jc,kc) = delta(2,ic,jc,kc)
     &                     + ldelta(2,ic,jc,kc)
                      delta(3,ic,jc,kc) = delta(3,ic,jc,kc)
     &                     + ldelta(3,ic,jc,kc)
                      delta(4,ic,jc,kc) = delta(4,ic,jc,kc)
     &                     + ldelta(4,ic,jc,kc)
                      delta(5,ic,jc,kc) = delta(5,ic,jc,kc)
     &                     + ldelta(5,ic,jc,kc)
                      if (imetal .eq. 1) then
                        delta(iz,ic,jc,kc) = delta(iz,ic,jc,kc)
     &                       + ldelta(iz,ic,jc,kc)
                      endif
                      if (crmodel .gt. 0) then
                        delta(icr,ic,jc,kc) = delta(icr,ic,jc,kc)
     &                       + ldelta(icr,ic,jc,kc)
                      endif
                    endif
                  enddo
                enddo
              enddo
!$omp end critical(star_fb2_reduce)
            endif
            deallocate(ldelta)
!$omp end parallel
          else
c           Serial dense-delta path: accumulate directly into delta
c           without allocating a thread-local scratch copy.
            do n = 1, npart
              if (tcp(n) .gt. 0 .and. mp(n) .gt. 0 .and.
     &            type(n) .eq. 2) then
                xv1 = (t - tcp(n))/tdp(n)
                if (xv1 .gt. 12._RKIND) cycle
c               Reconstruct initial birth mass from remaining mp(n)
c               and integrate Cen & Ostriker mass formed across dt.
                xv2 = (t + dt - tcp(n))/tdp(n)
                e1 = exp(-xv1)
                e2 = exp(-xv2)
                minitial = mp(n) /
     &               (1._RKIND - m_eject*(1._RKIND -
     &               (1._RKIND + xv1)*e1))
                mform = minitial * ((1._RKIND + xv1)*e1 -
     &                              (1._RKIND + xv2)*e2)
                mform = max(min(mform, mp(n)), 0._RKIND)

                i = int((xp(n) - xstart)/dx,4) + 1
                j = int((yp(n) - ystart)/dx,4) + 1
                k = int((zp(n) - zstart)/dx,4) + 1
                if (i .lt. 1 .or. i .gt. nx .or. j .lt. 1 .or.
     &              j .gt. ny .or. k .lt. 1 .or. k .gt. nz) then
                  write(6,*) 'warning: star particle out of grid',i,j,k
                  cycle
                endif
                if (mform/d(i,j,k) .lt. 1.e-10_RKIND) cycle

c               Decrement particle mass and compute per-cell SN energy,
c               cosmic-ray split, metal yield, and momentum increments.
                distmass = (mform * m_eject) / distcells
                if (distrad .gt. 0) then
                  i = max((1 + ibuff + distrad),
     &                 min((nx - ibuff - distrad), i))
                  j = max((1 + ibuff + distrad),
     &                 min((ny - ibuff - distrad), j))
                  k = max((1 + ibuff + distrad),
     &                 min((nz - ibuff - distrad), k))
                endif

                mp(n) = mp(n) - mform * m_eject
                justburn = justburn + mform * dt * dx**3

                energy = sn_param * mform * (c_light/v1)**2/distcells
#ifdef SHARE_ENERGY
                energy = energy*mform*m_eject/
     &               (mform*m_eject + minitial*e2*(1._RKIND + xv2))
#endif
                if (crmodel .gt. 0) then
                  e_th = energy * (1._RKIND - crfeedback)
                  e_cr = energy * crfeedback
                else
                  e_th = energy
                  e_cr = 0._RKIND
                endif
                if (imetal .eq. 1) then
                  z_add = (mform / distcells) *
     &                 (yield * (1._RKIND - metalf(n)) +
     &                 m_eject * metalf(n))
                else
                  z_add = 0._RKIND
                endif
                px_add = distmass * up(n)
                py_add = distmass * vp(n)
                pz_add = distmass * wp(n)

c               Expand global touched box and accumulate Manhattan-norm
c               feedback stencil cells directly into delta.
                if (i - distrad .lt. gimin) gimin = i - distrad
                if (i + distrad .gt. gimax) gimax = i + distrad
                if (j - distrad .lt. gjmin) gjmin = j - distrad
                if (j + distrad .gt. gjmax) gjmax = j + distrad
                if (k - distrad .lt. gkmin) gkmin = k - distrad
                if (k + distrad .gt. gkmax) gkmax = k + distrad

                do kc = k-distrad, k+distrad
                  stepk = abs(kc-k)
                  do jc = j-distrad, j+distrad
                    stepj = stepk + abs(jc-j)
                    do ic = i-distrad, i+distrad
                      cellstep = stepj + abs(ic-i)
                      if (cellstep .le. diststep) then
                        delta(1,ic,jc,kc) = delta(1,ic,jc,kc) + distmass
                        delta(2,ic,jc,kc) = delta(2,ic,jc,kc) + e_th
                        delta(3,ic,jc,kc) = delta(3,ic,jc,kc) + px_add
                        delta(4,ic,jc,kc) = delta(4,ic,jc,kc) + py_add
                        delta(5,ic,jc,kc) = delta(5,ic,jc,kc) + pz_add
                        if (imetal .eq. 1) then
                          delta(iz,ic,jc,kc) = delta(iz,ic,jc,kc)
     &                         + z_add
                        endif
                        if (crmodel .gt. 0) then
                          delta(icr,ic,jc,kc) = delta(icr,ic,jc,kc)
     &                         + e_cr
                        endif
                      endif
                    enddo
                  enddo
                enddo
              endif
            enddo
          endif

c         Apply accumulated conserved increments across the global
c         touched box using mass-weighted specific-quantity updates.
          if (gimin .le. gimax) then
!$omp parallel do if (nthreads .gt. 1 .and.
!$omp& bcells .ge. 256) collapse(2)
!$omp& default(shared) private(kc, jc, ic, d0, dnew, dratio)
!$omp& schedule(static)
            do kc = gkmin, gkmax
              do jc = gjmin, gjmax
                do ic = gimin, gimax
                  if (delta(1,ic,jc,kc) .gt. 0._RKIND) then
                    d0 = d(ic,jc,kc)
                    dnew = d0 + delta(1,ic,jc,kc)
                    dratio = 1._RKIND / dnew
                    te(ic,jc,kc) = (te(ic,jc,kc)*d0 +
     &                   delta(2,ic,jc,kc)) * dratio
                    if (idual .eq. 1) then
                      ge(ic,jc,kc) = (ge(ic,jc,kc)*d0 +
     &                     delta(2,ic,jc,kc)) * dratio
                    endif
                    if (crmodel .gt. 0) then
                      cr(ic,jc,kc) = cr(ic,jc,kc) + delta(icr,ic,jc,kc)
                    endif
                    if (imetal .eq. 1) then
                      metal(ic,jc,kc) = (metal(ic,jc,kc)*d0 +
     &                     delta(iz,ic,jc,kc)) * dratio
                    endif
                    u(ic,jc,kc) = (u(ic,jc,kc)*d0 +
     &                   delta(3,ic,jc,kc)) * dratio
                    v(ic,jc,kc) = (v(ic,jc,kc)*d0 +
     &                   delta(4,ic,jc,kc)) * dratio
                    w(ic,jc,kc) = (w(ic,jc,kc)*d0 +
     &                   delta(5,ic,jc,kc)) * dratio
                    d(ic,jc,kc) = dnew
c                   Note: hydro-only (no B field in Fortran signature);
c                   if UseMHD != 0, preserve 0.5*B^2/rho separately.
                    if (imethod .ne. 2 .and. idual .eq. 1) then
                      te(ic,jc,kc) = 0.5_RKIND*(u(ic,jc,kc)**2 +
     &                     v(ic,jc,kc)**2 + w(ic,jc,kc)**2) +
     &                     ge(ic,jc,kc)
                    endif
                  endif
                enddo
              enddo
            enddo
!$omp end parallel do
          endif
          deallocate(delta)
          return
        endif

c      write(6,*) 'star_feedback2: start'
c       Sparse fallback path: deposit active stars one by one when
c       density/count fails the dense conserved-delta heuristic.
        do n=1, npart
          if (tcp(n) .gt. 0 .and. mp(n) .gt. 0 .and. type(n) .eq. 2) then
c
c        Calculate mass formed during dt using the Cen & Ostriker integral.
c
            call sf_cen_ostriker_mform(t, dt, tcp(n), tdp(n), mp(n),
     &           m_eject, 1, minitial, mform, active)
            if (active .eq. 0) goto 10
c
c         Compute index of the cell that the star particle resides in.
c
            call sf_locate_host_cell(xp(n), yp(n), zp(n),
     &           xstart, ystart, zstart, dx, nx, ny, nz,
     &           i, j, k, in_bounds)
            if (in_bounds .eq. 0) then
              write(6,*) 'warning: star particle out of grid',i,j,k
              goto 100
            endif
c
c          skip if very little mass is formed.
c
            if (mform/d(i,j,k) .lt. 1.e-10_RKIND) goto 10
c
c          calculate mass added to each cell
c
            distmass = (mform * m_eject) / distcells
c
c          if using distributed feedback, clamp center away from boundary
c
            call sf_clamp_dist_center(i, j, k, nx, ny, nz, ibuff,
     &           distrad)
c
c           subtract ejected mass from particle
c
            mp(n) = mp(n) - mform * m_eject
c
c           Record amount of star formation in this grid.
c
            justburn = justburn + mform * dt * dx**3
c
c           Calculate supernova energy and metal increment per cell.
c
            energy = sn_param * mform * (c_light/v1)**2/distcells
            delta_metal = (mform / distcells) *
     &           (yield * (1._RKIND-metalf(n)) + m_eject * metalf(n))
c
            call sf_deposit_distributed_feedback(nx, ny, nz, d, te, ge,
     &           u, v, w, metal, dm, dm, dm, cr,
     &           i, j, k, distrad, diststep,
     &           distmass, energy, delta_metal, 0._RKIND,
     &           up(n), vp(n), wp(n), idual, imetal,
     &           0, 0, imethod, crmodel, crfeedback)
c
   10       continue
          endif
c
  100     continue
c
        enddo
c
c      write(6,*) 'star_feedback2: end'
        return
      end
