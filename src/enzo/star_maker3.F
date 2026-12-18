#include "fortran.def"
#include "phys_const.def"
#include "error.def"

c=======================================================================
c////////////////////////  SUBROUTINE STAR_MAKER \\\\\\\\\\\\\\\\\\\\\\\
c
      subroutine star_maker3(nx, ny, nz,
     &                      d, dm, temp, u, v, w, cooltime,
     &                      dt, r, metal, zfield1, zfield2,
     &                      dx, t, z, procnum,
     &                      d1, x1, v1, t1,
     &                      nmax, xstart, ystart, zstart, ibuff,
     &                      imetal, imethod, mintdyn,
     &                      odthresh, masseff, smthresh, level, np,
     &                      xp, yp, zp, up, vp, wp,
     &                      mp, tdp, tcp, metalf,
     &                      imetalSNIa, metalSNIa, metalfSNIa)

c
c  CREATES GALAXY PARTICLES
c
c  written by: Brian O'Shea
c  date:       13 November 2002
c	This file was originally a copy of star_maker2.src,
c	which was originally written by Chris Loken.  As of
c	today, this is intended to be the unigrid version of
c	star_maker2, so the jeans mass and stochastic star
c	formation have been completely removed.  See
c	star_maker2.src for changes previous to 13 Nov. 2002.
c
c  modified1:  20 Dec 2002 by BWO
c       Stochastic star formation is added again.
c       The particle masses are averaged over several cells to avoid
c       the "runaway star particle" phenomenon
c  modified2: 27 Sept 2011 by JHW
c    added metalSNIa & metalfSNIa; included feedback from SN Ia/PN
c    (original changes by M. Ryan Joung)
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
c    nmax     - particle array size specified by calling routine
c    metalfSNIa - metallicity fraction of particle (from SN Ia) ! MKRJ
c
c
c-----------------------------------------------------------------------
        implicit none
#include "fortran_types.def"
c-----------------------------------------------------------------------
c
c  Arguments
c
        INTG_PREC nx, ny, nz, ibuff, nmax, np, level, imetal, imethod
        INTG_PREC procnum, imetalSNIa
        R_PREC    d(nx,ny,nz), dm(nx,ny,nz), temp(nx,ny,nz)
        R_PREC    u(nx,ny,nz), v(nx,ny,nz), w(nx,ny,nz)
        R_PREC    r(nx,ny,nz), cooltime(nx,ny,nz)
        R_PREC    metal(nx,ny,nz), zfield1(nx,ny,nz), zfield2(nx,ny,nz)
        R_PREC    dt, dx, z
        R_PREC    d1, x1, v1, t1
        P_PREC xstart, ystart, zstart, t
        P_PREC xp(nmax), yp(nmax), zp(nmax)
        R_PREC    up(nmax), vp(nmax), wp(nmax)
        R_PREC    mp(nmax), tdp(nmax), tcp(nmax), metalf(nmax)
        R_PREC    metalSNIa(nx,ny,nz), metalfSNIa(nmax)
        R_PREC    odthresh, masseff, smthresh, mintdyn
c
        R_PREC   sformsum
        save   sformsum
        data   sformsum/0/
!$omp threadprivate(sformsum)
c
c  Locals:
c
        INTG_PREC  i, j, k, ii, make_star
        R_PREC   div, tdyn, dvx, dvy, dvz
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
c
        do k=1+ibuff,nz-ibuff
          do j=1+ibuff,ny-ibuff
            do i=1+ibuff,nx-ibuff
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
              call sm_vel_div(nx, ny, nz, u, v, w, i, j, k, imethod,
     &                        dvx, dvy, dvz, div)
              if (div .ge. 0._RKIND) goto 10
c
c              4) t_cool < t_free-fall (if T < 1.1e4 skip this check)
c
              call sm_tdyn_and_jeans(d(i,j,k), dm(i,j,k), temp(i,j,k),
     &                               dx, d1, x1, t1, tdyn, bmass,
     &                               jeanmass)

              if (tdyn .lt. cooltime(i,j,k) .and.
     &            temp(i,j,k) .gt. 1.1e4_RKIND) goto 10
c
c              6) Check to see if star is above threshold (given
c                 in units of M_solar)
c
              starfraction = min(masseff*dt/tdyn, 0.9_RKIND)
              tdyn = max(tdyn, mintdyn*3.15e7_RKIND/t1)

              call sm_star_fraction_threshold(bmass, smthresh, 1_IKIND,
     &             starfraction, sformsum, make_star)
              if (make_star .eq. 0) goto 10
c
c              Create a star particle
c
              ii = ii + 1
              call sm_populate_new_star(nx, ny, nz, d, u, v, w, metal,
     &             i, j, k, imetal, imethod, dx, t,
     &             xstart, ystart, zstart,
     &             starfraction, 1.0_RKIND, tdyn,
     &             xp(ii), yp(ii), zp(ii), up(ii), vp(ii), wp(ii),
     &             mp(ii), tcp(ii), tdp(ii), metalf(ii))
c
c              MKRJ 2/20/08 Do the same for particle metal fraction from SN Ia
c
              if (imetalSNIa .eq. 1) then
                metalfSNIa(ii) = metalSNIa(i,j,k)    ! in here metal is a fraction
              endif
c
c               write(7+procnum,1000) level,bmass*starfraction,tcp(ii),
c     &                           tdp(ii)*t1,d(i,j,k)*d1,z,metalf(ii)
c
 1000         format(i5,1x,6(1pe10.3,1x))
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
          write(6,*) 'star_maker3: reached max new particle count'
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
      subroutine star_feedback3(nx, ny, nz,
     &                      d, dm, te, ge, u, v, w,
     &                      metal, zfield1, zfield2,
     &                      idual, imetal, imulti_metals, imethod,
     &                      dt, r, dx, t, z,
     &                      d1, x1, v1, t1, sn_param, m_eject, yield,
     &                      distrad, diststep, distcells,
     &                      npart, xstart, ystart, zstart, ibuff,
     &                      xp, yp, zp, up, vp, wp,
     &                      mp, tdp, tcp, metalf, type, justburn,
     &                      crmodel, crfeedback, cr )

c
c  RELEASES "STAR" PARTICLE ENERGY, MASS AND METALS
c
c  written by: Brian O,Shea
c  date:       13 November 2002
c  	this is a copy of star_maker2.src, and is designated
c	as of this writing to be for unigrid runs with star
c	formation, and for experimentation.  See star_maker2.src
c	for the changelog prior to 13 November 2002.
c
c  modified1:  Britton Smith
c  date:       August 2010
c              Added distributed feedback where gas, metals, and
c              energy are injected evenly over multiple cells.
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
c    imulti_metals - flag to use multi metals zfield 1 and 2
c    imethod  - hydro method (0 - PPMDE, 1 - PPMLR, 2 - ZEUS)
c    distrad  - feedback distribution radius in cells
c    diststep - distance in walking steps to deposit feedback
c    distcells - total number of cells over which to distribute feedback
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
c    type     - particle type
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
        INTG_PREC nx, ny, nz, ibuff, npart, idual, imetal,
     &        imulti_metals, imethod,
     &        distrad, diststep, distcells
        R_PREC    d(nx,ny,nz), dm(nx,ny,nz), te(nx,ny,nz)
        R_PREC    u(nx,ny,nz), v(nx,ny,nz), w(nx,ny,nz)
        R_PREC    r(nx,ny,nz), ge(nx,ny,nz)
        R_PREC    metal(nx,ny,nz)
        R_PREC    zfield1(nx,ny,nz), zfield2(nx,ny,nz)
        R_PREC    dt, dx, z
        R_PREC    d1, x1, v1, t1, justburn
        P_PREC xstart, ystart, zstart, t
        P_PREC xp(npart), yp(npart), zp(npart)
        R_PREC    up(npart), vp(npart), wp(npart)
        R_PREC    mp(npart), tdp(npart), tcp(npart), metalf(npart)
        INTG_PREC type(npart)
        INTG_PREC crmodel
        R_PREC cr(nx,ny,nz)
        R_PREC crfeedback
c
c  Locals
c    (msolar_e51 is one solar rest mass energy divided by 10^51 erg)
c
        INTG_PREC i, j, k, n, active, in_bounds
        R_PREC mform, energy, sn_param, m_eject, yield, minitial,
     &       distmass, delta_metal
c
c-----------------------------------------------------------------------
c
c     Loop over particles
c
        do n=1, npart
          if (tcp(n) .gt. 0 .and. mp(n) .gt. 0 .and. type(n) .eq. 2) then
c
c        Calculate mass formed during dt using the Cen & Ostriker integral.
c
            call sf_cen_ostriker_mform(t, dt, tcp(n), tdp(n), mp(n),
     &           m_eject, 1_IKIND, minitial, mform, active)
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
     &           u, v, w, metal, zfield1, zfield2, dm, cr,
     &           i, j, k, distrad, diststep,
     &           distmass, energy, delta_metal, 0._RKIND,
     &           up(n), vp(n), wp(n), idual, imetal,
     &           imulti_metals, 0_IKIND, imethod, crmodel, crfeedback)
c
   10       continue
          endif
c
  100     continue
c
        enddo
c
c      write(6,*) 'star_feedback3: end'
        return
      end
