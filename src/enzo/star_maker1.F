#include "fortran.def"
#include "phys_const.def"
#include "error.def"

c=======================================================================
c////////////////////////  SUBROUTINE STAR_MAKER \\\\\\\\\\\\\\\\\\\\\\\
c
      subroutine star_maker1(nx, ny, nz,
     &                      d, dm, temp, u, v, w, cooltime,
     &                      dt, r, metal, dx, t, z, procnum,
     &                      d1, x1, v1, t1,
     &                      nmax, xstart, ystart, zstart, ibuff,
     &                      imetal, imethod, mintdyn,
     &                      odthresh, masseff, smthresh, level, np,
     &                      xp, yp, zp, up, vp, wp,
     &                      mp, tdp, tcp, metalf)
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
c  modified3: 6 March 2002 by BWO
c    pseudo-stochastic star formation modified
c  modified4: 26 July 2002 by BWO
c    this version of star_maker1.src is hereby certified free of the
c    various bugs that Greg Bryan and I discovered in April 2002.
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
c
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
        INTG_PREC procnum
        R_PREC   d(nx,ny,nz), dm(nx,ny,nz), temp(nx,ny,nz)
        R_PREC   u(nx,ny,nz), v(nx,ny,nz), w(nx,ny,nz)
        R_PREC   r(nx,ny,nz), cooltime(nx,ny,nz), metal(nx,ny,nz)
        R_PREC   dt, dx, t, z
        R_PREC   d1, x1, v1, t1
        R_PREC   xstart, ystart, zstart
        R_PREC   xp(nmax), yp(nmax), zp(nmax)
        R_PREC   up(nmax), vp(nmax), wp(nmax)
        R_PREC   mp(nmax), tdp(nmax), tcp(nmax), metalf(nmax)
        R_PREC   odthresh, masseff, smthresh, mintdyn
c
        R_PREC   sformsum
        save   sformsum
        data   sformsum/0/
!$omp threadprivate(sformsum)
c
c  Locals:
c
        INTG_PREC  i, j, k, ii
        R_PREC   div, tdyn, dvx, dvy, dvz
        R_PREC   starfraction, bmass, jeanmass
        P_PREC   t_p, xstart_p, ystart_p, zstart_p, xp_p, yp_p, zp_p


!     external random
        R_PREC random

        call random_seed
c
        t_p = REAL(t, PKIND)
        xstart_p = REAL(xstart, PKIND)
        ystart_p = REAL(ystart, PKIND)
        zstart_p = REAL(zstart, PKIND)
        ii = 0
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
c
c              1) finest level of refinement?
c
              if (r(i,j,k) .ne. 0._RKIND) goto 10
c
c              2) density greater than threshold
c
              if (d(i,j,k) .lt. odthresh) goto 10
c
c              3) divergence negative
c
              call sm_vel_div(nx, ny, nz, u, v, w, i, j, k, imethod,
     &                        dvx, dvy, dvz, div)
              if (div .ge. 0._RKIND) goto 10
c
c              4) t_cool < t_free-fall (if T < 1.1e4 skip this check)
c              5) M > M_Jeans
c
              call sm_tdyn_and_jeans(d(i,j,k), dm(i,j,k), temp(i,j,k),
     &                               dx, d1, x1, t1, tdyn, bmass,
     &                               jeanmass)

              if (tdyn .lt. cooltime(i,j,k) .and.
     &            temp(i,j,k) .gt. 1.1e4_RKIND) goto 10

              if (bmass .lt. jeanmass) goto 10
c
c   sets fraction of baryon gas turned into stars!
c
c       note:  currently, this only lets us make a star with mass
c              15% of the baryon mass or less!
c
              starfraction = min(masseff*dt/tdyn, 0.15_RKIND)

c
c  confusion might result here - for now, in this algorithm, mintdyn is
c  really the "star formation timescale" which is set by the user in years
c  and controls the creation of star formation particles.  This allows any
c  mass star particle to be made - so setting the star mass threshold does
c  nothing - however, it only lets a small fraction of particles be made.
c

              call random_number(random)
              if ( random .ge. exp( -1._RKIND * mintdyn / tdyn ) ) goto 10

c
c              Create a star particle
c
              ii = ii + 1
              call sm_populate_new_star(nx, ny, nz, d, u, v, w, metal,
     &             i, j, k, imetal, imethod, dx, t_p,
     &             xstart_p, ystart_p, zstart_p,
     &             starfraction, 1.0_RKIND, tdyn,
     &             xp_p, yp_p, zp_p, up(ii), vp(ii), wp(ii),
     &             mp(ii), tcp(ii), tdp(ii), metalf(ii))
              xp(ii) = REAL(xp_p, RKIND)
              yp(ii) = REAL(yp_p, RKIND)
              zp(ii) = REAL(zp_p, RKIND)
c
c               write(7+procnum,1000) bmass*starfraction,tdp(ii),tcp(ii),
c     &                       metalf(ii)
c               write(7+procnum,1000) level,bmass*starfraction,tcp(ii),
c     &                           tdp(ii)*t1,d(i,j,k)*d1,z,metalf(ii)

 1000         format(i5,1x,6(1pe10.3,1x))
c
c              Do not generate more star particles than available
c
              if (ii .eq. nmax) goto 20
c
   10         continue
c
            enddo
          enddo
        enddo
   20   continue
c
        if (ii .ge. nmax) then
          write(6,*) 'star_maker1: reached max new particle count'
          WARNING_MESSAGE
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
      subroutine star_feedback1(nx, ny, nz,
     &                      d, dm, te, ge, u, v, w, metal,
     &                      idual, imetal, imethod, dt, r, dx, t, z,
     &                      d1, x1, v1, t1, sn_param, m_eject, yield,
     &                      npart, xstart, ystart, zstart, ibuff,
     &                      xp, yp, zp, up, vp, wp,
     &                      mp, tdp, tcp, metalf, justburn)
c
c  RELEASES "STAR" PARTICLE ENERGY
c
c  written by: Chris Loken & Greg Bryan
c  date:       3 March 1997
c  modified1:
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
        INTG_PREC nx, ny, nz, ibuff, npart, idual, imetal, imethod
        R_PREC   d(nx,ny,nz), dm(nx,ny,nz), te(nx,ny,nz)
        R_PREC   u(nx,ny,nz), v(nx,ny,nz), w(nx,ny,nz)
        R_PREC   r(nx,ny,nz), metal(nx,ny,nz), ge(nx,ny,nz)
        R_PREC   dt, dx, t, z
        R_PREC   d1, x1, v1, t1
        R_PREC   xstart, ystart, zstart, justburn
        R_PREC   xp(npart), yp(npart), zp(npart)
        R_PREC   up(npart), vp(npart), wp(npart)
        R_PREC  mp(npart), tdp(npart), tcp(npart), metalf(npart)
c
c  Locals
c    (msolar_e51 is one solar rest mass energy divided by 10^51 erg)
c
        INTG_PREC i, j, k, n, active, in_bounds
        R_PREC mform, energy, sn_param, m_eject, yield, minitial
        R_PREC dm_cell, delta_metal
        P_PREC t_p, xstart_p, ystart_p, zstart_p, xp_p, yp_p, zp_p
c
c-----------------------------------------------------------------------
c
c     Loop over particles
c
        t_p = REAL(t, PKIND)
        xstart_p = REAL(xstart, PKIND)
        ystart_p = REAL(ystart, PKIND)
        zstart_p = REAL(zstart, PKIND)
        do n=1, npart
          if (tcp(n) .gt. 0 .and. mp(n) .gt. 0) then
c
c           Determine amount of particle to be turned into stars
c               during this timestep using the Cen & Ostriker integral.
c
            call sf_cen_ostriker_mform(t_p, dt, tcp(n), tdp(n), mp(n),
     &           m_eject, 0_IKIND, minitial, mform, active)
            if (active .eq. 0) goto 10
c
c           Compute index of nearest cell
c
            xp_p = REAL(xp(n), PKIND)
            yp_p = REAL(yp(n), PKIND)
            zp_p = REAL(zp(n), PKIND)
            call sf_locate_host_cell(xp_p, yp_p, zp_p,
     &           xstart_p, ystart_p, zstart_p, dx, nx, ny, nz,
     &           i, j, k, in_bounds)
            if (in_bounds .eq. 0) then
              write(6,*) 'warning: star particle out of grid',i,j,k
              goto 100
            endif
c
            if (mform/d(i,j,k) .lt. 1.e-10_RKIND) goto 10
c
            dm_cell = mform * m_eject
            mp(n) = mp(n) - dm_cell
c
c           Record amount of star formation
c
            justburn = justburn + mform * dt * dx**3
c
c           Convert to supernovae energy
c
            energy = sn_param * mform * (c_light/v1)**2 /
     &                (d(i,j,k)+dm_cell)
c
            delta_metal = mform *
     &           (yield * (1._RKIND-metalf(n)) + m_eject * metalf(n))
            call sf_deposit_cell_feedback(d(i,j,k), u(i,j,k), v(i,j,k),
     &           w(i,j,k), te(i,j,k), ge(i,j,k), metal(i,j,k),
     &           dm_cell, energy, delta_metal,
     &           up(n), vp(n), wp(n), idual, imetal, imethod)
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
