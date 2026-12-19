/***********************************************************************
  CREATES AND ADDS TO SINK PARTICLES

  written by: Greg Bryan
  date:       November, 2002
  modified1: Peng Wang, May, 2008
             Added Bondi-Hoyle accretion and stellar wind feedback. 
             Modified particle merge.
  modified2: Elizabeth Harper-Clark, June 2009
             significantly changed isotropic wind as written by Peng to make more isotropic!
             SW = 1 - magnetic field protostellar jets
             SW = 2 - random direction protostellar jets
             SW = 3 - isotropic main sequence stellar wind
               SW = 4 - protostellar and main sequence winds with an accretion disc (in progress)
               SW = 5 - protostellar and main sequence winds with mag field (not implimented)
             SW = 6 - protostellar and main sequence winds without mag field
  INPUTS:
    d     - density field
    u,v,w - velocity fields
    r     - refinement field (non-zero if zone is further refined)
    dt    - current timestep
    dx    - zone size (code units)
    t     - current time
    z     - current redshift
    d1,x1,v1,t1 - factors to convert d,dx,v,t to physical units
    nx,ny,nz - dimensions of field arrays
    ibuff    - number of buffer zones at each end of grid
    imethod  - Hydro method (0/1 -- PPM DE/LR, 2 - ZEUS)
    massthresh - maximum allowed mass in a cell
    level - current level of refinement
    procnum - processor number (for output)
    npold - number of sink particles already on grid
    xp-zpold - current sink particle positions
    up-wpold - current sink particle velocities
    mpold - curernt sink particle masses
    tcp   - star particle creation time (0 for dm particles)
    tdp   - star particle dynamic time (not used here)
    nmax     - particle array size specified by calling routine
    x/y/z start - starting position of grid origin
    jlrefine - Jeans length refinement (<0 for none)
    temp - temperature

  OUTPUTS:
    np   - number of particles created
    xp,yp,zp - positions of created particles
    up,vp,wp - velocities of created particles
    mp       - mass of new particles
***********************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "phys_constants.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"

#define USE

/* function prototypes */

static Eint star_maker8_impl(
    Eint *nx, Eint *ny, Eint *nz, Eint *size, Real *d, Real *te, Real *ge, Real *u, Real *v,
    Real *w, Real *bx, Real *by, Real *bz, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z,
    Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart,
    FLOAT *zstart, Eint *ibuff, Eint *imethod, Eint *idual, Real *massthresh, Eint *level, Eint *np,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp,
    Real *dm, Eint *type, Eint *npold, FLOAT *xpold, FLOAT *ypold, FLOAT *zpold, Real *upold,
    Real *vpold, Real *wpold, Real *mpold, Real *tcpold, Real *tdpold, Real *dmold, Real *nx_jet,
    Real *ny_jet, Real *nz_jet, Eint *typeold, PINT *idold, Eint *ctype, Real *jlrefine, Real *temp,
    Real *gamma, Real *mu, Eint *nproc, Eint *nstar, bool big_star_mode) {
  Eint i, j, k, index, ii, n, bb, cc, nsinks;
  Eint xo, yo, zo;
#define MAX_SUPERCELL_NUMBER 1000
  Eint n_cell, ind_cell[MAX_SUPERCELL_NUMBER];
  Real densthresh, maxdens, adddens, ugrid, vgrid, wgrid, m_cell;
  double jeansthresh = 0.0, jlsquared = 0.0, dx2, dist2, total_density, nearestdx2;
  FLOAT xpos, ypos, zpos, delx, dely, delz;
  double DensityFloor;
  Real nx_cell[MAX_SUPERCELL_NUMBER], ny_cell[MAX_SUPERCELL_NUMBER], nz_cell[MAX_SUPERCELL_NUMBER];

  if (!big_star_mode) {
    enzo::print("Star Maker 8 running - SinkMergeDistance = {:g}\n", SinkMergeDistance);
    enzo::print("Star Maker 8: massthresh={:g}, jlrefine={:g}\n", *massthresh, *jlrefine);
    enzo::print("Star Maker 8: time = {}\n", enzo::full_prec(*t));
  }

  /* Convert mass threshold to density */

  densthresh = *massthresh / enzo::pow(*dx, 3);
  dx2 = (*dx) * (*dx);
  if (*jlrefine > 0) {
    jlsquared = ((double)((*gamma) * pi * kboltz / GravConst) / ((double)(*d1) * mh)) /
                enzo::pow(*x1, 2) / (*mu) / enzo::pow((*jlrefine), 2);
  }

  /* Set new particle index to number of created star particles */

  ii = *np;

  /* Look for existing sink particles */

  nsinks = 0;
  for (n = 0; n < *npold; n++)
    if (typeold[n] == *ctype)
      nsinks++;

  enzo::ScratchScope scratch;
  Eint *sink_index = (nsinks > 0) ? scratch.alloc<Eint>(nsinks) : nullptr;

  nsinks = 0;
  for (n = 0; n < *npold; n++) {
    if (typeold[n] == *ctype) {
      sink_index[nsinks++] = n;
    }
  }

  double umass = (*d1) * enzo::pow(*x1, 3) / SolarMass;
  xo = 1;
  yo = *nx;
  zo = (*nx) * (*ny);

  /* Accretion & stellar wind feedback run only for star_maker8 (not star_maker9). */
  if (!big_star_mode) {
    /* sink particle accretes gas from parent cell according to modified Bondi-Hoyle formula.
     Reference: M. Ruffert, ApJ (1994) 427 342. Kernal section from Krumholtz et al 2004 */
    double G = GravConst * (*d1) * enzo::pow(*t1, 2);
    //printf("note:   G = %" FSYM" in code units \n",G);
    double csgrid2, radius2, radius;
    Real densgrid, tempgrid, msink, drho, usink, vsink, wsink, vrel2, vrelc2, vreld2, mdot;
    FLOAT r_bh, r_k, x_cell, y_cell, z_cell, weight_total, density_sum, dens_sum, del_rho;
    FLOAT ugridc, vgridc, wgridc;
    FLOAT radius_cell[MAX_SUPERCELL_NUMBER];
    FLOAT radius2_cell[MAX_SUPERCELL_NUMBER];
    FLOAT weight_cell[MAX_SUPERCELL_NUMBER];

    if (AccretionKernal == 2) {
    } else if (AccretionKernal == 1) {  // KERNAL SECTION
      for (n = 0; n < nsinks; n++) {
        bb = sink_index[n];

        if (mpold[bb] < 0.0)
          continue;

        i = (xpold[bb] - *xstart) / (*dx);
        j = (ypold[bb] - *ystart) / (*dx);
        k = (zpold[bb] - *zstart) / (*dx);
        index = i + (j + k * (*ny)) * (*nx);

        densgrid = d[index];
        ugrid = u[index];
        vgrid = v[index];
        wgrid = w[index];
        tempgrid = temp[index];
        msink = mpold[bb] * enzo::pow(*dx, 3);
        usink = upold[bb];
        vsink = vpold[bb];
        wsink = wpold[bb];
        // printf("sink velocity = %" FSYM",%" FSYM", %" FSYM" cgs \n", usink*(*v1), vsink*(*v1),  wsink*(*v1) );
        // printf("gas velocity = %g, %g, %g cgs \n", ugrid*(*v1), vgrid*(*v1),  wgrid*(*v1) );
        csgrid2 = kboltz * tempgrid / mh / enzo::pow(*v1, 2);
        vrel2 =
            enzo::pow(ugrid - usink, 2) + enzo::pow(vgrid - vsink, 2) + enzo::pow(wgrid - wsink, 2);
        r_bh = G * msink / (csgrid2 + vrel2);
        // printf("star_maker8: msink = %g = %g SolarMass, G = %g, csgrid2 = %g, vrel2 = %g, csgrid = %g cm/s, vrel = %g cm/s \n", msink, msink*umass, G, csgrid2, vrel2, pow(csgrid2,0.5)*(*v1), pow(vrel2,0.5)*(*v1));
        // printf("star_maker8: Accretion routine, r_bh = %g = %g pc, dx = %g = %g pc, r_bh/dx = %" FSYM"\n",r_bh, r_bh*(*x1)/pc_cm,*dx, *dx*(*x1)/pc_cm, r_bh/(*dx));
        if (r_bh / (*dx) < 0.25)
          r_k = (*dx) / 4.0;
        else if (r_bh / (*dx) <= 2.0)
          r_k = r_bh;
        else
          r_k = 2 * (*dx);
        // printf("    star_maker8: Accretion routine, r_k = %g = %g pc, dx = %g = %g pc, r_k/dx = %" FSYM"\n",r_k, r_k*(*x1)/pc_cm,*dx, *dx*(*x1)/pc_cm, r_k/(*dx));

        n_cell = 0;
        m_cell = 0;
        weight_total = 0.0;
        density_sum = 0.0;
        ugridc = 0.0;
        vgridc = 0.0;
        wgridc = 0.0;
        /* Caclualte the weights and weighted mean mass */
        for (Eint kk = -4; kk <= 4; kk++) {
          if (k + kk < 0 || k + kk >= *nz)
            continue;
          for (Eint jj = -4; jj <= 4; jj++) {
            if (j + jj < 0 || j + jj >= *ny)
              continue;
            for (Eint ii = -4; ii <= 4; ii++) {
              if (i + ii < 0 || i + ii >= *nx)
                continue;
              x_cell = ii * (*dx), y_cell = jj * (*dx), z_cell = kk * (*dx);
              radius2 = enzo::pow(x_cell, 2) + enzo::pow(y_cell, 2) + enzo::pow(z_cell, 2);
              radius = sqrt(radius2);
              radius_cell[n_cell] = radius;
              radius2_cell[n_cell] = radius2;
              ind_cell[n_cell] = i + ii + (j + jj + (k + kk) * (*ny)) * (*nx);
              if (radius > 4.0 * (*dx))
                weight_cell[n_cell] = 0.0;
              else {
                weight_cell[n_cell] =
                    d[ind_cell[n_cell]] * exp((-radius2_cell[n_cell]) / enzo::pow(r_k, 2));
                density_sum += d[ind_cell[n_cell]] * weight_cell[n_cell];
                ugridc += u[ind_cell[n_cell]] * weight_cell[n_cell];
                vgridc += v[ind_cell[n_cell]] * weight_cell[n_cell];
                wgridc += w[ind_cell[n_cell]] * weight_cell[n_cell];
                weight_total += weight_cell[n_cell];
              }
              n_cell++;
            }
          }
        }

        if (weight_total > 0.0) {
          densgrid = density_sum / weight_total;
          ugridc /= weight_total;
          vgridc /= weight_total;
          wgridc /= weight_total;
        } else {
          densgrid = d[index];
          ugridc = u[index];
          vgridc = v[index];
          wgridc = w[index];
        }
        vrelc2 = enzo::pow(ugridc - usink, 2) + enzo::pow(vgridc - vsink, 2) +
                 enzo::pow(wgridc - wsink, 2);
        // printf("averaged gas velocity = %g, %g, %g cgs, vrelc2 = %g , vrel2 = %g \n", ugridc*(*v1), vgridc*(*v1),  wgridc*(*v1), vrelc2, vrel2 );

        /* Loop for finding correct vrel */
        Eint nloops = 0;
        while (nloops < 32 && vrel2 > 0.0 && vrelc2 > 0.0 &&
               (vrelc2 / vrel2 < 0.5 || vrel2 / vrelc2 < 0.5)) {
          vreld2 = vrel2;
          vrel2 = vrelc2;
          enzo::print("\n XXX star_maker8: recalculate r_bh XXX  \n");
          r_bh = G * msink / (csgrid2 + vrel2);
          // printf("    star_maker8: msink = %g = %g SolarMass, G = %g, csgrid2 = %g, vrel2 = %g, csgrid = %g cm/s, vrelc = %g cm/s \n", msink, msink*umass, G, csgrid2, vrelc2, pow(csgrid2,0.5)*(*v1), pow(vrel2,0.5)*(*v1));
          // printf("    star_maker8: Accretion routine, r_bh = %g = %g pc, dx = %g = %g pc, r_bh/dx = %" FSYM"\n",r_bh, r_bh*(*x1)/pc_cm,*dx, *dx*(*x1)/pc_cm, r_bh/(*dx));
          if (r_bh / (*dx) < 0.25)
            r_k = (*dx) / 4.0;
          else if (r_bh / (*dx) <= 2.0)
            r_k = r_bh;
          else
            r_k = 2 * (*dx);
          // printf("    star_maker8: Accretion routine, r_k = %g = %g pc, dx = %g = %g pc, r_k/dx = %" FSYM"\n",r_k, r_k*(*x1)/pc_cm,*dx, *dx*(*x1)/pc_cm, r_k/(*dx));

          n_cell = 0;
          m_cell = 0;
          weight_total = 0.0;
          density_sum = 0.0;
          ugridc = 0.0;
          vgridc = 0.0;
          wgridc = 0.0;
          /* Caclualte the weights and weighted mean mass */
          for (Eint kk = -4; kk <= 4; kk++) {
            if (k + kk < 0 || k + kk >= *nz)
              continue;
            for (Eint jj = -4; jj <= 4; jj++) {
              if (j + jj < 0 || j + jj >= *ny)
                continue;
              for (Eint ii = -4; ii <= 4; ii++) {
                if (i + ii < 0 || i + ii >= *nx)
                  continue;
                x_cell = ii * (*dx), y_cell = jj * (*dx), z_cell = kk * (*dx);
                radius2 = enzo::pow(x_cell, 2) + enzo::pow(y_cell, 2) + enzo::pow(z_cell, 2);
                radius = sqrt(radius2);
                radius_cell[n_cell] = radius;
                radius2_cell[n_cell] = radius2;
                ind_cell[n_cell] = i + ii + (j + jj + (k + kk) * (*ny)) * (*nx);
                if (radius > 4.0 * (*dx))
                  weight_cell[n_cell] = 0.0;
                else {
                  weight_cell[n_cell] = exp((-radius2_cell[n_cell]) / enzo::pow(r_k, 2));
                  density_sum += d[ind_cell[n_cell]] * weight_cell[n_cell];
                  ugridc += u[ind_cell[n_cell]] * weight_cell[n_cell];
                  vgridc += v[ind_cell[n_cell]] * weight_cell[n_cell];
                  wgridc += w[ind_cell[n_cell]] * weight_cell[n_cell];
                  weight_total += weight_cell[n_cell];
                }
                n_cell++;
              }
            }
          }
          if (weight_total > 0.0) {
            densgrid = density_sum / weight_total;
            ugridc /= weight_total;
            vgridc /= weight_total;
            wgridc /= weight_total;
          } else {
            densgrid = d[index];
            ugridc = u[index];
            vgridc = v[index];
            wgridc = w[index];
          }
          vrelc2 = enzo::pow(ugridc - usink, 2) + enzo::pow(vgridc - vsink, 2) +
                   enzo::pow(wgridc - wsink, 2);
          // printf("averaged gas velocity = %g, %g, %g cgs, vrelc2 = %g , vrel2 = %g \n", ugridc*(*v1), vgridc*(*v1), wgridc*(*v1), vrelc2, vrel2 );
          if (vrel2 > 0.0 && vrelc2 > 0.0 && (vrelc2 / vrel2 < 0.5 || vrel2 / vrelc2 < 0.5))
            enzo::print("XXXX need another loop!!! \n");
          if (vreld2 > 0.0 && vrel2 > 0.0 && vreld2 / vrel2 > 0.95 && vrel2 / vreld2 > 0.95) {
            vrelc2 = 0.5 * (vrelc2 + vrel2);
            enzo::print(" possible jumping loop, set vrelc2 to average of vrelc2 and vrel2 \n");
          }
          nloops++;
          if (nloops > 10)
            break;
        }

        densgrid *= enzo::min(enzo::pow((*dx) / r_bh, 1.5), 1.0);
        mdot = 4.0 * pi * densgrid * enzo::pow(r_bh, 2) * sqrt(1.2544 * csgrid2 + vrel2);
        drho = mdot * (*dt) / enzo::pow(*dx, 3);
        /* printf("dt = %g, mdot * (*dt) / POW(*dx,3) = %g, 0.25 * d[index] =%g  \n",(*dt),mdot * (*dt) / POW(*dx,3),0.25 * d[index] );
      printf("    star_maker8: densgrid = %g cgs \n",densgrid*(*d1));
	printf("weight_total  = %" FSYM"\n",weight_total);
	printf("drho  = %g\n",drho ); */

        /* Subtract mass from Grid */
        DensityFloor = 1.e-34 / (*d1);
        dens_sum = 0.0;
        for (Eint ic = 0; ic < n_cell; ic++) {
          //printf(" ic = %" ISYM"\n", ic);
          //printf("ind_cell[ic]  = %" ISYM"\n",ind_cell[ic]);
          //printf("d[ind_cell[ic]] = %g = %g cgs \n",d[ind_cell[ic]],d[ind_cell[ic]]*(*d1)  );
          //printf("weight_cell[ic]  = %g\n",weight_cell[ic] );
          //printf("DensityFloor =%g = %g cgs \n",DensityFloor, DensityFloor*(*d1));
          if (d[ind_cell[ic]] - (weight_cell[ic] / weight_total) * drho < DensityFloor)
            enzo::print(
                "DENSITY lower limit reached,d[ind_cell[ic]]-(weight_cell[ic]/weight_total)*drho = "
                "{}, d[ind_cell[ic]] = {:g}, (weight_cell[ic]/weight_total)*drho = {},DensityFloor "
                "= "
                "{:g}\n",
                enzo::full_prec(d[ind_cell[ic]] - (weight_cell[ic] / weight_total) * drho),
                d[ind_cell[ic]], enzo::full_prec((weight_cell[ic] / weight_total) * drho),
                DensityFloor);
          del_rho =
              enzo::min((weight_cell[ic] / weight_total) * drho, d[ind_cell[ic]] - DensityFloor);
          d[ind_cell[ic]] =
              enzo::max(DensityFloor, d[ind_cell[ic]] - (weight_cell[ic] / weight_total) * drho);
          //printf("DEL_RHO = %g \n",del_rho );
          dens_sum += del_rho;
        }
        /* printf("   star_maker8 CHECK: dens_sum/drho = %" FSYM"\n", dens_sum/drho );
      printf("star_maker8: Accretion routine, mass added = %g = %g SolarMass, drho = %g\n",drho*POW(*dx,3),drho*POW(*dx,3)*umass,drho );
      printf("   star_maker8 CHECK: dens_sum/mpold[bb] = %g\n", dens_sum/mpold[bb] ); */
        upold[bb] = 0.0;  //(mpold[bb]*usink + drho*ugridc) / (mpold[bb] + drho);
        vpold[bb] = 0.0;  //(mpold[bb]*vsink + drho*vgridc) / (mpold[bb] + drho);
        wpold[bb] = 0.0;  //(mpold[bb]*wsink + drho*wgridc) / (mpold[bb] + drho);
        mpold[bb] += dens_sum;
        dmold[bb] += dens_sum * enzo::pow(*dx, 3);

        //      d[index]  -= drho;
      }
    } else {
      for (n = 0; n < nsinks; n++) {
        bb = sink_index[n];

        if (mpold[bb] < 0.0)
          continue;

        i = (xpold[bb] - *xstart) / (*dx);
        j = (ypold[bb] - *ystart) / (*dx);
        k = (zpold[bb] - *zstart) / (*dx);
        index = i + (j + k * (*ny)) * (*nx);

        densgrid = d[index];
        ugrid = u[index];
        vgrid = v[index];
        wgrid = w[index];
        tempgrid = temp[index];
        msink = mpold[bb] * enzo::pow(*dx, 3);
        usink = upold[bb];
        vsink = vpold[bb];
        wsink = wpold[bb];

        csgrid2 = kboltz * tempgrid / mh / enzo::pow(*v1, 2);
        vrel2 =
            enzo::pow(ugrid - usink, 2) + enzo::pow(vgrid - vsink, 2) + enzo::pow(wgrid - wsink, 2);
        //printf("star_maker8: Accretion routine, csgrid2 = %" FSYM", vrel2 = %" FSYM", Mach = %" FSYM"\n", csgrid2, vrel2, POW(vrel2/csgrid2,0.5));
        //printf("star_maker8: Accretion routine, CGS csgrid = %" FSYM", vrel = %" FSYM"\n", POW(csgrid2*POW(*v1,2),0.5), POW(vrel2*POW(*v1,2),0.5));
        //printf("star_maker8: Accretion routine, msink = %" FSYM" = %" FSYM" SolarMass\n", msink, msink*umass );
        r_bh = G * msink / (csgrid2 + vrel2);
        // printf("star_maker8: Accretion routine, r_bh = %" FSYM" = %" FSYM" pc, dx = %" FSYM" = %" FSYM" pc, r_bh/dx = %" FSYM"\n",r_bh, r_bh*(*x1)/pc_cm,*dx, *dx*(*x1)/pc_cm, r_bh/(*dx));
        densgrid *= enzo::min(enzo::pow((*dx) / r_bh, 1.5), 1.0);
        mdot = 4.0 * pi * densgrid * enzo::pow(r_bh, 2) * sqrt(1.2544 * csgrid2 + vrel2);
        drho = enzo::min(mdot * (*dt) / enzo::pow(*dx, 3), 0.25 * d[index]);

        /*maxdens = jlsquared * temp[index] / dx2;
	drho = max(0.0, d[index] - maxdens);*/
        //printf("star_maker8: Accretion routine, mass added = %" FSYM" SolarMass, drho = %" FSYM"\n",drho*POW(*dx,3)*umass,drho );

        upold[bb] = (mpold[bb] * usink + drho * ugrid) / (mpold[bb] + drho);
        vpold[bb] = (mpold[bb] * vsink + drho * vgrid) / (mpold[bb] + drho);
        wpold[bb] = (mpold[bb] * wsink + drho * wgrid) / (mpold[bb] + drho);
        mpold[bb] += drho;
        dmold[bb] += drho * enzo::pow(*dx, 3);
        d[index] -= drho;
      }
    }
    /* Add stellar wind feedback (protostellar jets: SW 1 by B-field, SW 2/6 random) */

    Real StellarWindThresholdMass = 22.1;
    Real StellarWindMomentumPerStellarMass = 5e6;
    Real StellarWindEjectionFraction = 0.2;
    Real fe = StellarWindEjectionFraction;
    Real p_star = StellarWindMomentumPerStellarMass / (*v1);
    Real m_wind = StellarWindThresholdMass / umass;
    Real p_wind;
    Real b_c, bx_c, by_c, bz_c, costheta = cos(pi / 3.9), v_wind, rho_wind, nx_b, ny_b, nz_b;

    const bool jet_by_b = (StellarWindFeedback == 1 && bx != NULL);
    const bool jet_by_rand = ((StellarWindFeedback == 2 || StellarWindFeedback == 6) && bx == NULL);
    if (jet_by_b || jet_by_rand) {
      if (jet_by_rand) {
        enzo::print("Feedback 2 (or 6) working.........\n");
      }
      enzo::subgrid::SupercellJetEdge jet_edges[MAX_SUPERCELL_NUMBER];
      for (n = 0; n < nsinks; n++) {
        bb = sink_index[n];

        if (mpold[bb] < 0.0)
          continue;

        i = (xpold[bb] - *xstart) / (*dx);
        j = (ypold[bb] - *ystart) / (*dx);
        k = (zpold[bb] - *zstart) / (*dx);
        index = i + (j + k * (*ny)) * (*nx);

        /* Decide whether mass increase reached the ejection threshold */

        if (dmold[bb] < m_wind)
          continue;
        if (mpold[bb] * enzo::pow(*dx, 3) * umass < StellarWindTurnOnMass &&
            (*t - tcpold[bb]) * (*t1) < 1e5 * yr_s)
          continue;
        if (jet_by_b) {
          enzo::print("Feedback 1 running.........\n");
        }

        Eint first = (dmold[bb] > 0.99 * mpold[bb] * enzo::pow(*dx, 3)) ? 1 : 0;

        /* Decide whether the current grid contains the whole supercell */

        if (i < *ibuff + 2 || i > *nx - *ibuff - 3 || j < *ibuff + 2 || j > *ny - *ibuff - 3 ||
            k < *ibuff + 2 || k > *nz - *ibuff - 3)
          continue;

        /* Calculate the total wind momentum */

        p_wind = p_star * sqrt(mpold[bb] * enzo::pow(*dx, 3) * umass / 10.0) * (1 - fe) * dmold[bb];

        /* Find the jet axis direction (local B field or random unit vector) */

        if (first == 1) {
          if (jet_by_b) {
            bx_c = bx[index];
            by_c = by[index];
            bz_c = bz[index];
          } else {
            bx_c = rand() / static_cast<Real>(RAND_MAX);
            by_c = rand() / static_cast<Real>(RAND_MAX);
            bz_c = rand() / static_cast<Real>(RAND_MAX);
          }
          b_c = sqrt(enzo::pow(bx_c, 2) + enzo::pow(by_c, 2) + enzo::pow(bz_c, 2));
          if (b_c > 0.0) {
            nx_b = bx_c / b_c;
            ny_b = by_c / b_c;
            nz_b = bz_c / b_c;
          } else {
            nx_b = 0.0;
            ny_b = 0.0;
            nz_b = 1.0;
          }
          if (jet_by_b) {
            enzo::print("StellarWindFeedback = 1 l219, nx_b = {:f}, ny_b = {:f}, nz_b = {:f}\n",
                        nx_b, ny_b, nz_b);
          }
          nx_jet[bb] = nx_b;
          ny_jet[bb] = ny_b;
          nz_jet[bb] = nz_b;
        } else {
          nx_b = nx_jet[bb];
          ny_b = ny_jet[bb];
          nz_b = nz_jet[bb];
        }

        /* Find supercell edge cells inside opening cone and sum their mass */

        n_cell = enzo::subgrid::CollectSupercellJetEdges(i, j, k, *nx, *ny, 2, nx_b, ny_b, nz_b,
                                                         costheta, MAX_SUPERCELL_NUMBER, jet_edges);
        if (n_cell <= 0)
          continue;
        m_cell = 0;
        for (Eint ic = 0; ic < n_cell; ic++) {
          m_cell += d[jet_edges[ic].index] * enzo::pow(*dx, 3);
        }

        /* Calculate the feedback velocity and jet density */
        const Real denom_mass = m_cell + fe * dmold[bb];
        if (denom_mass <= 0.0)
          continue;
        v_wind = p_wind / denom_mass;
        rho_wind = denom_mass / (n_cell * enzo::pow(*dx, 3));

        if (jet_by_b) {
          enzo::print(
              "Wind injected: id={}, vwind={:g}, n_cell={}, x=({}, {}, {}), n=({:g},{:g},{:g},), ",
              idold[bb], v_wind * (*v1), n_cell, enzo::full_prec(xpold[bb]),
              enzo::full_prec(ypold[bb]), enzo::full_prec(zpold[bb]), nx_b, ny_b, nz_b);
          enzo::print(" m_cell={:g}, dm={:g}, rho_wind={:g}, p_wind={:g}\n", m_cell * umass,
                      dmold[bb] * umass, rho_wind * (*d1), p_wind);
        }

        if (v_wind * (*v1) > 1e9)
          return FAIL;

        /* Do the parallel jet feedback */
        for (Eint ic = 0; ic < n_cell; ic++) {
          const Eint cidx = jet_edges[ic].index;
          d[cidx] = rho_wind;
          Eint dir_sign = enzo::sign(jet_edges[ic].nx * nx_b + jet_edges[ic].ny * ny_b +
                                     jet_edges[ic].nz * nz_b);
          const Real u_new = dir_sign * nx_b * v_wind;
          const Real v_new = dir_sign * ny_b * v_wind;
          const Real w_new = dir_sign * nz_b * v_wind;
          if (*imethod != 2) {
            te[cidx] -=
                0.5 * (enzo::pow(u[cidx], 2) + enzo::pow(v[cidx], 2) + enzo::pow(w[cidx], 2));
            te[cidx] += 0.5 * (u_new * u_new + v_new * v_new + w_new * w_new);
            if (*idual == 1 && ge != NULL) {
              ge[cidx] = enzo::max(ge[cidx], Real(0.0));
            }
          }
          u[cidx] = u_new;
          v[cidx] = v_new;
          w[cidx] = w_new;
        }

        /* Subtract the ejected mass and set dm to be zero */

        mpold[bb] -= fe * dmold[bb] / enzo::pow(*dx, 3);
        dmold[bb] = 0.0;
      }
    }

    /* StellarWindFeedback 3: Isotropic wind */

    Real mdot_wind =
        1e-5 * (*dt) * (*t1) /
        (yr_s * umass); /* 10^-5 solar mases per year - this is in code units: density x length^3*/
    //printf("Adding Stellar wind 3: dt =%e, mdot =%e, Vwind =%e, rho_wind =%e \n",dt,mdot_wind*umass/(*t1),v_wind*(*v1),rho_wind*(*d1));
    Real SolidAngle;
    FLOAT mdot_wind1, mdot_wind2;
    if (StellarWindFeedback == 3 || StellarWindFeedback == 6) {
      enzo::print("Feedback 3 (or 6) working.........\n");
      //printf("mdotwind = %e\n",mdot_wind);
      // printf("STELLAR WIND FEEDBACK = 3\n");
      for (n = 0; n < nsinks; n++) {
        bb = sink_index[n];

        if (mpold[bb] * enzo::pow(*dx, 3) * umass < MSStellarWindTurnOnMass) {
          continue;
        }

        v_wind = 1.e5 *
                 (-355.554 + 892.32 * log10(mpold[bb] * enzo::pow(*dx, 3) * umass - 5.24765)) /
                 (*v1);
        mdot_wind1 =
            (enzo::pow(10, -9.47) * enzo::pow(mpold[bb] * enzo::pow(*dx, 3) * umass, 2.2427)) *
            ((*t1) * (*dx) / v_wind) / (yr_s * umass);
        mdot_wind2 =
            (enzo::pow(10, -9.47) * enzo::pow(mpold[bb] * enzo::pow(*dx, 3) * umass, 2.2427)) *
            (*dt) * (*t1) / (yr_s * umass);
        mdot_wind = enzo::max(mdot_wind1, mdot_wind2);
        //(POW(10,-9.47)*POW(mpold[bb]*POW(*dx,3)*umass,2.2427)) - mass loss in SolarMass/yr (from N. Smith 2006 table 1)
        mdot_wind = mdot_wind / (4.0 * pi); /* mass Per solid angle */

        enzo::print(
            "\n Mass star = {:e} SolarMass, Mdot_wind = {:e} SolarMass/yr, and v_wind = {:e} cm/s "
            "\n "
            "\n",
            mpold[bb] * enzo::pow(*dx, 3) * umass,
            (4.0 * pi) * mdot_wind / ((*dt) * (*t1) / (yr_s * umass)), v_wind * (*v1));

        i = (xpold[bb] - *xstart) / (*dx);
        j = (ypold[bb] - *ystart) / (*dx);
        k = (zpold[bb] - *zstart) / (*dx);

        index = i + (j + k * (*ny)) * (*nx);

        /* Decide whether the current grid contains the whole supercell */

        if (i < 3 || i > *nx - 4 || j < 3 || j > *ny - 4 || k < 3 || k > *nz - 4)
          continue;

        n_cell = 0;
        m_cell = 0;

        /* Caclualte the total mass of the supercell */
        for (Eint kk = -3; kk <= 3; kk++) {
          for (Eint jj = -3; jj <= 3; jj++) {
            for (Eint ii = -3; ii <= 3; ii++) {
              if (ii == 0 && jj == 0 && kk == 0)
                continue;
              if (enzo::abs(ii) != 3 && enzo::abs(jj) != 3 && enzo::abs(kk) != 3)
                continue;

              x_cell = ii * (*dx), y_cell = jj * (*dx), z_cell = kk * (*dx);
              radius2 = enzo::pow(x_cell, 2) + enzo::pow(y_cell, 2) + enzo::pow(z_cell, 2);
              radius = sqrt(radius2);
              radius_cell[n_cell] = radius;
              radius2_cell[n_cell] = enzo::pow(ii, 2) + enzo::pow(jj, 2) + enzo::pow(kk, 2);
              // printf("Radius Squared = %f\n",radius2_cell[n_cell]);
              ind_cell[n_cell] = i + ii + (j + jj + (k + kk) * (*ny)) * (*nx);
              nx_cell[n_cell] = x_cell / radius_cell[n_cell];
              ny_cell[n_cell] = y_cell / radius_cell[n_cell];
              nz_cell[n_cell] = z_cell / radius_cell[n_cell];
              m_cell += d[ind_cell[n_cell]] * enzo::pow(*dx, 3);
              n_cell++;
            }
          }
        }

        /* Calculate the wind mass */

        // rho_wind = rho_wind/(n_cell*POW((*dx),3)) /* Density per solid angle in units of density code units */

        /* Do the feedback */

        //printf("n_cell = %" ISYM " \n", n_cell);
        Real m_wind = 0.0;
        for (Eint ic = 0; ic < n_cell; ic++) {
          //v_wind = mdot_wind/(4.0*pi*POW(radius_cell[ic],2)*rho_wind);
          //rho_wind = mdot_wind/(4.0*pi*POW(radius_cell[ic],2)*v_wind);
          // m_wind += rho_wind*POW(*dx,3);;
          Real u1 = u[ind_cell[ic]], v1 = v[ind_cell[ic]], w1 = w[ind_cell[ic]];
          if (radius2_cell[ic] == 9.0)
            SolidAngle = 0.101796321; /*requires -3 -> 3 for suppercell */
          else if (radius2_cell[ic] == 10.0)
            SolidAngle = 0.0886801635;
          else if (radius2_cell[ic] == 11.0)
            SolidAngle = 0.0783382419;
          else if (radius2_cell[ic] == 13.0)
            SolidAngle = 0.0622518433;
          else if (radius2_cell[ic] == 14.0)
            SolidAngle = 0.0567666590;
          else if (radius2_cell[ic] == 17.0)
            SolidAngle = 0.0442920207;
          else if (radius2_cell[ic] == 18.0)
            SolidAngle = 0.0454334545;
          else if (radius2_cell[ic] == 19.0)
            SolidAngle = 0.0426303472;
          else if (radius2_cell[ic] == 22.0)
            SolidAngle = 0.0356113280;
          else if (radius2_cell[ic] == 27.0)
            SolidAngle = 0.0302870901;
          else {
            SolidAngle = 4. * pi / n_cell;
            enzo::print(
                "star_maker8.C line 373: Radius squared is wrong?!? radius ={:f}, n_cell = {}\n",
                radius2_cell[ic], n_cell);
          }
          rho_wind = mdot_wind * SolidAngle / (enzo::pow((*dx), 3));
          //printf("rho_wind = %e cgs\n",rho_wind*(*d1));
          m_wind += rho_wind * enzo::pow(*dx, 3);
          d[ind_cell[ic]] = rho_wind;
          u[ind_cell[ic]] = nx_cell[ic] * v_wind;
          v[ind_cell[ic]] = ny_cell[ic] * v_wind;
          w[ind_cell[ic]] = nz_cell[ic] * v_wind;

          if (*imethod != 2) {
            te[ind_cell[ic]] -= 0.5 * (u1 * u1 + v1 * v1 + w1 * w1);
            te[ind_cell[ic]] += 0.5 * v_wind * v_wind;
          }
        }

        // if (m_wind > 0.0) printf("  density in cells changed, dt = %e, t = %e\n",(*dt),(*t));
        /* Substract the ejected mass and set dm to be zero */
        /*printf("Iso-wind injected: dt = %e s, vwind=%g, n_cell=%" ISYM", xp=(%g, %g, %g),m_star = %e, m_cell=%e, m_wind=%e, rho=%e, umass = %e\n", 
	     (*dt)*(*t1),v_wind*(*v1), n_cell, xpold[bb], ypold[bb], zpold[bb],mpold[bb]*umass , m_cell*umass,m_wind*umass, rho_wind*(*d1),umass);
      printf("Iso-wind injected: volume = %e code, %e cgs\n",cells_volume, cells_volume*POW((*x1),3));*/

        mpold[bb] += (m_cell - m_wind) / enzo::pow(*dx, 3);
      }
    }
  }  // end if (!big_star_mode)

  /* Loop over grid looking for a cell with mass larger than massthres */

  if ((!big_star_mode || BigStarFormationDone == 0) && *level == MaximumRefinementLevel) {
    for (k = *ibuff; k < *nz - *ibuff; k++) {
      for (j = *ibuff; j < *ny - *ibuff; j++) {
        index = (k * (*ny) + j) * (*nx) + (*ibuff);
        for (i = *ibuff; i < *nx - *ibuff; i++, index++) {
          /* Finest level of refinement and density greater than threshold? */

          if (*jlrefine > 0)
            jeansthresh = jlsquared * temp[index] / d[index];

          if (r[index] == 0 && (d[index] > densthresh || (*jlrefine > 0 && dx2 > jeansthresh))) {
            xpos = *xstart + ((Real)i - 0.5) * (*dx);
            ypos = *ystart + ((Real)j - 0.5) * (*dx);
            zpos = *zstart + ((Real)k - 0.5) * (*dx);

            nearestdx2 = 1e20;
            for (cc = 0; cc < nsinks; cc++) {
              n = sink_index[cc];
              if (mpold[n] * umass < 3.0)
                continue;
              delx = xpos - xpold[n];
              dely = ypos - ypold[n];
              delz = zpos - zpold[n];
              dist2 = delx * delx + dely * dely + delz * delz;

              /* If sink is within BigStarSeparation of the closest one, track it */
              if (dist2 < enzo::pow(BigStarSeparation, 2) && dist2 < nearestdx2) {
                nearestdx2 = dist2;
              }
            }  // ENDFOR old particles

            if (ii < *nmax) {
              if (big_star_mode && BigStarFormation != 1) {
                enzo::print("star_maker 9 called but not BigStarFormation \n");
                continue;
              }

              if (big_star_mode) {
                /* Synchronized collectively across ranks in StarParticleFinalize via
                   CommunicationMaxValue(BigStarFormationDone); never invoke a collective
                   MPI_Bcast inside a per-grid cell loop. */
                BigStarFormationDone = 1;
                enzo::print("BigStarFormation: Star made at {:f}, {:f}, {:f} \n ", xpos, ypos,
                            zpos);
              } else {
                /* Calculate change in density and remove mass from grid */
                if (*jlrefine > 0)
                  maxdens = enzo::min(jlsquared * temp[index] / dx2, densthresh);
                else
                  maxdens = densthresh;
                adddens = d[index] - maxdens;
                d[index] = maxdens;
              }

              /* Get velocity at grid center (averaged over cells ... ONLY for PPM) */

              if (*imethod == 2) {
                ugrid = 0.5 * (u[index] + u[index + xo]);
                vgrid = 0.5 * (v[index] + v[index + yo]);
                wgrid = 0.5 * (w[index] + w[index + zo]);
              } else {
                total_density = d[index] + d[index - xo] + d[index + xo] + d[index - yo] +
                                d[index + yo] + d[index - zo] + d[index + zo];

                ugrid = (u[index] * d[index] + u[index - xo] * d[index - xo] +
                         u[index + xo] * d[index + xo] + u[index - yo] * d[index - yo] +
                         u[index + yo] * d[index + yo] + u[index - zo] * d[index - zo] +
                         u[index + zo] * d[index + zo]) /
                        total_density;

                vgrid = (v[index] * d[index] + v[index - xo] * d[index - xo] +
                         v[index + xo] * d[index + xo] + v[index - yo] * d[index - yo] +
                         v[index + yo] * d[index + yo] + v[index - zo] * d[index - zo] +
                         v[index + zo] * d[index + zo]) /
                        total_density;

                wgrid = (w[index] * d[index] + w[index - xo] * d[index - xo] +
                         w[index + xo] * d[index + xo] + w[index - yo] * d[index - yo] +
                         w[index + yo] * d[index + yo] + w[index - zo] * d[index - zo] +
                         w[index + zo] * d[index + zo]) /
                        total_density;
              }

              if (big_star_mode) {
                enzo::print("star_maker9: making new star, type = {}\n", *ctype);
                mp[ii] = 0.0;
                type[ii] = -*ctype;
                tdp[ii] = 1.0e20;
                dm[ii] = 0.0;
              } else {
                mp[ii] = adddens;
                type[ii] = *ctype;
                tdp[ii] = 0.0;
                dm[ii] = adddens * enzo::pow(*dx, 3);
              }

              /* Set positions, velocities, and creation time */

              xp[ii] = xpos;
              yp[ii] = ypos;
              zp[ii] = zpos;
              up[ii] = ugrid;
              vp[ii] = vgrid;
              wp[ii] = wgrid;
              tcp[ii] = (Real)*t;

              ii++;
            }  // ENDIF create a new sink
          }  // ENDIF make sink particle
        }  // ENDFOR i
      }  // ENDFOR j
    }  // ENDFOR k
  }  // if (level == maxlevel)

  const char *maker_name = big_star_mode ? "star_maker9" : "star_maker8";
  if (ii > 0)
    enzo::print("P({}): {}[add]: {} new sink particles\n", *nproc, maker_name, ii);

  if (ii >= *nmax) {
    enzo::print(stdout, "{}: reached max new particle count", maker_name);
    return FAIL;
  }

  *np = ii;
  return SUCCESS;
}

Eint star_maker8(Eint *nx, Eint *ny, Eint *nz, Eint *size, Real *d, Real *te, Real *ge, Real *u,
                 Real *v, Real *w, Real *bx, Real *by, Real *bz, Real *dt, Real *r, Real *dx,
                 FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1,
                 Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff,
                 Eint *imethod, Eint *idual, Real *massthresh, Eint *level, Eint *np, FLOAT *xp,
                 FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp,
                 Real *dm, Eint *type, Eint *npold, FLOAT *xpold, FLOAT *ypold, FLOAT *zpold,
                 Real *upold, Real *vpold, Real *wpold, Real *mpold, Real *tcpold, Real *tdpold,
                 Real *dmold, Real *nx_jet, Real *ny_jet, Real *nz_jet, Eint *typeold, PINT *idold,
                 Eint *ctype, Real *jlrefine, Real *temp, Real *gamma, Real *mu, Eint *nproc,
                 Eint *nstar) {
  return star_maker8_impl(nx, ny, nz, size, d, te, ge, u, v, w, bx, by, bz, dt, r, dx, t, z,
                          procnum, d1, x1, v1, t1, nmax, xstart, ystart, zstart, ibuff, imethod,
                          idual, massthresh, level, np, xp, yp, zp, up, vp, wp, mp, tcp, tdp, dm,
                          type, npold, xpold, ypold, zpold, upold, vpold, wpold, mpold, tcpold,
                          tdpold, dmold, nx_jet, ny_jet, nz_jet, typeold, idold, ctype, jlrefine,
                          temp, gamma, mu, nproc, nstar, /*big_star_mode=*/false);
}

Eint star_maker9(Eint *nx, Eint *ny, Eint *nz, Eint *size, Real *d, Real *te, Real *ge, Real *u,
                 Real *v, Real *w, Real *bx, Real *by, Real *bz, Real *dt, Real *r, Real *dx,
                 FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1,
                 Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff,
                 Eint *imethod, Eint *idual, Real *massthresh, Eint *level, Eint *np, FLOAT *xp,
                 FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp,
                 Real *dm, Eint *type, Eint *npold, FLOAT *xpold, FLOAT *ypold, FLOAT *zpold,
                 Real *upold, Real *vpold, Real *wpold, Real *mpold, Real *tcpold, Real *tdpold,
                 Real *dmold, Real *nx_jet, Real *ny_jet, Real *nz_jet, Eint *typeold, PINT *idold,
                 Eint *ctype, Real *jlrefine, Real *temp, Real *gamma, Real *mu, Eint *nproc,
                 Eint *nstar) {
  return star_maker8_impl(nx, ny, nz, size, d, te, ge, u, v, w, bx, by, bz, dt, r, dx, t, z,
                          procnum, d1, x1, v1, t1, nmax, xstart, ystart, zstart, ibuff, imethod,
                          idual, massthresh, level, np, xp, yp, zp, up, vp, wp, mp, tcp, tdp, dm,
                          type, npold, xpold, ypold, zpold, upold, vpold, wpold, mpold, tcpold,
                          tdpold, dmold, nx_jet, ny_jet, nz_jet, typeold, idold, ctype, jlrefine,
                          temp, gamma, mu, nproc, nstar, /*big_star_mode=*/true);
}
