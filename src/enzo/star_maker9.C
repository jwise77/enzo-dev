/***********************************************************************
  CREATES AND ADDS TO SINK PARTICLES - based on star_maker8

  written by: Elizabeth Harper-Clark
  date:       Sept 2010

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
#include "global_data.h"
#include "phys_constants.h"

#include "CommunicationUtilities.h"

#define USE

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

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
  Eint i, j, k, index, ii, n, cc, nsinks;
  Eint xo, yo, zo;
#define MAX_SUPERCELL_NUMBER 1000
  Real densthresh, ugrid, vgrid, wgrid;
  double jeansthresh = 0.0, jlsquared = 0.0, dx2, dist2, total_density, nearestdx2;
  FLOAT xpos, ypos, zpos, delx, dely, delz;
  double umass = (*d1) * enzo::pow(*x1, 3) / SolarMass;

  //printf("Star Maker 9 running.......\n");

  /* Convert mass threshold to density */

  densthresh = *massthresh / enzo::pow(*dx, 3);
  //densthresh = 1e-12/(*d1);
  dx2 = (*dx) * (*dx);
  //printf("Star Maker 8: densthresh = %g\n", densthresh);
  if (*jlrefine > 0) {
    jlsquared = ((double)((*gamma) * pi * kboltz / GravConst) / ((double)(*d1) * mh)) /
                enzo::pow(*x1, 2) / (*mu) / enzo::pow((*jlrefine), 2);
  }

  /* Set new particle index to number of created star particles */

  ii = *np;

  /* Look for existing sink particles */

  nsinks = 0;
  Eint *sink_index = new Eint[50000];
  for (n = 0; n < *npold; n++) {
    if (typeold[n] == *ctype) {
      sink_index[nsinks++] = n;
    }
  }

  /* For a 3D->1D index, put x+1, y+1, z+1 indices into nice variables */

  xo = 1;
  yo = *nx;
  zo = (*nx) * (*ny);

  //BigStarFormationDone = CommunicationMaxValue(BigStarFormationDone);

  /* Loop over grid looking for a cell with mass larger than massthres */
  //printf("BigStarFormationDone = %" ISYM" MyProcessorNumber = %" ISYM"\n", BigStarFormationDone,MyProcessorNumber);
  if (BigStarFormationDone == 0) {
    if (*level == MaximumRefinementLevel) {
      for (k = *ibuff; k < *nz - *ibuff; k++) {
        for (j = *ibuff; j < *ny - *ibuff; j++) {
          index = (k * (*ny) + j) * (*nx) + (*ibuff);
          for (i = *ibuff; i < *nx - *ibuff; i++, index++) {
            /* Finest level of refinement and density greater than threshold? */

            if (*jlrefine > 0)
              jeansthresh = jlsquared * temp[index] / d[index];
            //printf("jeansthresh = %g \n",jeansthresh);
            //printf("jlsquared = %g \n",jlsquared);printf("temp[index] = %g \n",temp[index]);printf("d[index] = %g \n",d[index]);

            if (r[index] == 0 && (d[index] > densthresh || (*jlrefine > 0 && dx2 > jeansthresh))) {
              //printf("star_maker9: density above thresh-hold - will now make a new star?!\n");
              xpos = *xstart + ((Real)i - 0.5) * (*dx);
              ypos = *ystart + ((Real)j - 0.5) * (*dx);
              zpos = *zstart + ((Real)k - 0.5) * (*dx);

              nearestdx2 = 1e20;
              //float BigStarSeparation = (*x1)/4;
              // printf("BigStarSeparation = %g = %g cgs \n", BigStarSeparation, BigStarSeparation*(*x1) );

              for (cc = 0; cc < nsinks; cc++) {
                n = sink_index[cc];
                if (mpold[n] * umass < 3.0)
                  continue;
                delx = xpos - xpold[n];
                dely = ypos - ypold[n];
                delz = zpos - zpold[n];
                dist2 = delx * delx + dely * dely + delz * delz;

                /* If sink is within 5 cells of the closest one, then add to it */
                if (dist2 < enzo::pow(BigStarSeparation, 2) && dist2 < nearestdx2) {
                  nearestdx2 = dist2;
                }

              }  // ENDFOR old particles
              //printf("star_maker9: nearest old star = %" FSYM"\n",POW(nearestdx2,0.5) );

              if (ii < *nmax) {
                // PUT BIG STAR FORMATION IF STATEMENT HERE
                if (BigStarFormation == 1) {
                  /* Calculate change in density */

                  // 		  if (*jlrefine > 0)
                  // 		    maxdens = min(jlsquared * temp[index] / dx2, densthresh);
                  // 		  else
                  // 		    maxdens = densthresh;
                  // 		  oldrho = d[index];
                  // 		  adddens = d[index] - maxdens;
                  BigStarFormationDone = 1;
                  //StarParticleCreation = 0;
                  //StarParticleFeedback = 0;
                  CommunicationBroadcastValue(&BigStarFormationDone, MyProcessorNumber);
                  //CommunicationBroadcastValue(&StarParticleCreation, MyProcessorNumber);
                  //CommunicationBroadcastValue(&StarParticleFeedback, MyProcessorNumber);

                  /* Remove mass from grid */

                  // 		  d[index] = maxdens;
                  enzo::print("BigStarFormation: Star made at {:f}, {:f}, {:f} \n ", xpos, ypos,
                              zpos);
                  //printf("now BigStarFormation = %" ISYM"\n", BigStarFormation);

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

                  enzo::print("star_maker9: making new star, type = {}\n", *ctype);
                  mp[ii] = 0.0;  //adddens;
                  type[ii] = -*ctype;

                  /* Set positions and velocities */

                  xp[ii] = xpos;
                  yp[ii] = ypos;
                  zp[ii] = zpos;
                  ;
                  up[ii] = ugrid;
                  vp[ii] = vgrid;
                  wp[ii] = wgrid;

                  /* Set creation time */

                  tcp[ii] = (Real)*t;
                  tdp[ii] = 1.0e20;
                  dm[ii] = 0.0;  //adddens*POW(*dx,3);

                  ii++;

                } else {
                  enzo::print("star_maker 9 called but not BigStarFormation \n");
                }

              }  // ENDIF create a new sink

            }  // ENDIF make sink particle

          }  // ENDFOR i
        }  // ENDFOR j
      }  // ENDFOR k

    }  // if (level == maxlevel)
  }  // if BigStarForm

  if (ii > 0)
    enzo::print("P({}): star_maker9[add]: {} new sink particles\n", *nproc, ii);

  if (ii >= *nmax) {
    enzo::print(stdout, "star_maker9: reached max new particle count");
    return FAIL;
  }

  delete[] sink_index;

  *np = ii;
  return SUCCESS;
}
