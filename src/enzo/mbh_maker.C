/***********************************************************************

  CREATES MBH PARTICLES

  written by: Ji-hoon Kim
  date:       April, 2010
  modified1:

  PURPOSE: Insert MBH particles at the location predetermined
           by external input file MBHInsertLocationFilename

  INPUTS:
    d     - density field
    u,v,w - velocity fields
    r     - refinement field (non-zero if zone is further refined)
    dt    - current timestep
    dx    - zone size (code units)
    t     - current time
    d1,x1,v1,t1 - factors to convert d,dx,v,t to physical units
    nx,ny,nz - dimensions of field arrays
    ibuff    - number of buffer zones at each end of grid
    level    - current level of refinement
    nmax     - particle array size specified by calling routine
    x/y/z start - starting position of grid origin

  OUTPUTS:
    np   - number of particles created
    xp,yp,zp - positions of created particles
    up,vp,wp - velocities of created particles
    mp       - mass of new particles
    tcp   - particle creation time (0 for dm particles)
    tdp   - particle dynamic time (not used here)

***********************************************************************/
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"

Eint mbh_maker(Eint *nx, Eint *ny, Eint *nz, Eint *size, Real *d, Real *u, Real *v, Real *w,
               Real *dt, Real *r, Real *dx, FLOAT *t, Real *d1, Real *x1, Real *v1, Real *t1,
               Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *level,
               Eint *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp,
               Real *tcp, Real *tdp, Eint *type, Eint *ctype) {
  Eint i, j, k, ii, index;
  FILE *fptr;
  double dummy_double[3];
  Real dummy_float[3];
  char line[MAX_LINE_LENGTH];

  /* Set new particle index to number of created star particles */

  ii = *np;

  /* Open the file and read in the MBH masses and locations */

  if ((fptr = fopen(MBHInsertLocationFilename, "r")) == NULL) {
    enzo::print(stderr, "mbh_maker: Error opening file {}\n", MBHInsertLocationFilename);
    return FAIL;

  } else {
    /* Now read the files line by line */

    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL)
      if (line[0] != '#') {
        /* order: MBH mass (in Ms), MBH position[3], MBH creation time (w.r.t. the current time) */

        if (enzo::scan_values(line, dummy_float[0], dummy_double[0], dummy_double[1],
                              dummy_double[2], dummy_float[1]) != 5) {
          enzo::print(stderr, "mbh_maker: File structure wrong in {}\n", MBHInsertLocationFilename);
          fclose(fptr);
          return FAIL;
        }

        /* Find the indices in the grid */

        i = (Real)((dummy_double[0] - *xstart) / (*dx));
        j = (Real)((dummy_double[1] - *ystart) / (*dx));
        k = (Real)((dummy_double[2] - *zstart) / (*dx));

        /* Only if the indices are all good-looking, and if this grid is at the 
	   finest level in the hierarchy, then insert the particles; otherwise,
	   this particle should be created in one of the other grids! */

        if ((i >= *ibuff) && (i < (*nx - *ibuff)) && (j >= *ibuff) && (j < (*ny - *ibuff)) &&
            (k >= *ibuff) && (k < (*nz - *ibuff))) {
          index = (k * (*ny) + j) * (*nx) + i;

          //	  fprintf(stdout, "mbh_maker: i, j, k, index, r[index] = %" ISYM ", %" ISYM ", %" ISYM ", %" ISYM ", %g\n",
          //		  i, j, k, index, r[index]);

          if (r[index] == 0.0) {
            // MBH mass and position
            mp[ii] = (Real)(dummy_float[0] * SolarMass /
                            ((double)(*d1) * pow((double)((*x1) * (*dx)), 3)));
            xp[ii] = dummy_double[0];
            yp[ii] = dummy_double[1];
            zp[ii] = dummy_double[2];

            // creation time is given w.r.t. the current time
            if (dummy_float[1] < 0.0) {
              enzo::print(stderr,
                          "mbh_maker: creation time should be given w.r.t the current time (only + "
                          "possible)\n");
              fclose(fptr);
              return FAIL;
            } else
              tcp[ii] = (Real)((*t) + dummy_float[1]);

            // MBH other attributes
            up[ii] = u[index];
            vp[ii] = v[index];
            wp[ii] = w[index];
            tdp[ii] = MBHMinDynamicalTime;

            // the particle type has to be negative because it is just created
            // only negative type Stars will be read at StarParticleFindAll->FindNewStarParticles
            type[ii] = (*ctype);

#ifdef SUBTRACT_MASS
            // take out the mass from the cell; if you then get a negative density,
            // probably your choice of the MBH position was horribly wrong!
            d[index] -= mp[ii];
            if (d[index] <= 0) {
              enzo::print(stderr,
                          "mbh_maker: check the MBH position; not dense enough for your MBH mass. "
                          "(mp[]={:g}, d[]={:g})\n",
                          mp[ii], d[index]);
              fclose(fptr);
              return FAIL;
            }
#endif

            enzo::print(stdout,
                        "mbh_maker: A MBH inserted at ({:f},{:f},{:f}) with v=({:f},{:f},{:f}), "
                        "m={:f} (d={:f}), tc={:f}, type={}\n",
                        xp[ii], yp[ii], zp[ii], up[ii], vp[ii], wp[ii], mp[ii], d[index], tcp[ii],
                        type[ii]);

            // increase the counter
            ii++;

          }  //ENDIF r[index] == 0.0

        }  //ENDIF indices correct

      }  //ENDIF line[0] != '#'

    fclose(fptr);

  }  //ENDIF fptr

  if ((ii - *np) > 0)
    enzo::print(stdout, "mbh_maker: {} new mbh particle(s)\n", ii - *np);

  if ((ii - *np) >= *nmax) {
    enzo::print(stdout, "mbh_maker: reached max new particle count");
    return FAIL;
  }

  *np = ii;
  return SUCCESS;
}
