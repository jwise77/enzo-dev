/***********************************************************************
/
/  GRID CLASS (HANDLE THE CREATION AND FEEDBACK OF STAR PARTICLES)
/
/  written by: Greg Bryan
/  date:       March, 1997
/  modified1:  April, 2009 by JHW to have multiple types of star 
/              particles
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <time.h>
#include <math.h>
#include <iostream>
#include <vector>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "star/StarFeedbackKernels.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "fortran.def"
#include "CosmologyParameters.h"

#include "phys_constants.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);
void mt_init(unsigned int seed);
std::uint64_t mt_random();

Real s49Lookup(Real m) {
  // Returns a broken power-law approximation to the ionizing luminosity emitted
  // by a main sequence star of mass m, normalized to 10^49 photon/s
  // See Parravano et al. 2003 ApJ 584 797 (doi:10.1086/345807)
  if (m < 5) {
    return 0;
  } else if (m < 7) {
    return (2.23e-15 * pow(m, 11.5));
  } else if (m < 12) {
    return (3.69e-13 * pow(m, 8.87));
  } else if (m < 20) {
    return (4.8e-12 * pow(m, 7.85));
  } else if (m < 30) {
    return (3.12e-8 * pow(m, 4.91));
  } else if (m < 40) {
    return (2.8e-5 * pow(m, 2.91));
  } else if (m < 60) {
    return (3.49e-4 * pow(m, 2.23));
  } else {
    return (2.39e-3 * pow(m, 1.76));
  }
}

#define NO_STAR1

#ifdef STAR1
extern "C" void FORTRAN_NAME(star_maker1)(Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm,
                                          Real *temp, Real *u, Real *v, Real *w, Real *cooltime,
                                          Real *dt, Real *r, Real *dx, FLOAT *t, Real *z,
                                          Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1,
                                          Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
                                          Eint *ibuff, hydro_method *imethod, Real *odthresh,
                                          Real *massff, Real *smthresh, Eint *level, Eint *np,
                                          FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
                                          Real *wp, Real *mp, Real *tdp, Real *tcp);
#endif /* STAR1 */

extern "C" void FORTRAN_NAME(star_maker2)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *h2, Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z,
    Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart,
    FLOAT *zstart, Eint *ibuff, Eint *imetal, hydro_method *imethod, Eint *tindsf, Real *mintdyn,
    Eint *veldivcrit, Eint *selfboundcrit, Eint *thermalcrit, Eint *usejeans, Eint *h2crit,
    Real *odthresh, Real *masseff, Real *smthresh, Real *tempthresh, Eint *level, Eint *np,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *imetalSNIa, Real *metalSNIa, Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker3mom)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *zfield1, Real *zfield2, Real *dx,
    FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *imetal, hydro_method *imethod,
    Real *mintdyn, Real *odthresh, Real *massff, Real *smthresh, Eint *level, Eint *np, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *imetalSNIa, Real *metalSNIa, Real *metalfSNIa, Real *exptime);

extern "C" void FORTRAN_NAME(star_maker3)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *zfield1, Real *zfield2, Real *dx,
    FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *imetal, hydro_method *imethod,
    Real *mintdyn, Real *odthresh, Real *massff, Real *smthresh, Eint *level, Eint *np, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *imetalSNIa, Real *metalSNIa, Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker4)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1,
    Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *imetal,
    hydro_method *imethod, Real *mintdyn, Real *odthresh, Real *smthresh, Eint *level, Eint *np,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *imetalSNIa, Real *metalSNIa, Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker7)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, Eint *procnum,
    Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
    Eint *ibuff, Eint *imetal, hydro_method *imethod, Real *mintdyn, Real *odthresh, Real *massff,
    Real *smthresh, Eint *level, Eint *np, Eint *npart, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
    Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, FLOAT *xpold, FLOAT *ypold,
    FLOAT *zpold, Eint *type, Eint *ctype, Eint *option, Eint *imetalSNIa, Real *metalSNIa,
    Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker5)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *coolrate, Real *u, Real *v,
    Real *w, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, Eint *procnum, Real *d1,
    Real *x1, Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
    Eint *ibuff, Eint *imetal, hydro_method *imethod, Real *mintdyn, Real *odthresh, Real *shdens,
    Real *smthresh, Eint *level, Eint *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, FLOAT *rr_left0, FLOAT *rr_left1,
    FLOAT *rr_left2, FLOAT *rr_right0, FLOAT *rr_right1, FLOAT *rr_right2, Eint *imetalSNIa,
    Real *metalSNIa, Real *metalfSNIa);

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
                 Eint *nstar);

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
                 Eint *nstar);

extern "C" void FORTRAN_NAME(star_maker_ssn)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1,
    Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff,
    Eint *imetal, hydro_method *imethod, Eint *tindsf, Real *odthresh, Eint *useodthresh,
    Real *massff, Real *smthresh, Eint *level, Eint *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
    Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Eint *imetalSNIa,
    Real *metalSNIa, Real *metalfSNIa, Eint *imetalSNII, Real *metalSNII, Real *metalfSNII,
    Real *mfcell);

extern "C" void FORTRAN_NAME(star_maker_h2reg)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1,
    Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff,
    Eint *imetal, hydro_method *imethod, Real *StarFormationEfficiency,
    Real *StarFormationNumberDensityThreshold, Real *StarFormationMinimumMass,
    Real *MinimumH2FractionForStarFormation, Eint *StochasticStarFormation, Eint *UseSobolevColumn,
    Real *SigmaOverR, Eint *AssumeColdWarmPressureBalance, Real *H2DissociationFlux_MW,
    Real *H2FloorInColdGas, Real *ColdGasTemperature, Eint *ran1_init, Eint *level, Eint *grid_id,
    Eint *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp,
    Real *tcp, Real *metalf);

/* adding distributed starmaker and feedback (from Norman+ 2014 and
   So+ 2014) */

extern "C" void FORTRAN_NAME(star_maker10)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *zfield1, Real *zfield2, Real *dx,
    FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *imetal, hydro_method *imethod,
    Real *mintdyn, Real *odthresh, Real *massff, Real *smthresh, Eint *level, Eint *np, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf);

#ifdef STAR1
extern "C" void FORTRAN_NAME(star_feedback1)(Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm,
                                             Real *temp, Real *u, Real *v, Real *w, Real *dt,
                                             Real *r, Real *dx, FLOAT *t, Real *z, Real *d1,
                                             Real *x1, Real *v1, Real *t1, Eint *nmax,
                                             FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
                                             Eint *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
                                             Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
                                             Real *te, Real *ge, Eint *idual);
#endif /* STAR1 */

extern "C" void FORTRAN_NAME(star_feedback2)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, Eint *distrad, Eint *diststep, Eint *distcells, Eint *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, Eint *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Eint *type, Real *justburn,
    Eint *crmodel, Real *crfeedback, Real *cr);

extern "C" void FORTRAN_NAME(star_feedback3mom)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *mu, Real *dm, Real *te, Real *ge, Real *u, Real *v,
    Real *w, Real *metal, Real *zfield1, Real *zfield2, Eint *idual, Eint *imetal,
    Eint *imulti_metals, hydro_method *imethod, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z,
    Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject, Real *yield, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp,
    Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Eint *type,
    Real *justburn, Real *kinf, Real *exptime);

extern "C" void FORTRAN_NAME(star_feedback3)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Real *zfield1, Real *zfield2, Eint *idual, Eint *imetal, Eint *imulti_metals,
    hydro_method *imethod, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1,
    Real *v1, Real *t1, Real *sn_param, Real *m_eject, Real *yield, Eint *distrad, Eint *diststep,
    Eint *distcells, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *type, Real *justburn, Eint *crmodel, Real *crfeedback, Real *cr);

extern "C" void FORTRAN_NAME(star_feedback5)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *yield, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp,
    Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Eint *type);

extern "C" void FORTRAN_NAME(star_feedback4)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *type);

extern "C" void FORTRAN_NAME(star_feedback_ssn)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *yield, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *level, FLOAT *xp, FLOAT *yp,
    FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf,
    Eint *type, Eint *explosionFlag, Real *smthresh, Eint *willExplode, Real *soonestExplosion,
    Real *mu, Real *te1, Real *metalIIfield, Real *metalIIfrac, Eint *imetalII, Real *s49_tot,
    Eint *maxlevel, Eint *distrad, Eint *diststep, Eint *distcells);

extern "C" void FORTRAN_NAME(star_feedback7)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *level,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *type, Real *justburn, Eint *ctype, Real *mbhradius);

/* adding distributed starmaker and feedback (from Norman+ 2014 and
   So+ 2014) */

extern "C" void FORTRAN_NAME(star_feedback10)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Real *zfield1, Real *zfield2, Eint *idual, Eint *imetal, Eint *imulti_metals,
    hydro_method *imethod, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1,
    Real *v1, Real *t1, Real *sn_param, Real *m_eject, Real *yield, Eint *distrad, Eint *diststep,
    Eint *distcells, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *type, Real *justburn);

extern "C" void FORTRAN_NAME(star_feedback_pn_snia)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, Eint *distrad, Eint *diststep, Eint *distcells, Eint *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, Eint *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Eint *type, Real *justburn, Eint *iPN,
    Eint *imetalSNIa, Real *metalSNIa);

extern "C" void FORTRAN_NAME(pop3_maker)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *h2d, Real *h2diss, Real *kph, Real *temp,
    Real *u, Real *v, Real *w, Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t,
    Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *imetal, hydro_method *imethod, Real *h2crit,
    Real *metalcrit, Real *odthresh, Real *starmass, Eint *level, Eint *np, FLOAT *xp, FLOAT *yp,
    FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf,
    Eint *type, Eint *ctype, Real *justburn, Eint *iradtrans);

extern "C" void PFORTRAN_NAME(pop3_color_maker)(
    Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *u, Real *v, Real *w, Real *dt, Real *r,
    Real *dx, FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, hydro_method *imethod, Real *odthresh,
    Eint *level, Eint *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp,
    Real *tcp, Eint *type, Eint *ctype);

extern "C" void FORTRAN_NAME(cluster_maker)(
    Eint *nx, Eint *ny, Eint *nz, Real *formleft, Real *formright, Real *d, Real *dm, Real *temp,
    Real *u, Real *v, Real *w, Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t,
    Real *z, Eint *procnum, Real *d1, Real *x1, Real *v1, Real *t1, Eint *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *imetal, hydro_method *imethod, Eint *imulti,
    Real *efficiency, Real *metalcrit, Real *odthresh, Real *lifetime, Eint *level, Eint *np,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, Eint *type, Eint *ctype, Real *justburn, Eint *iradtrans, Eint *imetalSNIa,
    Real *metalSNIa, Real *metalfSNIa);

Eint sink_maker(Eint *nx, Eint *ny, Eint *nz, Eint *size, Real *d, Real *u, Real *v, Real *w,
                Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Eint *procnum, Real *d1, Real *x1,
                Real *v1, Real *t1, Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
                Eint *ibuff, Eint *imethod, Real *massthresh, Eint *level, Eint *np, FLOAT *xp,
                FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp,
                Eint *type, Eint *npold, FLOAT *xpold, FLOAT *ypold, FLOAT *zpold, Real *upold,
                Real *vpold, Real *wpold, Real *mpold, Real *tcpold, Real *tdpold, Eint *typeold,
                Eint *ctype, Real *jlrefine, Real *temp, Real *JRCT);

Eint mbh_maker(Eint *nx, Eint *ny, Eint *nz, Eint *size, Real *d, Real *u, Real *v, Real *w,
               Real *dt, Real *r, Real *dx, FLOAT *t, Real *d1, Real *x1, Real *v1, Real *t1,
               Eint *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, Eint *ibuff, Eint *level,
               Eint *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp,
               Real *tcp, Real *tdp, Eint *type, Eint *ctype);

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dststart3);

// declaring Geoffrey's Emissivity field prototype
#ifdef EMISSIVITY
Eint CalcEmiss(Eint *nx, Eint *ny, Eint *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u,
               Real *v, Real *w, Real *metal, Eint *idual, Eint *imetal, hydro_method *imethod,
               Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1,
               Real *t1, Real *sn_param, Real *m_eject, Real *yield, Eint *nmax, FLOAT *xstart,
               FLOAT *ystart, FLOAT *zstart, Eint *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
               Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Real *justburn,
               Real *EmissivityArray, Real dtLevelAbove);
#endif

Eint grid::StarParticleHandler(HierarchyEntry *SubgridPointer, Eint level, Real dtLevelAbove,
                               Real TopGridTimeStep) {
  if (!StarParticleCreation && !StarParticleFeedback)
    return SUCCESS;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  /* GPU-resident hybrid fast path for standard NORMAL_STAR creation/feedback:
     filters candidate cells and counts active feedback stars directly on GPU
     (4-byte D2H each, zero SubgridField allocation), and executes conserved
     star_feedback2 directly on device when no new stars form. */
  bool gpu_normal_star_only =
      enzo::target::gpu_active() && (GridRank == 3) &&
      (StarParticleCreation == (1 << NORMAL_STAR)) &&
      (StarParticleFeedback == 0 || StarParticleFeedback == (1 << NORMAL_STAR)) &&
      (StarMakerTypeIaSNe == 0) && (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    gpu_normal_star_only = false;
#endif
  if (gpu_normal_star_only) {
    LCAPERF_START("grid_StarParticleHandler");
    Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    Eint B1Num = 0, B2Num = 0, B3Num = 0;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }
    Eint SNColourNum = -1, MetalNum = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
         Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
    if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                   Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifyColourFields.\n");
    }

    std::int32_t cand_count = 0;
    if (this->MakeStars || !StarFormationOncePerRootGridTimeStep) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      std::vector<enzo::star::SubgridBox> sub_boxes;
      for (HierarchyEntry *Subgrid = SubgridPointer; Subgrid;
           Subgrid = Subgrid->NextGridThisLevel) {
        grid *sg = Subgrid->GridData;
        if (sg == NULL)
          continue;
        bool overlap = true;
        Eint ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
        for (Eint d = 0; d < 3; d++) {
          if (sg->GridRightEdge[d] <= GridLeftEdge[d] || sg->GridLeftEdge[d] >= GridRightEdge[d]) {
            overlap = false;
            break;
          }
          ss[d] = enzo::nint((sg->GridLeftEdge[d] - GridLeftEdge[d]) / CellWidth[d][0]) +
                  GridStartIndex[d];
          se[d] = enzo::nint((sg->GridRightEdge[d] - GridLeftEdge[d]) / CellWidth[d][0]) +
                  GridStartIndex[d] - 1;
          ss[d] = enzo::max(ss[d], GridStartIndex[d]);
          se[d] = enzo::min(se[d], GridEndIndex[d]);
          if (ss[d] > se[d]) {
            overlap = false;
            break;
          }
        }
        if (overlap) {
          sub_boxes.push_back({static_cast<std::int32_t>(ss[0]), static_cast<std::int32_t>(se[0]),
                               static_cast<std::int32_t>(ss[1]), static_cast<std::int32_t>(se[1]),
                               static_cast<std::int32_t>(ss[2]), static_cast<std::int32_t>(se[2])});
        }
      }

      enzo::star::StarCandidateFilterParams fprm;
      fprm.dim0 = static_cast<std::int32_t>(GridDimension[0]);
      fprm.dim1 = static_cast<std::int32_t>(GridDimension[1]);
      fprm.dim2 = static_cast<std::int32_t>(GridDimension[2]);
      fprm.gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
      fprm.ge0 = static_cast<std::int32_t>(GridEndIndex[0]);
      fprm.gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
      fprm.ge1 = static_cast<std::int32_t>(GridEndIndex[1]);
      fprm.gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
      fprm.ge2 = static_cast<std::int32_t>(GridEndIndex[2]);
      fprm.f_dens = static_cast<std::int16_t>(DensNum);
      fprm.f_te = static_cast<std::int16_t>(TENum);
      fprm.f_ge = static_cast<std::int16_t>(GENum);
      fprm.f_vx = static_cast<std::int16_t>(Vel1Num);
      fprm.f_vy = static_cast<std::int16_t>(Vel2Num);
      fprm.f_vz = static_cast<std::int16_t>(Vel3Num);
      if (UseMHD) {
        fprm.f_bx = static_cast<std::int16_t>(B1Num);
        fprm.f_by = static_cast<std::int16_t>(B2Num);
        fprm.f_bz = static_cast<std::int16_t>(B3Num);
      }
      fprm.check_div = 1;
      fprm.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      fprm.dual_energy = DualEnergyFormalism ? 1 : 0;
      fprm.use_mhd = UseMHD ? 1 : 0;
      fprm.rho_thresh = StarMakerOverDensityThreshold;
      std::vector<enzo::star::StarCandidateCell> cands;
      cand_count = enzo::star::FilterStarCandidatesDevice(
          this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), fprm, sub_boxes, cands, true);
    }

    if (cand_count == 0) {
      if (StarFormationOncePerRootGridTimeStep)
        this->MakeStars = 0;

      std::int32_t active_fb = 0;
      if (STARFEED_METHOD(NORMAL_STAR) && NumberOfParticles > 0 &&
          NumberOfParticleAttributes >= 2) {
        this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        active_fb = enzo::star::CountActiveNormalStarsDevice(
            this->GetDeviceParticleMass(), this->GetDeviceParticleType(),
            this->GetDeviceParticleAttribute(0), this->GetDeviceParticleAttribute(1),
            static_cast<std::int32_t>(NumberOfParticles), Time, PARTICLE_TYPE_STAR, true);
      }

      if (active_fb == 0) {
        LCAPERF_STOP("grid_StarParticleHandler");
        return SUCCESS;
      }

      // Execute star_feedback2 natively on GPU when single/no metal field (0 B baryon/particle D2H)
      const bool dual_metal = (MetalNum != -1 && SNColourNum != -1);
      if (!dual_metal) {
        Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
             VelocityUnits = 1;
        if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                     Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        this->RequireOnDevice(enzo::target::kBaryons | enzo::target::kParticles,
                              enzo::target::AccessMode::kReadWrite);
        enzo::star::NormalStarFeedbackParams fb_prm;
        fb_prm.dim0 = static_cast<std::int32_t>(GridDimension[0]);
        fb_prm.dim1 = static_cast<std::int32_t>(GridDimension[1]);
        fb_prm.dim2 = static_cast<std::int32_t>(GridDimension[2]);
        fb_prm.gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
        fb_prm.ge0 = static_cast<std::int32_t>(GridEndIndex[0]);
        fb_prm.gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
        fb_prm.ge1 = static_cast<std::int32_t>(GridEndIndex[1]);
        fb_prm.gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
        fb_prm.ge2 = static_cast<std::int32_t>(GridEndIndex[2]);
        fb_prm.ghost_zones = static_cast<std::int32_t>(NumberOfGhostZones);
        fb_prm.xstart = CellLeftEdge[0][0];
        fb_prm.ystart = CellLeftEdge[1][0];
        fb_prm.zstart = CellLeftEdge[2][0];
        fb_prm.dx = CellWidth[0][0];
        fb_prm.time = Time;
        fb_prm.dt = dtFixed;
        fb_prm.velocity_units = VelocityUnits;
        fb_prm.sn_param = StarEnergyToThermalFeedback;
        fb_prm.m_eject = StarMassEjectionFraction;
        fb_prm.yield = StarMetalYield;
        fb_prm.cr_feedback = CRFeedback;
        fb_prm.distrad = static_cast<std::int32_t>(StarFeedbackDistRadius);
        fb_prm.diststep = static_cast<std::int32_t>(StarFeedbackDistCellStep);
        fb_prm.distcells = static_cast<std::int32_t>(StarFeedbackDistTotalCells);
        fb_prm.dual_energy = static_cast<std::int32_t>(DualEnergyFormalism);
        fb_prm.hydro_method = static_cast<std::int32_t>(HydroMethod);
        fb_prm.use_mhd = UseMHD ? 1 : 0;
        const Eint active_metal = (MetalNum != -1) ? MetalNum : SNColourNum;
        fb_prm.imetal = (active_metal != -1) ? 1 : 0;
        fb_prm.crmodel = static_cast<std::int32_t>(CRModel);
        fb_prm.star_type = PARTICLE_TYPE_STAR;
        fb_prm.f_dens = static_cast<std::int16_t>(DensNum);
        fb_prm.f_te = static_cast<std::int16_t>(TENum);
        fb_prm.f_ge = static_cast<std::int16_t>(GENum);
        fb_prm.f_vx = static_cast<std::int16_t>(Vel1Num);
        fb_prm.f_vy = static_cast<std::int16_t>(Vel2Num);
        fb_prm.f_vz = static_cast<std::int16_t>(Vel3Num);
        if (UseMHD) {
          fb_prm.f_bx = static_cast<std::int16_t>(B1Num);
          fb_prm.f_by = static_cast<std::int16_t>(B2Num);
          fb_prm.f_bz = static_cast<std::int16_t>(B3Num);
        }
        fb_prm.f_metal = static_cast<std::int16_t>(active_metal);
        if (CRModel) {
          const Eint crn = FindField(CRDensity, FieldType, NumberOfBaryonFields);
          fb_prm.f_cr = static_cast<std::int16_t>(crn);
        }
        std::int32_t nsc = 0;
        for (Eint f = 0; f < NumberOfBaryonFields && nsc < 20; f++) {
          if (f == active_metal)
            continue;
          if ((FieldType[f] >= ElectronDensity && FieldType[f] <= ExtraType1) ||
              FieldType[f] == MetalSNIaDensity || FieldType[f] == MetalSNIIDensity) {
            fb_prm.scale_fields[nsc++] = static_cast<std::int16_t>(f);
          }
        }
        fb_prm.n_scale_fields = nsc;

        const Real *d_pattr2 =
            (NumberOfParticleAttributes >= 3) ? this->GetDeviceParticleAttribute(2) : nullptr;
        enzo::star::RunNormalStarFeedbackDevice(
            this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(),
            this->GetDeviceParticlePosition(0), this->GetDeviceParticlePosition(1),
            this->GetDeviceParticlePosition(2), this->GetDeviceParticleVelocity(0),
            this->GetDeviceParticleVelocity(1), this->GetDeviceParticleVelocity(2),
            this->GetDeviceParticleMass(), this->GetDeviceParticleType(),
            this->GetDeviceParticleAttribute(0), this->GetDeviceParticleAttribute(1), d_pattr2,
            static_cast<std::int32_t>(NumberOfParticles), fb_prm, true);

        LCAPERF_STOP("grid_StarParticleHandler");
        return SUCCESS;
      }
    }
    LCAPERF_STOP("grid_StarParticleHandler");
  }

  /* GPU-resident fast pre-filter for POP3_STAR / STAR_CLUSTER creation:
     neither POP3_STAR nor STAR_CLUSTER executes feedback inside
     Grid_StarParticleHandler, and both pop3_maker and cluster_maker require
     an unrefined cell with dens >= OverDensityThreshold and div(v) < 0.
     When 0 candidate cells exist (99.9%+ of grids), return immediately with
     0 B kBaryons / kParticles D2H. */
  const Eint pop3_cluster_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  bool gpu_pop3_cluster_only =
      enzo::target::gpu_active() && (GridRank == 3) && (StarParticleCreation != 0) &&
      ((StarParticleCreation & ~pop3_cluster_mask) == 0) &&
      ((StarParticleFeedback & ~pop3_cluster_mask) == 0) && (StarMakerTypeIaSNe == 0) &&
      (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    gpu_pop3_cluster_only = false;
#endif
  if (gpu_pop3_cluster_only) {
    LCAPERF_START("grid_StarParticleHandler");
    if (StarParticleCreation == (1 << STAR_CLUSTER)) {
      for (Eint d = 0; d < MAX_DIMENSION; d++) {
        if (StarClusterRegionLeftEdge[d] >= GridRightEdge[d] ||
            StarClusterRegionRightEdge[d] <= GridLeftEdge[d]) {
          LCAPERF_STOP("grid_StarParticleHandler");
          return SUCCESS;
        }
      }
    }

    std::int32_t cand_count = 0;
    if (this->MakeStars || !StarFormationOncePerRootGridTimeStep) {
      Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
      Eint B1Num = 0, B2Num = 0, B3Num = 0;
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }

      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   Time) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }
      Real OverDensityThreshold;
      if (PopIIIOverDensityThreshold < 0) {
        OverDensityThreshold = -PopIIIOverDensityThreshold * mh / DensityUnits;
        if (OverDensityThreshold < 1)
          OverDensityThreshold = huge_number;
      } else {
        OverDensityThreshold = PopIIIOverDensityThreshold;
      }

      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      std::vector<enzo::star::SubgridBox> sub_boxes;
      for (HierarchyEntry *Subgrid = SubgridPointer; Subgrid;
           Subgrid = Subgrid->NextGridThisLevel) {
        grid *sg = Subgrid->GridData;
        if (sg == NULL)
          continue;
        bool overlap = true;
        Eint ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
        for (Eint d = 0; d < 3; d++) {
          if (sg->GridRightEdge[d] <= GridLeftEdge[d] || sg->GridLeftEdge[d] >= GridRightEdge[d]) {
            overlap = false;
            break;
          }
          ss[d] = enzo::nint((sg->GridLeftEdge[d] - GridLeftEdge[d]) / CellWidth[d][0]) +
                  GridStartIndex[d];
          se[d] = enzo::nint((sg->GridRightEdge[d] - GridLeftEdge[d]) / CellWidth[d][0]) +
                  GridStartIndex[d] - 1;
          ss[d] = enzo::max(ss[d], GridStartIndex[d]);
          se[d] = enzo::min(se[d], GridEndIndex[d]);
          if (ss[d] > se[d]) {
            overlap = false;
            break;
          }
        }
        if (overlap) {
          sub_boxes.push_back({static_cast<std::int32_t>(ss[0]), static_cast<std::int32_t>(se[0]),
                               static_cast<std::int32_t>(ss[1]), static_cast<std::int32_t>(se[1]),
                               static_cast<std::int32_t>(ss[2]), static_cast<std::int32_t>(se[2])});
        }
      }

      enzo::star::StarCandidateFilterParams fprm;
      fprm.dim0 = static_cast<std::int32_t>(GridDimension[0]);
      fprm.dim1 = static_cast<std::int32_t>(GridDimension[1]);
      fprm.dim2 = static_cast<std::int32_t>(GridDimension[2]);
      fprm.gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
      fprm.ge0 = static_cast<std::int32_t>(GridEndIndex[0]);
      fprm.gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
      fprm.ge1 = static_cast<std::int32_t>(GridEndIndex[1]);
      fprm.gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
      fprm.ge2 = static_cast<std::int32_t>(GridEndIndex[2]);
      fprm.f_dens = static_cast<std::int16_t>(DensNum);
      fprm.f_te = static_cast<std::int16_t>(TENum);
      fprm.f_ge = static_cast<std::int16_t>(GENum);
      fprm.f_vx = static_cast<std::int16_t>(Vel1Num);
      fprm.f_vy = static_cast<std::int16_t>(Vel2Num);
      fprm.f_vz = static_cast<std::int16_t>(Vel3Num);
      fprm.check_div = 1;
      fprm.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      fprm.dual_energy = DualEnergyFormalism ? 1 : 0;
      fprm.use_mhd = UseMHD ? 1 : 0;
      fprm.rho_thresh = OverDensityThreshold;
      std::vector<enzo::star::StarCandidateCell> cands;
      cand_count = enzo::star::FilterStarCandidatesDevice(
          this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), fprm, sub_boxes, cands, true);
    }

    if (cand_count == 0) {
      if (StarFormationOncePerRootGridTimeStep)
        this->MakeStars = 0;
      LCAPERF_STOP("grid_StarParticleHandler");
      return SUCCESS;
    }
    LCAPERF_STOP("grid_StarParticleHandler");
  }

  /* First, set under_subgrid field */
  HierarchyEntry *Subgrid;
  this->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
  for (Subgrid = SubgridPointer; Subgrid; Subgrid = Subgrid->NextGridThisLevel)
    this->ZeroSolutionUnderSubgrid(Subgrid->GridData, ZERO_UNDER_SUBGRID_FIELD);

  /* initialize */

  Eint dim, i, j, k, index, size, field, GhostZones = NumberOfGhostZones;
  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint CRNum = 0;

  /* Find Multi-species fields. */
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (STARMAKE_METHOD(H2REG_STAR))
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  /* If only star cluster formation, check now if we're restricting
     formation in a region. */

  if (StarParticleCreation == (1 << STAR_CLUSTER))
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      if (StarClusterRegionLeftEdge[dim] >= GridRightEdge[dim] ||
          StarClusterRegionRightEdge[dim] <= GridLeftEdge[dim])
        return SUCCESS;

  LCAPERF_START("grid_StarParticleHandler");
  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                      enzo::target::AccessMode::kReadWrite);

  /* Compute size (in floats) of the current grid. */

  size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find fields: density, total energy, velocity1-3. */

  this->DebugCheck("StarParticleHandler");
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  if (CRModel)
    if ((CRNum = FindField(CRDensity, FieldType, NumberOfBaryonFields)) < 0)
      ENZO_FAIL("Cannot Find Cosmic Rays");

  /* If using MHD, subtract magnetic energy from total energy because 
     density may be modified in star_maker8. */

  Real *Bfieldx = NULL, *Bfieldy = NULL, *Bfieldz = NULL;
  if (HydroMethod == MHD_RK) {
    Bfieldx = BaryonField[B1Num];
    Bfieldy = BaryonField[B2Num];
    Bfieldz = BaryonField[B3Num];
    for (Eint n = 0; n < size; n++) {
      Real den = BaryonField[DensNum][n];
      Real Bx = BaryonField[B1Num][n];
      Real By = BaryonField[B2Num][n];
      Real Bz = BaryonField[B3Num][n];
      Real B2 = Bx * Bx + By * By + Bz * Bz;
      BaryonField[TENum][n] -= 0.5 * B2 / den;
    }
  }

  if (MultiSpecies > 1) {
    H2INum = FindField(H2IDensity, FieldType, NumberOfBaryonFields);
    H2IINum = FindField(H2IIDensity, FieldType, NumberOfBaryonFields);
  } else {
    // set to total density so passing BaryonField[H2INum] to maker 2 is ok
    H2INum = DensNum;
    H2IINum = DensNum;
  }

  /* Find metallicity field and set flag. */

  Eint SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
      MetalIINum;

  if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  /* Set variables to type defines to pass to FORTRAN routines */

  Eint NormalStarType = PARTICLE_TYPE_STAR;
  Eint SinkParticleType = PARTICLE_TYPE_MUST_REFINE;
  Eint SingleStarType = PARTICLE_TYPE_SINGLE_STAR;
  Eint StarClusterType = PARTICLE_TYPE_CLUSTER;
  Eint MBHParticleType = PARTICLE_TYPE_MBH;
  Eint ColorStar = PARTICLE_TYPE_COLOR_STAR;
  Eint SimpleSource = PARTICLE_TYPE_SIMPLE_SOURCE;

  /* Compute the redshift. */

  Real zred;
  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(Time, &a, &dadt);
  zred = 1.0 * (1.0 + InitialRedshift) / a - 1.0;

  /* Fast path for standard Cen & Ostriker creation/feedback: skip expensive
     temperature, cooling time, dark-matter copy, and temporary particle grid
     allocations when no unrefined cell meets the overdensity threshold. */
  bool run_creation = (StarParticleCreation > 0);
  bool need_temp_and_dm = true;
  bool normal_star_only =
      (StarParticleCreation == (1 << NORMAL_STAR)) &&
      (StarParticleFeedback == 0 || StarParticleFeedback == (1 << NORMAL_STAR)) &&
      (StarMakerTypeIaSNe == 0) && (StarMakerPlanetaryNebulae == 0) && (HydroMethod != MHD_RK);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    normal_star_only = false;
#endif
  if (normal_star_only) {
    bool has_candidate_cell = false;
    if (this->MakeStars || !StarFormationOncePerRootGridTimeStep) {
      const Real *dens = BaryonField[DensNum];
      const Real *refine_flag = BaryonField[NumberOfBaryonFields];
      for (k = GridStartIndex[2]; k <= GridEndIndex[2] && !has_candidate_cell; k++) {
        for (j = GridStartIndex[1]; j <= GridEndIndex[1] && !has_candidate_cell; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
            if (refine_flag[index] == 0.0 && dens[index] >= StarMakerOverDensityThreshold) {
              has_candidate_cell = true;
              break;
            }
          }
        }
      }
    }
    if (!has_candidate_cell) {
      run_creation = false;
      need_temp_and_dm = false;
      if (StarFormationOncePerRootGridTimeStep)
        this->MakeStars = 0;

      bool has_active_feedback_star = false;
      if (STARFEED_METHOD(NORMAL_STAR) && NumberOfParticles > 0) {
        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
        if (inner_nt > 1 && NumberOfParticles >= 2048) {
          Eint active_cnt = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(inner_nt) schedule(static) reduction(+ : active_cnt)
#endif
          for (Eint pidx = 0; pidx < NumberOfParticles; pidx++) {
            if (ParticleType[pidx] == PARTICLE_TYPE_STAR && ParticleMass[pidx] > 0.0 &&
                ParticleAttribute[0][pidx] > 0.0 &&
                (Time - ParticleAttribute[0][pidx]) <= 12.0 * ParticleAttribute[1][pidx]) {
              active_cnt++;
            }
          }
          has_active_feedback_star = (active_cnt > 0);
        } else {
          for (i = 0; i < NumberOfParticles; i++) {
            if (ParticleType[i] == PARTICLE_TYPE_STAR && ParticleMass[i] > 0.0 &&
                ParticleAttribute[0][i] > 0.0 &&
                (Time - ParticleAttribute[0][i]) <= 12.0 * ParticleAttribute[1][i]) {
              has_active_feedback_star = true;
              break;
            }
          }
        }
      }
      if (!has_active_feedback_star) {
        this->FreeBaryonFieldSlot(NumberOfBaryonFields);
        LCAPERF_STOP("grid_StarParticleHandler");
        return SUCCESS;
      }
    }
  }

  /* Compute the temperature field. */

  thread_local std::vector<Real> sph_temp_buf;
  thread_local std::vector<Real> sph_dm_buf;
  Real *temperature = NULL;
  if (need_temp_and_dm) {
    if (sph_temp_buf.size() < static_cast<std::size_t>(size)) {
      sph_temp_buf.resize(static_cast<std::size_t>(size));
    }
    temperature = sph_temp_buf.data();
    this->ComputeTemperatureField(temperature);
  }

  /* Get the dark matter field in a usable size for star_maker
     (if level > MaximumGravityRefinementLevel then the dark matter
      field is not valid, so just make it zero - by this time, the
      evolution will be dominated by baryonic matter anyway). */

  Real *dmfield = NULL;
  if (need_temp_and_dm) {
    if (sph_dm_buf.size() < static_cast<std::size_t>(size)) {
      sph_dm_buf.resize(static_cast<std::size_t>(size));
    }
    dmfield = sph_dm_buf.data();
    Eint StartIndex[MAX_DIMENSION], Zero[] = {0, 0, 0};
    if (level <= MaximumGravityRefinementLevel && GravitatingMassFieldParticles != NULL) {
      for (dim = 0; dim < MAX_DIMENSION; dim++)
        StartIndex[dim] =
            enzo::nint((CellLeftEdge[dim][0] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                       GravitatingMassFieldParticlesCellSize);
      FORTRAN_NAME(copy3d)(
          GravitatingMassFieldParticles, dmfield, GravitatingMassFieldParticlesDimension,
          GravitatingMassFieldParticlesDimension + 1, GravitatingMassFieldParticlesDimension + 2,
          GridDimension, GridDimension + 1, GridDimension + 2, Zero, Zero + 1, Zero + 2, StartIndex,
          StartIndex + 1, StartIndex + 2);
    } else
      for (i = 0; i < size; i++)
        dmfield[i] = 0;
  }

  /* Convert the species densities into fractional densities (i.e. divide
     by total baryonic density).  At the end we will multiply by the new
     density so that species fractions are maintained. */

  for (field = 0; field < NumberOfBaryonFields; field++)
    if ((FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) ||
        FieldType[field] == MetalSNIaDensity || FieldType[field] == MetalSNIIDensity)
#ifdef EMISSIVITY
  /* 
         it used to be set to  FieldType[field] < GravPotential if Geoffrey's Emissivity0
         baryons field is used, but no longer needed since it is set to <=ExtraType1
         so the values will scale inside StarParticleHandler 
      */
#endif
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
            BaryonField[field][index] /= BaryonField[DensNum][index];
        }

  /* If creating primordial stars, make a total H2 density field */

  Real *h2field = NULL;
  Eint kdissH2INum = 0, kphHINum = 0;
  if (STARMAKE_METHOD(POP3_STAR)) {
    h2field = new Real[size];
    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
          h2field[index] = BaryonField[H2INum][index] + BaryonField[H2IINum][index];
      }

    // get H2 photo-dissociation and HI-ionizing fields
    kphHINum = FindField(kphHI, FieldType, NumberOfBaryonFields);
    kdissH2INum = FindField(kdissH2I, FieldType, NumberOfBaryonFields);
  }

  /* If both metal fields exist, make a total metal field */

  Real *MetalPointer = NULL;
  Real *TotalMetals = NULL;
  Eint MetallicityField;

  MetallicityField = (MetalNum != -1 || SNColourNum != -1);

  if (MetalNum != -1 && SNColourNum != -1) {
    TotalMetals = new Real[size];
    for (i = 0; i < size; i++)
      TotalMetals[i] = BaryonField[MetalNum][i] + BaryonField[SNColourNum][i];
    MetalPointer = TotalMetals;
  }  // ENDIF both metal types
  else {
    if (MetalNum != -1)
      MetalPointer = BaryonField[MetalNum];
    else if (SNColourNum != -1)
      MetalPointer = BaryonField[SNColourNum];
  }  // ENDELSE both metal types

  //printf("Star type \n");
  /* Set the units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  /* If we're using physical units for the overdensity threshold and
     it is more than 10 times the cosmic mean, convert it from /cm3 to
     overdensity.  Currently only for Pop II (radiating clusters)/III
     star particles.  */

  Real OverDensityThreshold;
  if (PopIIIOverDensityThreshold < 0) {
    OverDensityThreshold = -PopIIIOverDensityThreshold * mh / DensityUnits;
    if (OverDensityThreshold < 1)
      OverDensityThreshold = huge_number;
  } else
    OverDensityThreshold = PopIIIOverDensityThreshold;

  Real CellWidthTemp = Real(CellWidth[0][0]);
  Real PopIIIMass = (PopIIIInitialMassFunction == TRUE) ? PopIIILowerMassCutoff : PopIIIStarMass;
  Real justburn = 0.0;

  /* ------------------------------------------------------------------- */
  /* 1) StarParticle creation. */

  //  if (StarParticleCreation > 0 && level == MaximumRefinementLevel) {
  if (run_creation) {
    /* Generate a fake grid to keep the particles in. */

    grid *tg = new grid;
    tg->GridRank = GridRank;
    tg->ProcessorNumber = ProcessorNumber;

    /* Allocate space for new particles. */

    Eint MaximumNumberOfNewParticles = Eint(0.25 * Real(size)) + 5;
    tg->AllocateNewParticles(MaximumNumberOfNewParticles);

    /* Compute the cooling time (reusing thread-local scratch). */

    thread_local std::vector<Real> sph_cooltime_buf;
    if (sph_cooltime_buf.size() < static_cast<std::size_t>(size))
      sph_cooltime_buf.resize(static_cast<std::size_t>(size));
    Real *cooling_time = sph_cooltime_buf.data();
    this->ComputeCoolingTime(cooling_time);

    /* Call FORTRAN routine to do the actual work. */

    Eint NumberOfNewParticlesSoFar = 0;
    Eint NumberOfNewParticles = 0;

#ifdef STAR1
    //    if (StarParticleCreation == 1) {
    if (0) {
      FORTRAN_NAME(star_maker1)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred,
          &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
          &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
          &GhostZones, &HydroMethod, &StarMakerOverDensityThreshold, &StarMakerMassEfficiency,
          &StarMakerMinimumMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0]);
    }
#endif /* STAR1 */

    if (STARMAKE_METHOD(NORMAL_STAR) &&
        (this->MakeStars || !StarFormationOncePerRootGridTimeStep)) {
      //---- MODIFIED CEN OSTRIKER FOLLOWING HOPKINS ET AL 2013 ("STANDARD VERSION")

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      /* If StarFormationOncePerRootGridTimeStep, use the root grid
         timestep for the star particle creation. Stars are only
         created once per root level time step. */
      Real TimeStep;
      if (StarFormationOncePerRootGridTimeStep)
        TimeStep = TopGridTimeStep;
      else
        TimeStep = dtFixed;

      FORTRAN_NAME(star_maker2)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          BaryonField[H2INum], cooling_time, &TimeStep, BaryonField[NumberOfBaryonFields],
          MetalPointer, &CellWidthTemp, &Time, &zred, &MyProcessorNumber, &DensityUnits,
          &LengthUnits, &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles, CellLeftEdge[0],
          CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField, &HydroMethod,
          &StarMakerTimeIndependentFormation, &StarMakerMinimumDynamicalTime, &StarMakerVelDivCrit,
          &StarMakerSelfBoundCrit, &StarMakerThermalCrit, &StarMakerUseJeansMass, &StarMakerH2Crit,
          &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass,
          &StarMakerTemperatureThreshold, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
          &StarMakerTypeIaSNe, BaryonField[MetalIaNum], tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;

      /* If StarFormationOncePerRootGridTimeStep, reset
	      this::MakeStars to 0, to prevent further star formation until
	      next top level time step has been taken. */
      if (StarFormationOncePerRootGridTimeStep)
        this->MakeStars = 0;
    }

    if (STARMAKE_METHOD(MOM_STAR)) {
      //---- UNIGRID ALGORITHM (NO JEANS MASS)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(star_maker3mom)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], BaryonField[MetalNum],
          BaryonField[MetalNum + 1], BaryonField[MetalNum + 2], &CellWidthTemp, &Time, &zred,
          &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
          &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
          &GhostZones, &MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
          &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass, &level,
          &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
          tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
          tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
          tg->ParticleAttribute[0], tg->ParticleAttribute[2], &StarMakerTypeIaSNe,
          BaryonField[MetalIaNum], tg->ParticleAttribute[3], &StarMakerExplosionDelayTime);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    if (STARMAKE_METHOD(UNIGRID_STAR)) {
      //---- UNIGRID ALGORITHM (NO JEANS MASS)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(star_maker3)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], BaryonField[MetalNum],
          BaryonField[MetalNum + 1], BaryonField[MetalNum + 2], &CellWidthTemp, &Time, &zred,
          &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
          &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
          &GhostZones, &MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
          &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass, &level,
          &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
          tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
          tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
          tg->ParticleAttribute[0], tg->ParticleAttribute[2], &StarMakerTypeIaSNe,
          BaryonField[MetalIaNum], tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    if (STARMAKE_METHOD(KRAVTSOV_STAR)) {
      //---- KRAVTSOV SF ALGORITHM

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(star_maker4)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], &dtFixed,
          BaryonField[NumberOfBaryonFields], MetalPointer, &CellWidthTemp, &Time, &zred,
          &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles,
          CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField,
          &HydroMethod, &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold,
          &StarMakerMinimumMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
          &StarMakerTypeIaSNe, BaryonField[MetalIaNum], tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    if (STARMAKE_METHOD(POP3_STAR)) {
      //---- POPULATION III (SINGLE STAR)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(pop3_maker)
      (GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield, h2field,
       BaryonField[kdissH2INum], BaryonField[kphHINum], temperature, BaryonField[Vel1Num],
       BaryonField[Vel2Num], BaryonField[Vel3Num], cooling_time, &dtFixed,
       BaryonField[NumberOfBaryonFields], MetalPointer, &CellWidthTemp, &Time, &zred,
       &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
       &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones,
       &MetallicityField, &HydroMethod, &PopIIIH2CriticalFraction, &PopIIIMetalCriticalFraction,
       &OverDensityThreshold, &PopIIIMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
       tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
       tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
       tg->ParticleAttribute[0], tg->ParticleAttribute[2], tg->ParticleType, &SingleStarType,
       &justburn, &RadiativeTransfer);
    }

    if (STARMAKE_METHOD(COLORED_POP3_STAR)) {
      //---- POPULATION III (SINGLE STAR)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      PFORTRAN_NAME(pop3_color_maker)
      (GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
       BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], &dtFixed,
       BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &MyProcessorNumber,
       &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles,
       CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &HydroMethod,
       &PopIIIColorDensityThreshold, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
       tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
       tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[2],
       tg->ParticleType, &ColorStar);
    }

    if (STARMAKE_METHOD(STAR_CLUSTER)) {
      //---- RADIATIVE STELLAR CLUSTERS

      // Convert into a parameter!
      Real StarClusterLifeTime = 20e6;  // yr

      // will be assigned lifetime = 4*tdyn
      if (StarClusterUnresolvedModel == TRUE)
        StarClusterLifeTime = FLOAT_UNDEFINED;

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(cluster_maker)
      (GridDimension, GridDimension + 1, GridDimension + 2, StarClusterRegionLeftEdge,
       StarClusterRegionRightEdge, BaryonField[DensNum], dmfield, temperature, BaryonField[Vel1Num],
       BaryonField[Vel2Num], BaryonField[Vel3Num], cooling_time, &dtFixed,
       BaryonField[NumberOfBaryonFields], MetalPointer, &CellWidthTemp, &Time, &zred,
       &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
       &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones,
       &MetallicityField, &HydroMethod, &MultiSpecies, &StarClusterFormEfficiency,
       &PopIIIMetalCriticalFraction, &OverDensityThreshold, &StarClusterLifeTime, &level,
       &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
       tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
       tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
       tg->ParticleAttribute[0], tg->ParticleAttribute[2], tg->ParticleType, &StarClusterType,
       &justburn, &RadiativeTransfer, &StarMakerTypeIaSNe, BaryonField[MetalIaNum],
       tg->ParticleAttribute[3]);
    }

    if (STARMAKE_METHOD(MBH_PARTICLE)) {
      //---- MASSIVE BLACK HOLE PARTICLE
      //     (particles are put by hand; location picked at MBHInsertLocationFilename,
      //      once MBH particles are inserted throughout the whole grid hierarchy,
      //      turn off MBH creation --> this is done in EvolveLevel at the bottom of the hierarchy)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      if (mbh_maker(GridDimension, GridDimension + 1, GridDimension + 2, &size,
                    BaryonField[DensNum], BaryonField[Vel1Num], BaryonField[Vel2Num],
                    BaryonField[Vel3Num], &dtFixed, BaryonField[NumberOfBaryonFields],
                    &CellWidthTemp, &Time, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
                    &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
                    &GhostZones, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
                    tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
                    tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
                    tg->ParticleAttribute[0], tg->ParticleAttribute[1], tg->ParticleType,
                    &MBHParticleType) == FAIL) {
        ENZO_FAIL("Error in mbh_maker.");
      }
    }

    if (STARMAKE_METHOD(SINGLE_SUPERNOVA)) {
      //---- MODIFIED SF ALGORITHM BASED ROUGHLY ON STANDARD VERSION

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      // Convert overdenstiy threshold to number density
      // The user provides an o.d. threshold in particles/cc. This converts to code units for comparison w/ Density.
      // We used to include a factor of Mu here (first in the denominator, then I changed it to the numerator...),
      // but it seems like maybe Mu is hard-coded to be 7/5?
      Real odthresh = StarMakerOverDensityThreshold * mh / DensityUnits;

      // Only form stars on the maximum refinement level

      if (level == MaximumRefinementLevel) {
        // Call fortran star maker routine

        Eint metalII = 3 + StarMakerTypeIaSNe;

        FORTRAN_NAME(star_maker_ssn)(
            GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
            temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], &dtFixed,
            BaryonField[NumberOfBaryonFields], MetalPointer, &CellWidthTemp, &Time, &zred,
            &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
            &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
            &GhostZones, &MetallicityField, &HydroMethod, &StarMakerTimeIndependentFormation,
            &odthresh, &StarMakerUseOverDensityThreshold, &StarMakerMassEfficiency,
            &StarMakerMinimumMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
            tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
            tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
            tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
            &StarMakerTypeIaSNe, BaryonField[MetalIaNum], tg->ParticleAttribute[3],
            &StarMakerTypeIISNeMetalField, BaryonField[MetalIINum], tg->ParticleAttribute[metalII],
            &StarMakerMaximumFractionCell);
      }

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++) {
        tg->ParticleType[i] = NormalStarType;
      }
    }

    if (STARMAKE_METHOD(INSTANT_STAR)) {
      //---- MODIFIED SF ALGORITHM (NO-JEANS MASS, NO dt DEPENDENCE, NO STOCHASTIC SF,
      //                            can reconsider star formation or feedback when MBH exists,
      //                            when in cosmological sim, StarMakerOverDensity is in particles/cc,
      //                            not the ratio with respect to the DensityUnits, unlike others)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      // change the unit for StarMakerOverDensity for cosmological run
      Real instant_odthresh = StarMakerOverDensityThreshold;
      if (ComovingCoordinates)
        instant_odthresh *= mh / DensityUnits;

      FORTRAN_NAME(star_maker7)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], MetalPointer, &CellWidthTemp,
          &Time, &zred, &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
          &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
          &GhostZones, &MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
          &instant_odthresh, &StarMakerMassEfficiency, &StarMakerMinimumMass, &level,
          &NumberOfNewParticles, &NumberOfParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
          ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], ParticleType,
          &MBHParticleType, &MBHTurnOffStarFormation, &StarMakerTypeIaSNe, BaryonField[MetalIaNum],
          tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    if (STARMAKE_METHOD(SPRINGEL_HERNQUIST_STAR)) {
      //---- Springel & Hernquist 2003 SF algorithm

      Real *coolingrate = new Real[size];
      for (Eint coolindex = 0; coolindex < size; coolindex++) {
        Real cgsdensity = BaryonField[DensNum][coolindex] * DensityUnits;
        Real *electronguessptr;
        Real electronguess = 0.01;
        electronguessptr = &electronguess;
        coolingrate[coolindex] =
            GadgetCoolingRate(log10(temperature[coolindex]), cgsdensity, electronguessptr, zred);
      }

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(star_maker5)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, coolingrate, BaryonField[Vel1Num], BaryonField[Vel2Num],
          BaryonField[Vel3Num], &dtFixed, BaryonField[NumberOfBaryonFields], MetalPointer,
          &CellWidthTemp, &Time, &zred, &MyProcessorNumber, &DensityUnits, &LengthUnits,
          &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles, CellLeftEdge[0],
          CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField, &HydroMethod,
          &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold,
          &StarMakerSHDensityThreshold, &StarMakerMinimumMass, &level, &NumberOfNewParticles,
          tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
          tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2],
          tg->ParticleMass, tg->ParticleAttribute[1], tg->ParticleAttribute[0],
          tg->ParticleAttribute[2], &RefineRegionLeftEdge[0], &RefineRegionLeftEdge[1],
          &RefineRegionLeftEdge[2], &RefineRegionRightEdge[0], &RefineRegionRightEdge[1],
          &RefineRegionRightEdge[2], &StarMakerTypeIaSNe, BaryonField[MetalIaNum],
          tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;

      delete[] coolingrate;
    }

    /* H2-regulated star formation. */

    if (STARMAKE_METHOD(H2REG_STAR) && (this->MakeStars || !StarFormationOncePerRootGridTimeStep)) {
      if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                H2IINum, DINum, DIINum, HDINum) == FAIL) {
        ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
      }

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      /* If StarFormationOncePerRootGridTimeStep, use the root grid
	 timestep for the star particle creation. Stars are only
	 created once per root level time step. */
      Real TimeStep;
      if (StarFormationOncePerRootGridTimeStep)
        TimeStep = TopGridTimeStep;
      else
        TimeStep = dtFixed;

#ifdef _OPENMP
#pragma omp critical(star_maker_h2reg_rng)
#endif
      FORTRAN_NAME(star_maker_h2reg)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum],
          BaryonField[HINum], temperature, BaryonField[Vel1Num], BaryonField[Vel2Num],
          BaryonField[Vel3Num], &TimeStep, BaryonField[NumberOfBaryonFields], MetalPointer,
          &CellWidthTemp, &Time, &zred, &MyProcessorNumber, &DensityUnits, &LengthUnits,
          &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles, CellLeftEdge[0],
          CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField, &HydroMethod,
          &H2StarMakerEfficiency, &H2StarMakerNumberDensityThreshold, &H2StarMakerMinimumMass,
          &H2StarMakerMinimumH2FractionForStarFormation, &H2StarMakerStochastic,
          &H2StarMakerUseSobolevColumn, &H2StarMakerSigmaOverR,
          &H2StarMakerAssumeColdWarmPressureBalance, &H2StarMakerH2DissociationFlux_MW,
          &H2StarMakerH2FloorInColdGas, &H2StarMakerColdGasTemperature, &ran1_init, &level, &ID,
          &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
          tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
          tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
          tg->ParticleAttribute[0], tg->ParticleAttribute[2]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;

      /* If StarFormationOncePerRootGridTimeStep, reset
	 this::MakeStars to 0, to prevent further star formation until
	 next top level time step has been taken. */
      if (StarFormationOncePerRootGridTimeStep)
        this->MakeStars = 0;
    }

    if (STARMAKE_METHOD(DISTR_FEEDBACK)) {
      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      FORTRAN_NAME(star_maker10)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], BaryonField[MetalNum],
          BaryonField[MetalNum + 1], BaryonField[MetalNum + 2], &CellWidthTemp, &Time, &zred,
          &MyProcessorNumber, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
          &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
          &GhostZones, &MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
          &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass, &level,
          &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
          tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
          tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
          tg->ParticleAttribute[0], tg->ParticleAttribute[2]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    /* This creates sink particles which suck up mass off the grid. */

    //    if (STARMAKE_METHOD(SINK_PARTICLE))     printf("   Sink Particle\n");
    //if (level == MaximumRefinementLevel)     printf("   Max Refinement\n");
    if ((STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) ||
        BigStarFormation > 0) {
      /* Set the density threshold by using the mass in a cell which
	 would have caused another refinement. */

      Eint ihydro = (Eint)HydroMethod;
      Real SinkParticleMassThreshold = huge_number;
      Real JeansLengthRefinement = FLOAT_UNDEFINED;
      for (Eint method = 0; method < MAX_FLAGGING_METHODS; method++) {
        if (CellFlaggingMethod[method] == 2)
          SinkParticleMassThreshold =
              MinimumMassForRefinement[method] *
              pow(RefineBy, level * MinimumMassForRefinementLevelExponent[method]);
        if (CellFlaggingMethod[method] == 6) {
          JeansLengthRefinement = RefineByJeansLengthSafetyFactor;
        }
      }

      if (BigStarFormation > 0) {
        /* set pointer to the wind direction if wind feedback is used*/

        Real *nx_jet = NULL, *ny_jet = NULL, *nz_jet = NULL;
        /*printf("Grid_StarParticleHandler l479 - just made nx_jet etc.\n");*/
#ifdef WINDS
        if (StellarWindFeedback) {
          nx_jet = ParticleAttribute[3];
          ny_jet = ParticleAttribute[4];
          nz_jet = ParticleAttribute[5];
        }
#endif
        //printf("      test line\n");
        if (star_maker9(
                GridDimension, GridDimension + 1, GridDimension + 2, &size, BaryonField[DensNum],
                BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
                BaryonField[Vel3Num], Bfieldx, Bfieldy, Bfieldz, &dtFixed,
                BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &MyProcessorNumber,
                &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
                &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
                &GhostZones, &ihydro, &DualEnergyFormalism, &SinkParticleMassThreshold, &level,
                &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
                tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
                tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[0],
                tg->ParticleAttribute[1], tg->ParticleAttribute[2], tg->ParticleType,
                &NumberOfParticles, ParticlePosition[0], ParticlePosition[1], ParticlePosition[2],
                ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2], ParticleMass,
                ParticleAttribute[0], ParticleAttribute[1], ParticleAttribute[2], nx_jet, ny_jet,
                nz_jet, ParticleType, ParticleNumber, &SimpleSource, &JeansLengthRefinement,
                temperature, &Gamma, &Mu, &MyProcessorNumber, &NumberOfStarParticles) == FAIL) {
          ENZO_FAIL("Error in star_maker9.\n");
        }
      } else if (StellarWindFeedback || HydroMethod == MHD_RK || HydroMethod == HD_RK ||
                 ProblemType == 107) {
        /* set pointer to the wind direction if wind feedback is used*/

        Real *nx_jet = NULL, *ny_jet = NULL, *nz_jet = NULL;
        /*printf("Grid_StarParticleHandler l479 - just made nx_jet etc.\n");*/
#ifdef WINDS
        if (StellarWindFeedback) {
          nx_jet = ParticleAttribute[3];
          ny_jet = ParticleAttribute[4];
          nz_jet = ParticleAttribute[5];
        }
#endif
        //printf("      test line\n");
        if (star_maker8(
                GridDimension, GridDimension + 1, GridDimension + 2, &size, BaryonField[DensNum],
                BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
                BaryonField[Vel3Num], Bfieldx, Bfieldy, Bfieldz, &dtFixed,
                BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &MyProcessorNumber,
                &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
                &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
                &GhostZones, &ihydro, &DualEnergyFormalism, &SinkParticleMassThreshold, &level,
                &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
                tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
                tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[0],
                tg->ParticleAttribute[1], tg->ParticleAttribute[2], tg->ParticleType,
                &NumberOfParticles, ParticlePosition[0], ParticlePosition[1], ParticlePosition[2],
                ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2], ParticleMass,
                ParticleAttribute[0], ParticleAttribute[1], ParticleAttribute[2], nx_jet, ny_jet,
                nz_jet, ParticleType, ParticleNumber, &SinkParticleType, &JeansLengthRefinement,
                temperature, &Gamma, &Mu, &MyProcessorNumber, &NumberOfStarParticles) == FAIL) {
          ENZO_FAIL("Error in star_maker8.\n");
        }
      } else {
        enzo::print("Grid_StarParticleHandler 784 - sink maker called (NOT STAR_MAKER8)\n");
        if (sink_maker(
                GridDimension, GridDimension + 1, GridDimension + 2, &size, BaryonField[DensNum],
                BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], &dtFixed,
                BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &MyProcessorNumber,
                &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
                &MaximumNumberOfNewParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2],
                &GhostZones, &ihydro, &SinkParticleMassThreshold, &level, &NumberOfNewParticles,
                tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
                tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2],
                tg->ParticleMass, tg->ParticleAttribute[0], tg->ParticleAttribute[1],
                tg->ParticleType, &NumberOfParticles, ParticlePosition[0], ParticlePosition[1],
                ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
                ParticleMass, ParticleAttribute[0], ParticleAttribute[1], ParticleType,
                &SinkParticleType, &JeansLengthRefinement, temperature,
                &JeansRefinementColdTemperature) == FAIL) {
          ENZO_FAIL("Error in sink_maker.\n");
        }
      }

      /* Delete any merged particles (Mass == FLOAT_UNDEFINED) */

      for (Eint n = 0; n < NumberOfParticles; n++)
        if (ParticleType[n] == SinkParticleType && ParticleMass[n] == FLOAT_UNDEFINED) {
#ifdef _OPENMP
#pragma omp atomic
#endif
          NumberOfStarParticles--;
        }

      this->CleanUpMovedParticles();

    }  // ENDIF sinks

    /* If not set in the above routine, then set the metal fraction to zero. */

    Eint NoMetallicityAttribute = STARMAKE_METHOD(SINK_PARTICLE);
    if (MetallicityField == FALSE || NoMetallicityAttribute)
      for (i = 0; i < NumberOfNewParticles; i++)
        tg->ParticleAttribute[2][i] = 0.0;

    /* cooling_time uses thread_local sph_cooltime_buf. */

    /* Add magnetic energy to total energy with the new density field */
    if (HydroMethod == MHD_RK)
      for (Eint n = 0; n < size; n++) {
        Real den = BaryonField[DensNum][n];
        Real Bx = BaryonField[B1Num][n];
        Real By = BaryonField[B2Num][n];
        Real Bz = BaryonField[B3Num][n];
        Real B2 = Bx * Bx + By * By + Bz * Bz;
        BaryonField[TENum][n] += 0.5 * B2 / den;
      }

    /* Move any new particles into their new homes. */

    if (NumberOfNewParticles > 0) {
      if (debug)
        enzo::print("Grid_StarParticleHandler: New StarParticles = {}\n", NumberOfNewParticles);

      /* Set the particle numbers.  The correct indices will be assigned in 
	 CommunicationUpdateStarParticleCount in StarParticleFinalize later.*/

      for (i = 0; i < NumberOfNewParticles; i++)
        tg->ParticleNumber[i] = INT_UNDEFINED;

      /* Move Particles into this grid (set cell size) using the fake grid. */

      tg->NumberOfParticles = NumberOfNewParticles;
      for (dim = 0; dim < GridRank; dim++) {
        tg->CellWidth[dim] = new FLOAT[1];
        tg->CellWidth[dim][0] = CellWidth[dim][0];
      }
      this->MoveAllParticles(1, &tg);

    }  // end: if (NumberOfNewParticles > 0)

    /* Clean up and keep it quiet. */

    delete tg;  // temporary grid

    //    if (debug) printf("StarParticle: end\n");
  }
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0) {
    /* where values of the emissivity field is calculated */

    Eint EtaNum = FindField(Emissivity0, FieldType, NumberOfBaryonFields);

    CalcEmiss(GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
              BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
              BaryonField[Vel3Num], BaryonField[MetalNum], &DualEnergyFormalism, &MetallicityField,
              &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time,
              &zred, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
              &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
              &NumberOfParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones,
              ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0],
              ParticleVelocity[1], ParticleVelocity[2], ParticleMass, ParticleAttribute[1],
              ParticleAttribute[0], ParticleAttribute[2], &justburn, BaryonField[EtaNum],
              dtLevelAbove);
  }
#endif

  /* ------------------------------------------------------------------- */
  /* 2) StarParticle feedback. */

#ifdef STAR1
  //if (StarParticleFeedback == 1) {
  if (0) {
    //---- THIS IS THE ORIGINAL ENZO STAR FORMATION ALG.

    FORTRAN_NAME(star_feedback1)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], &dtFixed,
        BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], BaryonField[TENum],
        BaryonField[GENum], &DualEnergyFormalism);

  }  // end: if (StarParticleFeedback == 1)
#endif /* STAR1 */

  if (STARFEED_METHOD(NORMAL_STAR)) {
    //---- THIS IS THE MODIFIED STAR FORMATION ALGORITHM

    FORTRAN_NAME(star_feedback2)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField, &HydroMethod,
        &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &StarFeedbackDistRadius,
        &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], ParticleAttribute[2],
        ParticleType, &justburn, &CRModel, &CRFeedback, (CRModel ? BaryonField[CRNum] : NULL));

  }  // end: if NORMAL_STAR

  if (STARFEED_METHOD(MOM_STAR)) {
    //---- UNIGRID (NON-JEANS MASS) VERSION WITH MOMENTUM

    // Compute mu across grid
    Real *mu_field = new Real[size];
    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
          index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];
          mu_field[index] = 0.0;
          // calculate mu

          if (MultiSpecies == 0) {
            mu_field[index] = Mu;
          } else {
            if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum,
                                      H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL) {
              ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
            }

            mu_field[index] = BaryonField[DeNum][index] + BaryonField[HINum][index] +
                              BaryonField[HIINum][index] +
                              (BaryonField[HeINum][index] + BaryonField[HeIINum][index] +
                               BaryonField[HeIIINum][index]) /
                                  4.0;
            if (MultiSpecies > 1) {
              mu_field[index] += BaryonField[HMNum][index] +
                                 (BaryonField[H2INum][index] + BaryonField[H2IINum][index]) / 2.0;
            }
            if (MultiSpecies > 2) {
              mu_field[index] += (BaryonField[DINum][index] + BaryonField[DIINum][index]) / 2.0 +
                                 (BaryonField[HDINum][index] / 3.0);
            }
          }
        }
      }
    }

    FORTRAN_NAME(star_feedback3mom)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], mu_field,
        dmfield, BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], BaryonField[MetalNum], BaryonField[MetalNum + 1],
        BaryonField[MetalNum + 2], &DualEnergyFormalism, &MetallicityField, &MultiMetals,
        &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred,
        &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], ParticleAttribute[2],
        ParticleType, &justburn, &StarFeedbackKineticFraction, &StarMakerExplosionDelayTime);

    delete[] mu_field;

  }  // end: if UNIGRID_STAR

  if (STARFEED_METHOD(UNIGRID_STAR)) {
    //---- UNIGRID (NON-JEANS MASS) VERSION

    FORTRAN_NAME(star_feedback3)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], BaryonField[MetalNum], BaryonField[MetalNum + 1],
        BaryonField[MetalNum + 2], &DualEnergyFormalism, &MetallicityField, &MultiMetals,
        &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred,
        &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &StarFeedbackDistRadius,
        &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], ParticleAttribute[2],
        ParticleType, &justburn, &CRModel, &CRFeedback, (CRModel ? BaryonField[CRNum] : NULL));

  }  // end: if UNIGRID_STAR

  if (STARFEED_METHOD(KRAVTSOV_STAR)) {
    //---- KRAVTSOV STAR FORMATION ALGORITHM

    FORTRAN_NAME(star_feedback4)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField, &HydroMethod,
        &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], ParticleAttribute[2],
        ParticleType);

  }  // end: if KRAVSTOV STAR

  if (STARFEED_METHOD(SINGLE_SUPERNOVA)) {  // John Forbes - Dec. 2013
    //if (STARFEED_METHOD(SINGLE_SUPERNOVA) && level==MaximumRefinementLevel) { // John Forbes - Dec. 2013

#define NO_PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK
    Eint xindex, yindex, zindex;
    for (i = 0; i < NumberOfParticles; i++) {
      xindex = (Eint)((ParticlePosition[0][i] - CellLeftEdge[0][0]) / CellWidthTemp);
      yindex = (Eint)((ParticlePosition[1][i] - CellLeftEdge[1][0]) / CellWidthTemp);
      zindex = (Eint)((ParticlePosition[2][i] - CellLeftEdge[2][0]) / CellWidthTemp);

      if (xindex < 0 || xindex > GridDimension[0] || yindex < 0 || yindex > GridDimension[1] ||
          zindex < 0 || zindex > GridDimension[2])
        enzo::print(stdout,
                    "particle out of grid (C level); xind, yind, zind, level = {}, {}, {}, {}\n",
                    xindex, yindex, zindex, level);
    }
#endif

    //----  Truly stochastic star formation and Supernovae.

    Eint *explosionFlag = new Eint[NumberOfParticles];
    Eint *explosionFlagIa = new Eint[NumberOfParticles];
    Eint *willExplode = new Eint[NumberOfParticles];
    Real *soonestExplosion = new Real[NumberOfParticles];
    Real *s49_tot = new Real[NumberOfParticles];
    std::uint64_t rand_int;
    Real year = 60 * 60 * 24 * 365.25;

    // Polynomial coefficients for the fit to the delay time distribution
    double p_delay[6] = {
        3505021.4516666,   16621326.48066255,  4382816.59085307,
        46194173.14420852, -52836941.28241706, 22967062.02780452,
    };

    // Polynomial coefficients for the fit to the stellar mass distribution
    // as a function of delay time.
    double p_mass[10] = {4.42035634891,   -13.2890466089,   26.1103296098, -30.1876007562,
                         21.8976126631,   -10.2544493943,   3.09621304958, -0.581870413299,
                         0.0618795946119, -0.00284352366041};

    for (i = 0; i < NumberOfParticles; ++i) {
      if (ParticleType[i] == PARTICLE_TYPE_STAR || ParticleType[i] == PARTICLE_TYPE_MUST_REFINE)
        if ((Time - ParticleAttribute[0][i]) < 3.7e7 * year / TimeUnits) {
          soonestExplosion[i] = -1.0;

        // Seed the RNG for this particle.  This allows us to
        // reproduceably calculate the SN properties of each
        // particle each timestep.
#ifdef _OPENMP
#pragma omp critical(star_feedback_ssn_rng)
#endif
          {
            mt_init(ParticleNumber[i]);

            explosionFlag[i] = -1;
            willExplode[i] = 0;

            // figure out how many explosions this particle
            // undergoes.  This is the number of Supernovae expected
            // from a 10^6 Msun cluster, as predicted from
            // Starburst99.
            Real expected_sn_s99 = 10616.955572;

            // lambda is the expected number of SN for a stellar
            // population with mass StarMakerMinimumMass
            Real lambda = expected_sn_s99 * 1.0e-6 * StarMakerMinimumMass;

            // This is the Knuth algorithm for drawing from a Poisson Distribution.
            // See: http://goo.gl/sgLPcj
            Real L = exp(-lambda);
            Eint k = 0;
            Real p = 1.0;
            while (p > L) {
              ++k;
              rand_int = mt_random();
              Real u = Real(rand_int % 32768) / 32768.0;
              p *= u;
            }

            // Now k-1 ~ Pois(lambda)
            Eint number_of_sn = k - 1;

            // If there are no SN in this particle, go on to the
            // next one.
            if (number_of_sn == 0) {
              explosionFlag[i] = 0;
            } else {
              // If there are any explosions, we need to know the
              // ionizing luminosity of each progenitor and whether or
              // not that progenitor will explode soon or in this
              // timestep.

              // Loop over expected SN.
              for (Eint kk = 0; kk < number_of_sn; ++kk) {
                // Draw the delay time for this SN event.
                rand_int = mt_random();
                Real x = Real(rand_int % 32768) / 32768.0;
                Real delayTime = p_delay[0] + p_delay[1] * x + p_delay[2] * x * x +
                                 p_delay[3] * x * x * x + p_delay[4] * x * x * x * x +
                                 p_delay[5] * x * x * x * x * x;  // in years.

                // Convert the delay time to a progenitor mass.
                Real td7 = delayTime * 1e7;
                Real progenitor_mass =
                    p_mass[0] + p_mass[1] * td7 + p_mass[2] * td7 * td7 +
                    p_mass[3] * td7 * td7 * td7 + p_mass[4] * td7 * td7 * td7 * td7 +
                    p_mass[5] * td7 * td7 * td7 * td7 * td7 +
                    p_mass[6] * td7 * td7 * td7 * td7 * td7 * td7 +
                    p_mass[7] * td7 * td7 * td7 * td7 * td7 * td7 * td7 +
                    p_mass[8] * td7 * td7 * td7 * td7 * td7 * td7 * td7 * td7 +
                    p_mass[9] * td7 * td7 * td7 * td7 * td7 * td7 * td7 * td7 * td7;
                progenitor_mass = enzo::pow(10, progenitor_mass);  // in solar masses

                delayTime *= year / TimeUnits;  // convert years -> seconds -> code units.
                Real relativeTime = Time - ParticleAttribute[0][i];  // in simulation units.
                if (delayTime > relativeTime && delayTime < relativeTime + dtFixed) {
                  if (explosionFlag[i] == -1) {
                    explosionFlag[i] = 1;
                  } else if (explosionFlag[i] > 0) {
                    explosionFlag[i] += 1;
                  }
                }
                if (relativeTime < delayTime) {
                  // SN hasn't gone off yet, so get ionizing luminosity
                  // and add it to the total for this particle
                  s49_tot[i] += s49Lookup(progenitor_mass);  // in 10^49 photons s^-1

                  willExplode[i] = 1;
                  if (soonestExplosion[i] < 0 || delayTime < soonestExplosion[i]) {
                    soonestExplosion[i] = delayTime;
                  }
                }
                if (relativeTime < delayTime + 0.1 * Myr_s / TimeUnits) {
                  // refine!
                  ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
                } else {
                  ParticleType[i] = PARTICLE_TYPE_STAR;
                }
              }
              if (explosionFlag[i] == -1)
                explosionFlag[i] = 0;
            }
          }
        }
    }

    Eint metalII = 3 + StarMakerTypeIaSNe;

    FORTRAN_NAME(star_feedback_ssn)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField, &HydroMethod,
        &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &StarMetalYield, &NumberOfParticles,
        CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &level, ParticlePosition[0],
        ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1],
        ParticleVelocity[2], ParticleMass, ParticleAttribute[1], ParticleAttribute[0],
        ParticleAttribute[2], ParticleType, explosionFlag, &StarMakerMinimumMass, willExplode,
        soonestExplosion, &Mu, &TemperatureUnits, BaryonField[MetalIINum],
        ParticleAttribute[metalII], &StarMakerTypeIISNeMetalField, s49_tot, &MaximumRefinementLevel,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells);

    delete[] s49_tot;
    delete[] explosionFlag;
    delete[] explosionFlagIa;
    delete[] willExplode;
    delete[] soonestExplosion;
  }

  if (STARFEED_METHOD(INSTANT_STAR)) {
    // check whether the particles are correctly located in grids
    // Ji-hoon Kim in Nov.2009

#define NO_PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK
    Eint xindex, yindex, zindex;
    for (i = 0; i < NumberOfParticles; i++) {
      xindex = (Eint)((ParticlePosition[0][i] - CellLeftEdge[0][0]) / CellWidthTemp);
      yindex = (Eint)((ParticlePosition[1][i] - CellLeftEdge[1][0]) / CellWidthTemp);
      zindex = (Eint)((ParticlePosition[2][i] - CellLeftEdge[2][0]) / CellWidthTemp);

      if (xindex < 0 || xindex > GridDimension[0] || yindex < 0 || yindex > GridDimension[1] ||
          zindex < 0 || zindex > GridDimension[2])
        enzo::print(stdout,
                    "particle out of grid (C level); xind, yind, zind, level = {}, {}, {}, {}\n",
                    xindex, yindex, zindex, level);
    }
#endif

    //---- MODIFIED SF ALGORITHM (NO-JEANS MASS, NO dt DEPENDENCE, NO STOCHASTIC SF)

    Real mbhradius = MBHFeedbackThermalRadius * pc_cm / LengthUnits;

    FORTRAN_NAME(star_feedback7)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField, &HydroMethod,
        &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &level, ParticlePosition[0],
        ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1],
        ParticleVelocity[2], ParticleMass, ParticleAttribute[1], ParticleAttribute[0],
        ParticleAttribute[2], ParticleType, &justburn, &MBHParticleType, &mbhradius);
  }

  if (STARFEED_METHOD(SPRINGEL_HERNQUIST_STAR)) {
    //---- SPRINGEL & HERNQUIST ALGORITHM

    FORTRAN_NAME(star_feedback5)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField, &HydroMethod,
        &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &StarMetalYield, &NumberOfParticles,
        CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0],
        ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1],
        ParticleVelocity[2], ParticleMass, ParticleAttribute[1], ParticleAttribute[0],
        ParticleAttribute[2], ParticleType);
    //fprintf(stderr,"After feedback is called");

  }  // end: if (StarParticleFeedback == 5)

  if (STARFEED_METHOD(DISTR_FEEDBACK)) {
    FORTRAN_NAME(star_feedback10)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], BaryonField[MetalNum], BaryonField[MetalNum + 1],
        BaryonField[MetalNum + 2], &DualEnergyFormalism, &MetallicityField, &MultiMetals,
        &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred,
        &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &StarFeedbackDistRadius,
        &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], ParticleAttribute[2],
        ParticleType, &justburn);
  }

  if (StarMakerTypeIaSNe == 1 || StarMakerPlanetaryNebulae == 1) {
    FORTRAN_NAME(star_feedback_pn_snia)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField, &HydroMethod,
        &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
        &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
        &StarMassEjectionFraction, &StarMetalYield, &StarFeedbackDistRadius,
        &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells, &NumberOfParticles, CellLeftEdge[0],
        CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0], ParticlePosition[1],
        ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1], ParticleVelocity[2],
        ParticleMass, ParticleAttribute[1], ParticleAttribute[0], ParticleAttribute[2],
        ParticleType, &justburn, &StarMakerPlanetaryNebulae, &StarMakerTypeIaSNe,
        BaryonField[MetalIaNum]);
  }

  if (justburn != 0.0) {
#ifdef _OPENMP
#pragma omp atomic
#endif
    RadiationData.IntegratedStarFormation += justburn;
  }

  /* Convert the species back from fractional densities to real densities. */

  for (field = 0; field < NumberOfBaryonFields; field++) {
    if ((FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) ||
        FieldType[field] == MetalSNIaDensity || FieldType[field] == MetalSNIIDensity) {
#ifdef EMISSIVITY
      /* 
         it used to be set to  FieldType[field] < GravPotential if Geoffrey's Emissivity0
         baryons field is used, but no longer needed since it is set to <=ExtraType1
         so the values will scale inside StarParticleHandler 
      */
#endif
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
            BaryonField[field][index] *= BaryonField[DensNum][index];
          }
        }
      }
    }
  }

  /* Clean up. */

  delete[] h2field;
  delete[] TotalMetals;
  this->FreeBaryonFieldSlot(NumberOfBaryonFields);  // refinement flag field

  //if (debug) printf("StarParticle: end\n");

  LCAPERF_STOP("grid_StarParticleHandler");
  return SUCCESS;
}

bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out) {
  skip_star_out.assign(static_cast<std::size_t>(NumberOfGrids > 0 ? NumberOfGrids : 0), 0);
  if (!enzo::target::gpu_active() || NumberOfGrids <= 0 || Grids == NULL)
    return false;
  if (StarFormationOncePerRootGridTimeStep)
    return false;

  const Eint pop3_cluster_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  bool ok = (StarParticleCreation != 0) && ((StarParticleCreation & ~pop3_cluster_mask) == 0) &&
            ((StarParticleFeedback & ~pop3_cluster_mask) == 0) && (StarMakerTypeIaSNe == 0) &&
            (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    ok = false;
#endif
  if (!ok)
    return false;

  std::vector<enzo::star::StarCandidateBatchGrid> batch_grids;
  std::vector<Eint> batch_gidx;
  std::vector<enzo::star::SubgridBox> all_subs;
  batch_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  batch_gidx.reserve(static_cast<std::size_t>(NumberOfGrids));

  bool have_units = false;
  FLOAT units_time = FLOAT(0.0);
  Real OverDensityThreshold = PopIIIOverDensityThreshold;

  for (Eint g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == NULL || Grids[g1]->GridData == NULL)
      continue;
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber || g->ReturnNumberOfBaryonFields() == 0)
      continue;

    Eint rank = 0;
    Eint dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    if (rank != 3)
      continue;

    const FLOAT gtime = g->ReturnTime();
    if (!have_units || gtime != units_time) {
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   gtime) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }
      if (PopIIIOverDensityThreshold < 0) {
        OverDensityThreshold = -PopIIIOverDensityThreshold * mh / DensityUnits;
        if (OverDensityThreshold < 1)
          OverDensityThreshold = huge_number;
      } else {
        OverDensityThreshold = PopIIIOverDensityThreshold;
      }
      units_time = gtime;
      have_units = true;
    }

    Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    Eint B1Num = 0, B2Num = 0, B3Num = 0;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                      B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *d_slab = g->GetDeviceBaryonSlab();
    if (d_slab == nullptr)
      continue;

    const Eint gs[3] = {NumberOfGhostZones, NumberOfGhostZones, NumberOfGhostZones};
    const Eint ge[3] = {dims[0] - NumberOfGhostZones - 1, dims[1] - NumberOfGhostZones - 1,
                        dims[2] - NumberOfGhostZones - 1};
    const FLOAT dx[3] = {(right[0] - left[0]) / FLOAT(ge[0] - gs[0] + 1),
                         (right[1] - left[1]) / FLOAT(ge[1] - gs[1] + 1),
                         (right[2] - left[2]) / FLOAT(ge[2] - gs[2] + 1)};

    const std::int32_t sub_start = static_cast<std::int32_t>(all_subs.size());
    for (HierarchyEntry *Subgrid = Grids[g1]->NextGridNextLevel; Subgrid != NULL;
         Subgrid = Subgrid->NextGridThisLevel) {
      grid *sg = Subgrid->GridData;
      if (sg == NULL)
        continue;
      Eint srank = 0;
      Eint sdims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT sleft[MAX_DIMENSION] = {0, 0, 0};
      FLOAT sright[MAX_DIMENSION] = {0, 0, 0};
      sg->ReturnGridInfo(&srank, sdims, sleft, sright);
      bool overlap = true;
      Eint ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
      for (Eint d = 0; d < 3; d++) {
        if (sright[d] <= left[d] || sleft[d] >= right[d]) {
          overlap = false;
          break;
        }
        ss[d] = enzo::nint((sleft[d] - left[d]) / dx[d]) + gs[d];
        se[d] = enzo::nint((sright[d] - left[d]) / dx[d]) + gs[d] - 1;
        ss[d] = enzo::max(ss[d], gs[d]);
        se[d] = enzo::min(se[d], ge[d]);
        if (ss[d] > se[d]) {
          overlap = false;
          break;
        }
      }
      if (overlap) {
        all_subs.push_back({static_cast<std::int32_t>(ss[0]), static_cast<std::int32_t>(se[0]),
                            static_cast<std::int32_t>(ss[1]), static_cast<std::int32_t>(se[1]),
                            static_cast<std::int32_t>(ss[2]), static_cast<std::int32_t>(se[2])});
      }
    }
    const std::int32_t sub_count = static_cast<std::int32_t>(all_subs.size()) - sub_start;

    enzo::star::StarCandidateBatchGrid bg{};
    bg.bslab = d_slab;
    bg.fstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    bg.dim0 = static_cast<std::int32_t>(dims[0]);
    bg.dim1 = static_cast<std::int32_t>(dims[1]);
    bg.dim2 = static_cast<std::int32_t>(dims[2]);
    bg.gs0 = static_cast<std::int32_t>(gs[0]);
    bg.ge0 = static_cast<std::int32_t>(ge[0]);
    bg.gs1 = static_cast<std::int32_t>(gs[1]);
    bg.ge1 = static_cast<std::int32_t>(ge[1]);
    bg.gs2 = static_cast<std::int32_t>(gs[2]);
    bg.ge2 = static_cast<std::int32_t>(ge[2]);
    bg.sub_start = sub_start;
    bg.sub_count = sub_count;
    bg.f_dens = static_cast<std::int16_t>(DensNum);
    bg.f_vx = static_cast<std::int16_t>(Vel1Num);
    bg.f_vy = static_cast<std::int16_t>(Vel2Num);
    bg.f_vz = static_cast<std::int16_t>(Vel3Num);
    bg.check_div = 1;
    bg.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
    bg.rho_thresh = OverDensityThreshold;

    batch_grids.push_back(bg);
    batch_gidx.push_back(g1);
  }

  if (batch_grids.empty())
    return true;

  std::vector<std::uint8_t> has_cand;
  enzo::star::FilterStarCandidatesBatchDevice(batch_grids, all_subs, has_cand);
  for (std::size_t bi = 0; bi < batch_gidx.size(); ++bi) {
    if (has_cand[bi] == 0) {
      skip_star_out[static_cast<std::size_t>(batch_gidx[bi])] = 1;
    }
  }
  return true;
}
