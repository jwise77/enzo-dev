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
#include <algorithm>
#include <iostream>
#include <unordered_map>
#include <vector>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "star/StarFeedbackKernels.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "Hierarchy.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "StarTypeDescriptors.h"
#include "mctp/MCTracerBaryonCycle.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankParticleStore.h"

#include "phys_constants.h"

/* function prototypes */

void mt_init(unsigned int seed);
std::uint64_t mt_random();

#define NO_STAR1

namespace {

inline void pop3_color_maker_host(int nx, int ny, int nz, const Real *d, const Real *u,
                                  const Real *v, const Real *w, const Real *r, Real dx, FLOAT t,
                                  Real d1, [[maybe_unused]] Real x1, int nmax, FLOAT xstart,
                                  FLOAT ystart, FLOAT zstart, int ibuff, hydro_method imethod,
                                  Real odthresh, int &np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
                                  Real *vp, Real *wp, Real *mp, Real *tcp, int *type, int ctype) {
  auto idx = [nx, ny](int i, int j, int k) -> int { return (k * ny + j) * nx + i; };
  [[maybe_unused]] const double m1 = static_cast<double>(x1 * dx) * static_cast<double>(x1 * dx) *
                                     static_cast<double>(x1 * dx) * static_cast<double>(d1) /
                                     enzo::phys::SolarMass;
  int ii = np;
  const bool is_zeus = (imethod == Zeus_Hydro);
  const FLOAT fdx = static_cast<FLOAT>(dx);

  for (int k = ibuff; k < nz - ibuff; k++) {
    for (int j = ibuff; j < ny - ibuff; j++) {
      for (int i = ibuff; i < nx - ibuff; i++) {
        const int c = idx(i, j, k);
        if (r[c] != Real(0))
          continue;
        if (d[c] * d1 < odthresh)
          continue;
        if (ii >= nmax) {
          np = ii;
          return;
        }

        type[ii] = -ctype;
        tcp[ii] = static_cast<Real>(t);
        xp[ii] = xstart + (static_cast<FLOAT>(i) + static_cast<FLOAT>(0.5)) * fdx;
        yp[ii] = ystart + (static_cast<FLOAT>(j) + static_cast<FLOAT>(0.5)) * fdx;
        zp[ii] = zstart + (static_cast<FLOAT>(k) + static_cast<FLOAT>(0.5)) * fdx;

        const int xm = idx(i - 1, j, k), xp1 = idx(i + 1, j, k);
        const int ym = idx(i, j - 1, k), yp1 = idx(i, j + 1, k);
        const int zm = idx(i, j, k - 1), zp1 = idx(i, j, k + 1);
        const Real dsum = d[c] + d[xm] + d[xp1] + d[ym] + d[yp1] + d[zm] + d[zp1];

        if (is_zeus) {
          const Real half = Real(0.5);
          up[ii] = (half * (u[c] + u[xp1]) * d[c] + half * (u[xm] + u[c]) * d[xm] +
                    half * (u[xp1] + u[idx(i + 2, j, k)]) * d[xp1] +
                    half * (u[yp1] + u[idx(i + 1, j + 1, k)]) * d[yp1] +
                    half * (u[ym] + u[idx(i + 1, j - 1, k)]) * d[ym] +
                    half * (u[zp1] + u[idx(i + 1, j, k + 1)]) * d[zp1] +
                    half * (u[zm] + u[idx(i + 1, j, k - 1)]) * d[zm]) /
                   dsum;

          vp[ii] =
              (half * (v[c] + v[yp1]) * d[c] + half * (v[xm] + v[idx(i - 1, j + 1, k)]) * d[xm] +
               half * (v[xp1] + v[idx(i + 1, j + 1, k)]) * d[xp1] +
               half * (v[yp1] + v[idx(i, j + 2, k)]) * d[yp1] + half * (v[ym] + v[c]) * d[ym] +
               half * (v[zp1] + v[idx(i, j + 1, k + 1)]) * d[zp1] +
               half * (v[zm] + v[idx(i, j + 1, k - 1)]) * d[zm]) /
              dsum;

          wp[ii] =
              (half * (w[c] + w[zp1]) * d[c] + half * (w[xm] + w[idx(i - 1, j, k + 1)]) * d[xm] +
               half * (w[xp1] + w[idx(i + 1, j, k + 1)]) * d[xp1] +
               half * (w[yp1] + w[idx(i, j + 1, k + 1)]) * d[yp1] +
               half * (w[ym] + w[idx(i, j - 1, k + 1)]) * d[ym] +
               half * (w[zp1] + w[idx(i, j, k + 2)]) * d[zp1] + half * (w[zm] + w[c]) * d[zm]) /
              dsum;
        } else {
          auto avg_cc = [&](const Real *f) -> Real {
            return (f[c] * d[c] + f[xm] * d[xm] + f[xp1] * d[xp1] + f[ym] * d[ym] +
                    f[yp1] * d[yp1] + f[zm] * d[zm] + f[zp1] * d[zp1]) /
                   dsum;
          };
          up[ii] = avg_cc(u);
          vp[ii] = avg_cc(v);
          wp[ii] = avg_cc(w);
        }
        mp[ii] = tiny_number;
        ii++;
        if (ii >= nmax) {
          np = ii;
          return;
        }
      }
    }
  }
  np = ii;
}

}  // namespace

extern "C" void FORTRAN_NAME(star_maker2)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w, Real *h2,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, int *procnum,
    Real *d1, Real *x1, Real *v1, Real *t1, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
    int *ibuff, int *imetal, hydro_method *imethod, int *tindsf, Real *mintdyn, int *veldivcrit,
    int *selfboundcrit, int *thermalcrit, int *usejeans, int *h2crit, Real *odthresh, Real *masseff,
    Real *smthresh, Real *tempthresh, int *level, int *np, FLOAT *xp, FLOAT *yp, FLOAT *zp,
    Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, int *imetalSNIa,
    Real *metalSNIa, Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker3mom)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *zfield1, Real *zfield2, Real *dx,
    FLOAT *t, Real *z, int *procnum, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal, hydro_method *imethod,
    Real *mintdyn, Real *odthresh, Real *massff, Real *smthresh, int *level, int *np, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *imetalSNIa, Real *metalSNIa, Real *metalfSNIa, Real *exptime);

extern "C" void FORTRAN_NAME(star_maker3)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *zfield1, Real *zfield2, Real *dx,
    FLOAT *t, Real *z, int *procnum, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal, hydro_method *imethod,
    Real *mintdyn, Real *odthresh, Real *massff, Real *smthresh, int *level, int *np, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *imetalSNIa, Real *metalSNIa, Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker4)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w, Real *dt,
    Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1,
    int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal,
    hydro_method *imethod, Real *mintdyn, Real *odthresh, Real *smthresh, int *level, int *np,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *imetalSNIa, Real *metalSNIa, Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker7)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w,
    Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, int *procnum,
    Real *d1, Real *x1, Real *v1, Real *t1, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
    int *ibuff, int *imetal, hydro_method *imethod, Real *mintdyn, Real *odthresh, Real *massff,
    Real *smthresh, int *level, int *np, int *npart, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
    Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, FLOAT *xpold, FLOAT *ypold,
    FLOAT *zpold, int *type, int *ctype, int *option, int *imetalSNIa, Real *metalSNIa,
    Real *metalfSNIa);

extern "C" void FORTRAN_NAME(star_maker5)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *coolrate, Real *u, Real *v,
    Real *w, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, int *procnum, Real *d1,
    Real *x1, Real *v1, Real *t1, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart,
    int *ibuff, int *imetal, hydro_method *imethod, Real *mintdyn, Real *odthresh, Real *shdens,
    Real *smthresh, int *level, int *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, FLOAT *rr_left0, FLOAT *rr_left1,
    FLOAT *rr_left2, FLOAT *rr_right0, FLOAT *rr_right1, FLOAT *rr_right2, int *imetalSNIa,
    Real *metalSNIa, Real *metalfSNIa);

int star_maker8(int *nx, int *ny, int *nz, int *size, Real *d, Real *te, Real *ge, Real *u, Real *v,
                Real *w, Real *bx, Real *by, Real *bz, Real *dt, Real *r, Real *dx, FLOAT *t,
                Real *z, int *procnum, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax,
                FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imethod, int *idual,
                Real *massthresh, int *level, int *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
                Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp, Real *dm, int *type, int *npold,
                FLOAT *xpold, FLOAT *ypold, FLOAT *zpold, Real *upold, Real *vpold, Real *wpold,
                Real *mpold, Real *tcpold, Real *tdpold, Real *dmold, Real *nx_jet, Real *ny_jet,
                Real *nz_jet, int *typeold, PINT *idold, int *ctype, Real *jlrefine, Real *temp,
                Real *gamma, Real *mu, int *nproc, PINT *nstar);

int star_maker9(int *nx, int *ny, int *nz, int *size, Real *d, Real *te, Real *ge, Real *u, Real *v,
                Real *w, Real *bx, Real *by, Real *bz, Real *dt, Real *r, Real *dx, FLOAT *t,
                Real *z, int *procnum, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax,
                FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imethod, int *idual,
                Real *massthresh, int *level, int *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up,
                Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp, Real *dm, int *type, int *npold,
                FLOAT *xpold, FLOAT *ypold, FLOAT *zpold, Real *upold, Real *vpold, Real *wpold,
                Real *mpold, Real *tcpold, Real *tdpold, Real *dmold, Real *nx_jet, Real *ny_jet,
                Real *nz_jet, int *typeold, PINT *idold, int *ctype, Real *jlrefine, Real *temp,
                Real *gamma, Real *mu, int *nproc, PINT *nstar);

extern "C" void FORTRAN_NAME(star_maker_ssn)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w, Real *dt,
    Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, int *procnum, Real *d1, Real *x1, Real *v1,
    Real *t1, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal,
    hydro_method *imethod, int *tindsf, Real *odthresh, int *useodthresh, Real *massff,
    Real *smthresh, int *level, int *np, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, int *imetalSNIa, Real *metalSNIa,
    Real *metalfSNIa, int *imetalSNII, Real *metalSNII, Real *metalfSNII, Real *mfcell);

extern "C" void FORTRAN_NAME(star_maker_h2reg)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp, Real *u, Real *v, Real *w, Real *dt,
    Real *r, Real *metal, Real *dx, FLOAT *t, Real *z, int *procnum, Real *d1, Real *x1, Real *v1,
    Real *t1, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal,
    hydro_method *imethod, Real *StarFormationEfficiency, Real *StarFormationNumberDensityThreshold,
    Real *StarFormationMinimumMass, Real *MinimumH2FractionForStarFormation,
    int *StochasticStarFormation, int *UseSobolevColumn, Real *SigmaOverR,
    int *AssumeColdWarmPressureBalance, Real *H2DissociationFlux_MW, Real *H2FloorInColdGas,
    Real *ColdGasTemperature, int *ran1_init, int *level, int *grid_id, int *np, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf);

/* adding distributed starmaker and feedback (from Norman+ 2014 and
   So+ 2014) */

extern "C" void FORTRAN_NAME(star_maker10)(int *nx, int *ny, int *nz, Real *d, Real *dm, Real *temp,
                                           Real *u, Real *v, Real *w, Real *cooltime, Real *dt,
                                           Real *r, Real *metal, Real *zfield1, Real *zfield2,
                                           Real *dx, FLOAT *t, Real *z, int *procnum, Real *d1,
                                           Real *x1, Real *v1, Real *t1, int *nmax, FLOAT *xstart,
                                           FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal,
                                           hydro_method *imethod, Real *mintdyn, Real *odthresh,
                                           Real *massff, Real *smthresh, int *level, int *np,
                                           FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
                                           Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf);

extern "C" void FORTRAN_NAME(star_feedback2)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, int *distrad, int *diststep, int *distcells, int *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, int *type, Real *justburn, int *crmodel,
    Real *crfeedback, Real *cr);

extern "C" void FORTRAN_NAME(star_feedback3mom)(
    int *nx, int *ny, int *nz, Real *d, Real *mu, Real *dm, Real *te, Real *ge, Real *u, Real *v,
    Real *w, Real *metal, Real *zfield1, Real *zfield2, int *idual, int *imetal, int *imulti_metals,
    hydro_method *imethod, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1,
    Real *v1, Real *t1, Real *sn_param, Real *m_eject, Real *yield, int *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, int *type, Real *justburn, Real *kinf,
    Real *exptime);

extern "C" void FORTRAN_NAME(star_feedback3)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Real *zfield1, Real *zfield2, int *idual, int *imetal, int *imulti_metals,
    hydro_method *imethod, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1,
    Real *v1, Real *t1, Real *sn_param, Real *m_eject, Real *yield, int *distrad, int *diststep,
    int *distcells, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *type, Real *justburn, int *crmodel, Real *crfeedback, Real *cr);

extern "C" void FORTRAN_NAME(star_feedback5)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *yield, int *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp,
    Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, int *type);

extern "C" void FORTRAN_NAME(star_feedback4)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *type);

extern "C" void FORTRAN_NAME(star_feedback_ssn)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *yield, int *nmax,
    FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *level, FLOAT *xp, FLOAT *yp,
    FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf,
    int *type, int *explosionFlag, Real *smthresh, int *willExplode, Real *soonestExplosion,
    Real *mu, Real *te1, Real *metalIIfield, Real *metalIIfrac, int *imetalII, Real *s49_tot,
    int *maxlevel, int *distrad, int *diststep, int *distcells);

extern "C" void FORTRAN_NAME(star_feedback7)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *level,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *type, Real *justburn, int *ctype, Real *mbhradius);

/* adding distributed starmaker and feedback (from Norman+ 2014 and
   So+ 2014) */

extern "C" void FORTRAN_NAME(star_feedback10)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, Real *zfield1, Real *zfield2, int *idual, int *imetal, int *imulti_metals,
    hydro_method *imethod, Real *dt, Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1,
    Real *v1, Real *t1, Real *sn_param, Real *m_eject, Real *yield, int *distrad, int *diststep,
    int *distcells, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp,
    FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *type, Real *justburn);

extern "C" void FORTRAN_NAME(star_feedback_pn_snia)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v, Real *w,
    Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt, Real *r, Real *dx,
    FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1, Real *sn_param, Real *m_eject,
    Real *yield, int *distrad, int *diststep, int *distcells, int *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, int *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
    Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, int *type, Real *justburn, int *iPN,
    int *imetalSNIa, Real *metalSNIa);

extern "C" void FORTRAN_NAME(pop3_maker)(
    int *nx, int *ny, int *nz, Real *d, Real *dm, Real *h2d, Real *h2diss, Real *kph, Real *temp,
    Real *u, Real *v, Real *w, Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t,
    Real *z, int *procnum, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal, hydro_method *imethod, Real *h2crit,
    Real *metalcrit, Real *odthresh, Real *starmass, int *level, int *np, FLOAT *xp, FLOAT *yp,
    FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf,
    int *type, int *ctype, Real *justburn, int *iradtrans);

extern "C" void FORTRAN_NAME(cluster_maker)(
    int *nx, int *ny, int *nz, Real *formleft, Real *formright, Real *d, Real *dm, Real *temp,
    Real *u, Real *v, Real *w, Real *cooltime, Real *dt, Real *r, Real *metal, Real *dx, FLOAT *t,
    Real *z, int *procnum, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax, FLOAT *xstart,
    FLOAT *ystart, FLOAT *zstart, int *ibuff, int *imetal, hydro_method *imethod, int *imulti,
    Real *efficiency, Real *metalcrit, Real *odthresh, Real *lifetime, int *level, int *np,
    FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tdp, Real *tcp,
    Real *metalf, int *type, int *ctype, Real *justburn, int *iradtrans, int *imetalSNIa,
    Real *metalSNIa, Real *metalfSNIa);

int sink_maker(int *nx, int *ny, int *nz, int *size, Real *d, Real *u, Real *v, Real *w, Real *dt,
               Real *r, Real *dx, FLOAT *t, Real *z, int *procnum, Real *d1, Real *x1, Real *v1,
               Real *t1, int *nmax, FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff,
               int *imethod, Real *massthresh, int *level, int *np, FLOAT *xp, FLOAT *yp, FLOAT *zp,
               Real *up, Real *vp, Real *wp, Real *mp, Real *tcp, Real *tdp, int *type, int *npold,
               FLOAT *xpold, FLOAT *ypold, FLOAT *zpold, Real *upold, Real *vpold, Real *wpold,
               Real *mpold, Real *tcpold, Real *tdpold, int *typeold, int *ctype, Real *jlrefine,
               Real *temp, Real *JRCT);

int mbh_maker(int *nx, int *ny, int *nz, int *size, Real *d, Real *u, Real *v, Real *w, Real *dt,
              Real *r, Real *dx, FLOAT *t, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax,
              FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *level, int *np,
              FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tcp,
              Real *tdp, int *type, int *ctype);

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dststart3);

// declaring Geoffrey's Emissivity field prototype
#ifdef EMISSIVITY
int CalcEmiss(int *nx, int *ny, int *nz, Real *d, Real *dm, Real *te, Real *ge, Real *u, Real *v,
              Real *w, Real *metal, int *idual, int *imetal, hydro_method *imethod, Real *dt,
              Real *r, Real *dx, FLOAT *t, Real *z, Real *d1, Real *x1, Real *v1, Real *t1,
              Real *sn_param, Real *m_eject, Real *yield, int *nmax, FLOAT *xstart, FLOAT *ystart,
              FLOAT *zstart, int *ibuff, FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp,
              Real *wp, Real *mp, Real *tdp, Real *tcp, Real *metalf, Real *justburn,
              Real *EmissivityArray, Real dtLevelAbove);
#endif

int grid::StarParticleHandler(HierarchyEntry *SubgridPointer, int level, Real dtLevelAbove,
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
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }
    int SNColourNum = -1, MetalNum = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
        Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
    if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                   Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifyColourFields.\n");
    }

    std::int32_t cand_count = 0;
    std::vector<enzo::star::SubgridBox> sub_boxes;
    if (this->MakeStars || !StarFormationOncePerRootGridTimeStep) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      for (HierarchyEntry *Subgrid = SubgridPointer; Subgrid;
           Subgrid = Subgrid->NextGridThisLevel) {
        grid *sg = Subgrid->GridData;
        if (sg == NULL)
          continue;
        bool overlap = true;
        int ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
        for (int d = 0; d < 3; d++) {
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
      if (enzo::hydro::is_mhd(HydroMethod)) {
        fprm.f_bx = static_cast<std::int16_t>(B1Num);
        fprm.f_by = static_cast<std::int16_t>(B2Num);
        fprm.f_bz = static_cast<std::int16_t>(B3Num);
      }
      fprm.check_div = (StarMakerVelDivCrit != 0) ? 1 : 0;
      fprm.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      fprm.dual_energy = DualEnergyFormalism ? 1 : 0;
      fprm.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
      fprm.rho_thresh = StarMakerOverDensityThreshold;
      std::vector<enzo::star::StarCandidateCell> cands;
      cand_count = enzo::star::FilterStarCandidatesDevice(
          this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), fprm, sub_boxes, cands, true);
    }

    int n_color_fields = 0;
    for (int f = 0; f < NumberOfBaryonFields; ++f) {
      if ((FieldType[f] >= ElectronDensity && FieldType[f] <= ExtraType1) ||
          FieldType[f] == MetalSNIaDensity || FieldType[f] == MetalSNIIDensity) {
        ++n_color_fields;
      }
    }
    const bool dual_metal = (MetalNum != -1 && SNColourNum != -1);
    const bool can_create_on_gpu =
        this->IsStoreBackedParticleSlice() && NumberOfParticleAttributes >= 3 &&
        n_color_fields <= 24 && !dual_metal && EOSType == 0 && !GadgetEquilibriumCooling &&
        ProblemType != 60 && ProblemType != 61 &&
        !(ProblemType == 31 && this->_GalaxySimulationInitialization == 1) && MultiSpecies <= 1 &&
        StarMakerH2Crit == 0 && StarMakerThermalCrit == 0;

    const bool mctp_baryon_active = enzo::mctp::IsBaryonCycleActive();
    if ((cand_count == 0 || (can_create_on_gpu && !mctp_baryon_active)) && !dual_metal) {
      std::int32_t app_begin = 0;
      std::int32_t app_created = 0;
      enzo::particles::DeviceAppendRecordPOD *d_app_recs = nullptr;

      if (cand_count > 0) {
        Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
             VelocityUnits = 1;
        if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                     Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }

        enzo::star::NormalStarFormationParams sf_prm;
        sf_prm.dim0 = static_cast<std::int32_t>(GridDimension[0]);
        sf_prm.dim1 = static_cast<std::int32_t>(GridDimension[1]);
        sf_prm.dim2 = static_cast<std::int32_t>(GridDimension[2]);
        sf_prm.gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
        sf_prm.ge0 = static_cast<std::int32_t>(GridEndIndex[0]);
        sf_prm.gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
        sf_prm.ge1 = static_cast<std::int32_t>(GridEndIndex[1]);
        sf_prm.gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
        sf_prm.ge2 = static_cast<std::int32_t>(GridEndIndex[2]);
        sf_prm.xstart = CellLeftEdge[0][0];
        sf_prm.ystart = CellLeftEdge[1][0];
        sf_prm.zstart = CellLeftEdge[2][0];
        sf_prm.dx = Real(CellWidth[0][0]);
        sf_prm.time = Time;
        sf_prm.dt = StarFormationOncePerRootGridTimeStep ? TopGridTimeStep : dtFixed;
        sf_prm.d1 = DensityUnits;
        sf_prm.x1 = LengthUnits;
        sf_prm.v1 = VelocityUnits;
        sf_prm.t1 = TimeUnits;
        sf_prm.temp_units = TemperatureUnits;
        sf_prm.gamma = Gamma;
        sf_prm.mu = (ProblemType == 7) ? Real(1.0) : Mu;
        sf_prm.min_temp = (ProblemType == 7) ? tiny_number : Real(1.0);
        sf_prm.tiny_val = tiny_number;
        sf_prm.odthresh = StarMakerOverDensityThreshold;
        sf_prm.masseff = StarMakerMassEfficiency;
        sf_prm.smthresh = StarMakerMinimumMass;
        sf_prm.mintdyn = StarMakerMinimumDynamicalTime;
        sf_prm.level = static_cast<std::int32_t>(this->GetStoreGridLevel());
        sf_prm.local_grid_idx = static_cast<std::int32_t>(this->GetParticleStoreLocalGridIdx());
        sf_prm.star_type = PARTICLE_TYPE_STAR;
        sf_prm.hydro_method = static_cast<std::int32_t>(HydroMethod);
        sf_prm.dual_energy = static_cast<std::int32_t>(DualEnergyFormalism);
        sf_prm.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
        sf_prm.multi_species = static_cast<std::int32_t>(MultiSpecies);
        const int active_metal = (MetalNum != -1) ? MetalNum : SNColourNum;
        sf_prm.imetal = (active_metal != -1) ? 1 : 0;
        sf_prm.tindsf = static_cast<std::int32_t>(StarMakerTimeIndependentFormation);
        sf_prm.vel_div_crit = static_cast<std::int32_t>(StarMakerVelDivCrit);
        sf_prm.self_bound_crit = static_cast<std::int32_t>(StarMakerSelfBoundCrit);
        sf_prm.use_jeans = static_cast<std::int32_t>(StarMakerUseJeansMass);
        sf_prm.f_dens = static_cast<std::int16_t>(DensNum);
        sf_prm.f_te = static_cast<std::int16_t>(TENum);
        sf_prm.f_ge = static_cast<std::int16_t>(GENum);
        sf_prm.f_vx = static_cast<std::int16_t>(Vel1Num);
        sf_prm.f_vy = static_cast<std::int16_t>(Vel2Num);
        sf_prm.f_vz = static_cast<std::int16_t>(Vel3Num);
        if (enzo::hydro::is_mhd(HydroMethod)) {
          sf_prm.f_bx = static_cast<std::int16_t>(B1Num);
          sf_prm.f_by = static_cast<std::int16_t>(B2Num);
          sf_prm.f_bz = static_cast<std::int16_t>(B3Num);
        }
        sf_prm.f_metal = static_cast<std::int16_t>(active_metal);
        if (MultiSpecies > 0) {
          int DeN = 0, HIN = 0, HIIN = 0, HeIN = 0, HeIIN = 0, HeIIIN = 0;
          int HMN = 0, H2IN = 0, H2IIN = 0, DIN = 0, DIIN = 0, HDIN = 0;
          if (this->IdentifySpeciesFields(DeN, HIN, HIIN, HeIN, HeIIN, HeIIIN, HMN, H2IN, H2IIN,
                                          DIN, DIIN, HDIN) == FAIL) {
            ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
          }
          sf_prm.f_de = static_cast<std::int16_t>(DeN);
          sf_prm.f_hi = static_cast<std::int16_t>(HIN);
          sf_prm.f_hii = static_cast<std::int16_t>(HIIN);
          sf_prm.f_hei = static_cast<std::int16_t>(HeIN);
          sf_prm.f_heii = static_cast<std::int16_t>(HeIIN);
          sf_prm.f_heiii = static_cast<std::int16_t>(HeIIIN);
        }
        // Reproduce CPU ConvertColorFieldsToFractions() + star_maker2 +
        // ConvertColorFieldsFromFractions(), which scales every species/color/metal density
        // proportionally by rho_new / rho_old = (1 - starfraction) to preserve mass fractions.
        std::int32_t ndr = 0;
        for (int f = 0; f < NumberOfBaryonFields && ndr < 24; ++f) {
          if ((FieldType[f] >= ElectronDensity && FieldType[f] <= ExtraType1) ||
              FieldType[f] == MetalSNIaDensity || FieldType[f] == MetalSNIIDensity) {
            sf_prm.drain_fields[ndr++] = static_cast<std::int16_t>(f);
          }
        }
        sf_prm.n_drain_fields = ndr;

        const Real *d_dm_grav = nullptr;
        if (level <= MaximumGravityRefinementLevel && GravitatingMassFieldParticles != NULL) {
          this->RequireOnDevice(enzo::target::kGravMassParticles,
                                enzo::target::AccessMode::kReadOnly);
          d_dm_grav = this->GetDeviceGravitatingMassFieldParticles();
          sf_prm.dm_dim0 = static_cast<std::int32_t>(GravitatingMassFieldParticlesDimension[0]);
          sf_prm.dm_dim1 = static_cast<std::int32_t>(GravitatingMassFieldParticlesDimension[1]);
          sf_prm.dm_dim2 = static_cast<std::int32_t>(GravitatingMassFieldParticlesDimension[2]);
          sf_prm.dm_off0 = static_cast<std::int32_t>(
              enzo::nint((CellLeftEdge[0][0] - GravitatingMassFieldParticlesLeftEdge[0]) /
                         GravitatingMassFieldParticlesCellSize));
          sf_prm.dm_off1 = static_cast<std::int32_t>(
              enzo::nint((CellLeftEdge[1][0] - GravitatingMassFieldParticlesLeftEdge[1]) /
                         GravitatingMassFieldParticlesCellSize));
          sf_prm.dm_off2 = static_cast<std::int32_t>(
              enzo::nint((CellLeftEdge[2][0] - GravitatingMassFieldParticlesLeftEdge[2]) /
                         GravitatingMassFieldParticlesCellSize));
        }

        this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        std::int32_t *d_app_cnt = nullptr;
        int app_cap = 0;
        enzo::particles::RankParticleStore::instance().prepare_device_append_buffer(
            this->GetStoreGridLevel(), static_cast<int>(cand_count) + 16, d_app_recs, d_app_cnt,
            app_cap);
        app_created = enzo::star::RunNormalStarFormationDevice(
            this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), d_dm_grav, sf_prm, sub_boxes,
            d_app_recs, d_app_cnt, static_cast<std::int32_t>(app_cap), app_begin, true);
        if (app_created > 0) {
          this->MarkHasNewParticlesForIndex();
          NewStarScanDirty = true;
          StarParticlesDirty = true;
        }
      }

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
      const bool need_app_fb = STARFEED_METHOD(NORMAL_STAR) && app_created > 0;

      if (active_fb == 0 && !need_app_fb) {
        LCAPERF_STOP("grid_StarParticleHandler");
        return SUCCESS;
      }

      if (!mctp_baryon_active) {
        Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
             VelocityUnits = 1;
        if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                     Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        const std::uint32_t req_mask = (active_fb > 0)
                                           ? (enzo::target::kBaryons | enzo::target::kParticles)
                                           : enzo::target::kBaryons;
        this->RequireOnDevice(req_mask, enzo::target::AccessMode::kReadWrite);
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
        fb_prm.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
        const int active_metal = (MetalNum != -1) ? MetalNum : SNColourNum;
        fb_prm.imetal = (active_metal != -1) ? 1 : 0;
        fb_prm.crmodel = static_cast<std::int32_t>(CRModel);
        fb_prm.star_type = PARTICLE_TYPE_STAR;
        fb_prm.f_dens = static_cast<std::int16_t>(DensNum);
        fb_prm.f_te = static_cast<std::int16_t>(TENum);
        fb_prm.f_ge = static_cast<std::int16_t>(GENum);
        fb_prm.f_vx = static_cast<std::int16_t>(Vel1Num);
        fb_prm.f_vy = static_cast<std::int16_t>(Vel2Num);
        fb_prm.f_vz = static_cast<std::int16_t>(Vel3Num);
        if (enzo::hydro::is_mhd(HydroMethod)) {
          fb_prm.f_bx = static_cast<std::int16_t>(B1Num);
          fb_prm.f_by = static_cast<std::int16_t>(B2Num);
          fb_prm.f_bz = static_cast<std::int16_t>(B3Num);
        }
        fb_prm.f_metal = static_cast<std::int16_t>(active_metal);
        if (CRModel) {
          const int crn = FindField(CRDensity, FieldType, NumberOfBaryonFields);
          fb_prm.f_cr = static_cast<std::int16_t>(crn);
        }
        std::int32_t nsc = 0;
        for (int f = 0; f < NumberOfBaryonFields && nsc < 20; f++) {
          if (f == active_metal)
            continue;
          if ((FieldType[f] >= ElectronDensity && FieldType[f] <= ExtraType1) ||
              FieldType[f] == MetalSNIaDensity || FieldType[f] == MetalSNIIDensity) {
            fb_prm.scale_fields[nsc++] = static_cast<std::int16_t>(f);
          }
        }
        fb_prm.n_scale_fields = nsc;

        Real gpu_justburn = Real(0.0);
        if (active_fb > 0) {
          const Real *d_pattr2 =
              (NumberOfParticleAttributes >= 3) ? this->GetDeviceParticleAttribute(2) : nullptr;
          gpu_justburn += enzo::star::RunNormalStarFeedbackDevice(
              this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(),
              this->GetDeviceParticlePosition(0), this->GetDeviceParticlePosition(1),
              this->GetDeviceParticlePosition(2), this->GetDeviceParticleVelocity(0),
              this->GetDeviceParticleVelocity(1), this->GetDeviceParticleVelocity(2),
              this->GetDeviceParticleMass(), this->GetDeviceParticleType(),
              this->GetDeviceParticleAttribute(0), this->GetDeviceParticleAttribute(1), d_pattr2,
              static_cast<std::int32_t>(NumberOfParticles), fb_prm, true);
        }
        if (need_app_fb) {
          gpu_justburn += enzo::star::RunNormalStarFeedbackAppendedDevice(
              this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), d_app_recs, app_begin,
              app_begin + app_created, fb_prm, true);
        }
        if (gpu_justburn != Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic
#endif
          RadiationData.IntegratedStarFormation += gpu_justburn;
        }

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
  const int pop3_cluster_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
  bool gpu_pop3_cluster_only = enzo::target::gpu_active() && (GridRank == 3) &&
                               (StarParticleCreation != 0) &&
                               ((StarParticleCreation & ~pop3_cluster_mask) == 0) &&
                               ((StarParticleFeedback & ~pop3_cluster_mask) == 0) &&
                               (StarMakerTypeIaSNe == 0) && (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    gpu_pop3_cluster_only = false;
#endif
  if (gpu_pop3_cluster_only) {
    LCAPERF_START("grid_StarParticleHandler");
    if (StarParticleCreation == (1 << STAR_CLUSTER)) {
      for (int d = 0; d < MAX_DIMENSION; d++) {
        if (StarClusterRegionLeftEdge[d] >= GridRightEdge[d] ||
            StarClusterRegionRightEdge[d] <= GridLeftEdge[d]) {
          LCAPERF_STOP("grid_StarParticleHandler");
          return SUCCESS;
        }
      }
    }

    std::int32_t cand_count = 0;
    if (this->MakeStars || !StarFormationOncePerRootGridTimeStep) {
      int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
      int B1Num = 0, B2Num = 0, B3Num = 0;
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }

      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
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
        int ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
        for (int d = 0; d < 3; d++) {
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
      fprm.check_div = (StarMakerVelDivCrit != 0) ? 1 : 0;
      fprm.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      fprm.dual_energy = DualEnergyFormalism ? 1 : 0;
      fprm.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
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

  int dim, i, j, k, index, size, GhostZones = NumberOfGhostZones;
  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  int CRNum = 0;

  /* Find Multi-species fields. */
  int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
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

  enzo::ctx::PhysicsContextOptions ctx_opts;
  ctx_opts.include_hydro = true;
  ctx_opts.include_mhd = true;
  ctx_opts.include_cr = true;
  ctx_opts.include_colours = true;
  ctx_opts.include_units = true;
  const auto ctx = this->BuildPhysicsContext(ctx_opts);
  enzo::ScratchScope scratch;

  size = ctx.size;

  /* Find fields: density, total energy, velocity1-3. */

  this->DebugCheck("StarParticleHandler");
  DensNum = ctx.hydro.Dens;
  GENum = ctx.hydro.GE;
  TENum = ctx.hydro.TE;
  Vel1Num = ctx.hydro.Vel1;
  Vel2Num = ctx.hydro.Vel2;
  Vel3Num = ctx.hydro.Vel3;
  B1Num = ctx.mhd.B1;
  B2Num = ctx.mhd.B2;
  B3Num = ctx.mhd.B3;
  CRNum = ctx.hydro.CR;

  /* Expose magnetic field pointers for MHD star makers; magnetic energy is
     stripped from TENum only after ComputeTemperatureField and
     ComputeCoolingTime complete so neither double-subtracts 0.5*B^2/rho, and
     restored unconditionally after all star_maker* and star_feedback* calls
     so density updates keep volumetric 0.5*B^2 fixed. */

  const bool is_mhd = (!enzo::eos::is_zeus_hydro()) && enzo::eos::is_mhd_active();
  Real *Bfieldx = NULL, *Bfieldy = NULL, *Bfieldz = NULL;
  if (is_mhd) {
    Bfieldx = BaryonField[B1Num];
    Bfieldy = BaryonField[B2Num];
    Bfieldz = BaryonField[B3Num];
  }
  bool mhd_energy_stripped = false;
  auto strip_mhd_energy = [&]() {
    if (is_mhd && !mhd_energy_stripped) {
      for (int n = 0; n < size; n++) {
        BaryonField[TENum][n] -=
            enzo::eos::magnetic_specific(BaryonField[DensNum][n], BaryonField[B1Num][n],
                                         BaryonField[B2Num][n], BaryonField[B3Num][n], true);
      }
      mhd_energy_stripped = true;
    }
  };

  if (MultiSpecies > 1) {
    H2INum = FindField(H2IDensity, FieldType, NumberOfBaryonFields);
    H2IINum = FindField(H2IIDensity, FieldType, NumberOfBaryonFields);
  } else {
    // set to total density so passing BaryonField[H2INum] to maker 2 is ok
    H2INum = DensNum;
    H2IINum = DensNum;
  }

  /* Find metallicity field and set flag. */

  int MetalNum = ctx.colours.Metal;
  int MetalIaNum = ctx.colours.MetalIa;
  int MetalIINum = ctx.colours.MetalII;

  /* Set variables to type defines to pass to FORTRAN routines */

  int NormalStarType = PARTICLE_TYPE_STAR;
  int SinkParticleType = PARTICLE_TYPE_MUST_REFINE;
  int SingleStarType = PARTICLE_TYPE_SINGLE_STAR;
  int StarClusterType = PARTICLE_TYPE_CLUSTER;
  int MBHParticleType = PARTICLE_TYPE_MBH;
  int ColorStar = PARTICLE_TYPE_COLOR_STAR;
  int SimpleSource = PARTICLE_TYPE_SIMPLE_SOURCE;

  /* Compute the redshift. */

  Real zred = 1.0 * (1.0 + InitialRedshift) / ctx.units.a - 1.0;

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
          int active_cnt = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(inner_nt) schedule(static) reduction(+ : active_cnt)
#endif
          for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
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

  Real *temperature = NULL;
  if (need_temp_and_dm) {
    temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
    this->ComputeTemperatureField(temperature);
  }

  /* Get the dark matter field in a usable size for star_maker. */

  Real *dmfield = NULL;
  if (need_temp_and_dm) {
    dmfield = scratch.alloc<Real>(static_cast<std::size_t>(size));
    this->CopyDarkMatterFieldForSubgrid(level, dmfield);
  }

  /* Convert the species densities into fractional densities (i.e. divide
     by total baryonic density).  At the end we will multiply by the new
     density so that species fractions are maintained. */

  this->ConvertColorFieldsToFractions();

  /* If creating primordial stars, make a total H2 density field */

  Real *h2field = NULL;
  int kdissH2INum = 0, kphHINum = 0;
  if (STARMAKE_METHOD(POP3_STAR)) {
    h2field = scratch.alloc<Real>(static_cast<std::size_t>(size));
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

  int MetallicityField = FALSE;
  Real *MetalPointer = this->ResolveTotalMetalField(size, ctx.colours, scratch, MetallicityField);

  /* Set the units. */

  Real DensityUnits = ctx.units.DensityUnits;
  Real LengthUnits = ctx.units.LengthUnits;
  Real TemperatureUnits = ctx.units.TemperatureUnits;
  Real TimeUnits = ctx.units.TimeUnits;
  Real VelocityUnits = ctx.units.VelocityUnits;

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

  const bool track_mctp = enzo::mctp::IsBaryonCycleActive();
  int mctp_num_newborn = 0;
  std::vector<enzo::mctp::LocalCellSinkClaim> mctp_captures;
  std::vector<enzo::mctp::LocalStencilSourceEvent> mctp_releases;
  std::vector<enzo::mctp::LocalSameGridMerger> mctp_mergers;

  /* ------------------------------------------------------------------- */
  /* 1) StarParticle creation. */

  //  if (StarParticleCreation > 0 && level == MaximumRefinementLevel) {
  if (run_creation) {
    Real *mctp_rho_pre = nullptr;
    std::unordered_map<PINT, Real> mctp_old_pmass;
    struct OldSinkSnap {
      Coord pos[3];
    };
    std::unordered_map<PINT, OldSinkSnap> mctp_old_sinks;
    if (track_mctp && size > 0) {
      mctp_rho_pre = scratch.alloc<Real>(static_cast<std::size_t>(size));
      std::copy(BaryonField[DensNum], BaryonField[DensNum] + size, mctp_rho_pre);
      for (int n = 0; n < NumberOfParticles; ++n) {
        const PINT pid = ParticleNumber[n];
        if (pid >= 0 && pid != INT_UNDEFINED && ParticleMass[n] > static_cast<Real>(0)) {
          mctp_old_pmass[pid] = ParticleMass[n];
          if (ParticleType[n] == SinkParticleType) {
            OldSinkSnap snap{};
            for (int d = 0; d < GridRank && d < 3; ++d) {
              snap.pos[d] = ParticlePosition[d][n];
            }
            mctp_old_sinks[pid] = snap;
          }
        }
      }
    }

    /* Generate a fake grid to keep the particles in. */

    grid *tg = new grid;
    tg->GridRank = GridRank;
    tg->ProcessorNumber = ProcessorNumber;

    /* Allocate space for new particles. */

    int MaximumNumberOfNewParticles = int(0.25 * Real(size)) + 5;
    tg->AllocateNewParticles(MaximumNumberOfNewParticles);

    /* Compute the cooling time before stripping magnetic energy. */

    Real *cooling_time = scratch.alloc<Real>(static_cast<std::size_t>(size));
    this->ComputeCoolingTime(cooling_time);

    strip_mhd_energy();

    /* Call FORTRAN routine to do the actual work. */

    int NumberOfNewParticlesSoFar = 0;
    int NumberOfNewParticles = 0;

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
          &StarMakerTypeIaSNe, (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL,
          tg->ParticleAttribute[3]);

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

      Real *metal_arg = (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer;
      Real *zfield1_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 1] : NULL;
      Real *zfield2_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 2] : NULL;

      FORTRAN_NAME(star_maker3mom)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], metal_arg, zfield1_arg,
          zfield2_arg, &CellWidthTemp, &Time, &zred, &MyProcessorNumber, &DensityUnits,
          &LengthUnits, &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles, CellLeftEdge[0],
          CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField, &HydroMethod,
          &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold, &StarMakerMassEfficiency,
          &StarMakerMinimumMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
          &StarMakerTypeIaSNe, (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL,
          tg->ParticleAttribute[3], &StarMakerExplosionDelayTime);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    if (STARMAKE_METHOD(UNIGRID_STAR)) {
      //---- UNIGRID ALGORITHM (NO JEANS MASS)

      NumberOfNewParticlesSoFar = NumberOfNewParticles;

      Real *metal_arg = (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer;
      Real *zfield1_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 1] : NULL;
      Real *zfield2_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 2] : NULL;

      FORTRAN_NAME(star_maker3)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], metal_arg, zfield1_arg,
          zfield2_arg, &CellWidthTemp, &Time, &zred, &MyProcessorNumber, &DensityUnits,
          &LengthUnits, &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles, CellLeftEdge[0],
          CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField, &HydroMethod,
          &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold, &StarMakerMassEfficiency,
          &StarMakerMinimumMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
          &StarMakerTypeIaSNe, (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL,
          tg->ParticleAttribute[3]);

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
          &StarMakerTypeIaSNe, (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL,
          tg->ParticleAttribute[3]);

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

      pop3_color_maker_host(
          GridDimension[0], GridDimension[1], GridDimension[2], BaryonField[DensNum],
          BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          BaryonField[NumberOfBaryonFields], CellWidthTemp, Time, DensityUnits, LengthUnits,
          MaximumNumberOfNewParticles, CellLeftEdge[0][0], CellLeftEdge[1][0], CellLeftEdge[2][0],
          GhostZones, HydroMethod, PopIIIColorDensityThreshold, NumberOfNewParticles,
          tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
          tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2],
          tg->ParticleMass, tg->ParticleAttribute[2], tg->ParticleType, ColorStar);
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
       &justburn, &RadiativeTransfer, &StarMakerTypeIaSNe,
       (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL, tg->ParticleAttribute[3]);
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

        int metalII = 3 + StarMakerTypeIaSNe;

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
            &StarMakerTypeIaSNe, (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL,
            tg->ParticleAttribute[3], &StarMakerTypeIISNeMetalField,
            (MetalIINum >= 0) ? BaryonField[MetalIINum] : NULL, tg->ParticleAttribute[metalII],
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
          &MBHParticleType, &MBHTurnOffStarFormation, &StarMakerTypeIaSNe,
          (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL, tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
    }

    if (STARMAKE_METHOD(SPRINGEL_HERNQUIST_STAR)) {
      //---- Springel & Hernquist 2003 SF algorithm

      enzo::ScratchScope sh_scratch;
      Real *coolingrate = sh_scratch.alloc<Real>(static_cast<std::size_t>(size));
      for (int coolindex = 0; coolindex < size; coolindex++) {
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
          &RefineRegionRightEdge[2], &StarMakerTypeIaSNe,
          (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL, tg->ParticleAttribute[3]);

      for (i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = NormalStarType;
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

      Real *metal_arg = (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer;
      Real *zfield1_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 1] : NULL;
      Real *zfield2_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 2] : NULL;

      FORTRAN_NAME(star_maker10)(
          GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
          temperature, BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num],
          cooling_time, &dtFixed, BaryonField[NumberOfBaryonFields], metal_arg, zfield1_arg,
          zfield2_arg, &CellWidthTemp, &Time, &zred, &MyProcessorNumber, &DensityUnits,
          &LengthUnits, &VelocityUnits, &TimeUnits, &MaximumNumberOfNewParticles, CellLeftEdge[0],
          CellLeftEdge[1], CellLeftEdge[2], &GhostZones, &MetallicityField, &HydroMethod,
          &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold, &StarMakerMassEfficiency,
          &StarMakerMinimumMass, &level, &NumberOfNewParticles, tg->ParticlePosition[0],
          tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
          tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
          tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2]);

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

      int ihydro = (int)HydroMethod;
      Real SinkParticleMassThreshold = huge_number;
      Real JeansLengthRefinement = FLOAT_UNDEFINED;
      for (int method = 0; method < MAX_FLAGGING_METHODS; method++) {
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

      for (int n = 0; n < NumberOfParticles; n++)
        if (ParticleType[n] == SinkParticleType && ParticleMass[n] == FLOAT_UNDEFINED) {
          if (track_mctp && ParticleNumber[n] >= 0 && ParticleNumber[n] != INT_UNDEFINED) {
            Coord loser_pos[3] = {Coord(0), Coord(0), Coord(0)};
            const auto sit = mctp_old_sinks.find(ParticleNumber[n]);
            for (int d = 0; d < GridRank && d < 3; ++d) {
              loser_pos[d] =
                  (sit != mctp_old_sinks.end()) ? sit->second.pos[d] : ParticlePosition[d][n];
            }
            double best_d2 = 1.0e300;
            int best_m = -1;
            for (int m = 0; m < NumberOfParticles; ++m) {
              if (m == n || ParticleType[m] != SinkParticleType ||
                  ParticleMass[m] == FLOAT_UNDEFINED || ParticleNumber[m] < 0 ||
                  ParticleNumber[m] == INT_UNDEFINED) {
                continue;
              }
              double d2 = 0.0;
              for (int d = 0; d < GridRank && d < 3; ++d) {
                const double dd = static_cast<double>(ParticlePosition[d][m] - loser_pos[d]);
                d2 += dd * dd;
              }
              if (d2 < best_d2) {
                best_d2 = d2;
                best_m = m;
              }
            }
            if (best_m >= 0) {
              enzo::mctp::LocalSameGridMerger mg{};
              mg.loser_id = ParticleNumber[n];
              mg.winner_id = ParticleNumber[best_m];
              for (int d = 0; d < GridRank && d < 3; ++d) {
                mg.winner_pos[d] = ParticlePosition[d][best_m];
              }
              mctp_mergers.push_back(mg);
            }
          }
#ifdef _OPENMP
#pragma omp atomic
#endif
          NumberOfStarParticles--;
        }

      this->CompactMarkedParticles();

    }  // ENDIF sinks

    if (track_mctp && mctp_rho_pre != nullptr) {
      struct ReceptorInfo {
        PINT existing_id;
        int newborn_ord;
        int host_cell;
        Real delta_mass;
        Coord pos[3];
      };
      std::vector<ReceptorInfo> receptors;
      auto &mctp_store = enzo::mctp::RankMCTracerStore::instance();

      for (int n = 0; n < NumberOfParticles; ++n) {
        const PINT pid = ParticleNumber[n];
        if (pid < 0 || pid == INT_UNDEFINED || !(ParticleMass[n] > static_cast<Real>(0))) {
          continue;
        }
        auto it = mctp_old_pmass.find(pid);
        const Real prev_m = (it != mctp_old_pmass.end()) ? it->second : ParticleMass[n];
        const Real dm = ParticleMass[n] - prev_m;
        if (dm > static_cast<Real>(10.0 * tiny_number)) {
          ReceptorInfo ri{};
          ri.existing_id = pid;
          ri.newborn_ord = -1;
          for (int d = 0; d < GridRank && d < 3; ++d) {
            ri.pos[d] = ParticlePosition[d][n];
          }
          ri.host_cell = mctp_store.resolve_active_cell_index(this, ri.pos);
          ri.delta_mass = dm;
          receptors.push_back(ri);
        }
      }
      for (int nb = 0; nb < NumberOfNewParticles; ++nb) {
        if (!(tg->ParticleMass[nb] > static_cast<Real>(10.0 * tiny_number))) {
          continue;
        }
        ReceptorInfo ri{};
        ri.existing_id = -1;
        ri.newborn_ord = nb;
        for (int d = 0; d < GridRank && d < 3; ++d) {
          ri.pos[d] = tg->ParticlePosition[d][nb];
        }
        ri.host_cell = mctp_store.resolve_active_cell_index(this, ri.pos);
        ri.delta_mass = tg->ParticleMass[nb];
        receptors.push_back(ri);
      }

      if (!receptors.empty()) {
        std::unordered_map<int, std::vector<std::size_t>> cell_receptors;
        for (std::size_t ri = 0; ri < receptors.size(); ++ri) {
          if (receptors[ri].host_cell >= 0) {
            cell_receptors[receptors[ri].host_cell].push_back(ri);
          }
        }
        const Real *post_rho = BaryonField[DensNum];
        const int k_hi = (GridRank >= 3) ? GridEndIndex[2] : 0;
        const int k_lo = (GridRank >= 3) ? GridStartIndex[2] : 0;
        const int j_hi = (GridRank >= 2) ? GridEndIndex[1] : 0;
        const int j_lo = (GridRank >= 2) ? GridStartIndex[1] : 0;
        for (int ck = k_lo; ck <= k_hi; ++ck) {
          for (int cj = j_lo; cj <= j_hi; ++cj) {
            for (int ci = GridStartIndex[0]; ci <= GridEndIndex[0]; ++ci) {
              const int cidx = (ck * GridDimension[1] + cj) * GridDimension[0] + ci;
              const Real actual_drho = mctp_rho_pre[cidx] - post_rho[cidx];
              if (!(actual_drho > static_cast<Real>(10.0 * tiny_number))) {
                continue;
              }
              auto cit = cell_receptors.find(cidx);
              if (cit != cell_receptors.end() && !cit->second.empty()) {
                double sum_dm = 0.0;
                for (std::size_t ri : cit->second) {
                  sum_dm += static_cast<double>(receptors[ri].delta_mass);
                }
                if (sum_dm > 0.0) {
                  for (std::size_t ri : cit->second) {
                    const auto &rec = receptors[ri];
                    enzo::mctp::LocalCellSinkClaim cl{};
                    cl.cell_idx = cidx;
                    cl.rho_pre = mctp_rho_pre[cidx];
                    cl.drained_drho =
                        static_cast<Real>(static_cast<double>(actual_drho) *
                                          (static_cast<double>(rec.delta_mass) / sum_dm));
                    cl.existing_carrier_id = rec.existing_id;
                    cl.newborn_ordinal = rec.newborn_ord;
                    for (int d = 0; d < 3; ++d) {
                      cl.carrier_pos[d] = rec.pos[d];
                    }
                    mctp_captures.push_back(cl);
                  }
                }
              } else {
                Coord cpos[3];
                mctp_store.resolve_cell_center(this, cidx, cpos);
                double best_d2 = 1.0e300;
                std::size_t best_ri = 0;
                for (std::size_t ri = 0; ri < receptors.size(); ++ri) {
                  double d2 = 0.0;
                  for (int d = 0; d < GridRank && d < 3; ++d) {
                    const double dd = static_cast<double>(receptors[ri].pos[d] - cpos[d]);
                    d2 += dd * dd;
                  }
                  if (d2 < best_d2) {
                    best_d2 = d2;
                    best_ri = ri;
                  }
                }
                const auto &rec = receptors[best_ri];
                enzo::mctp::LocalCellSinkClaim cl{};
                cl.cell_idx = cidx;
                cl.rho_pre = mctp_rho_pre[cidx];
                cl.drained_drho = actual_drho;
                cl.existing_carrier_id = rec.existing_id;
                cl.newborn_ordinal = rec.newborn_ord;
                for (int d = 0; d < 3; ++d) {
                  cl.carrier_pos[d] = rec.pos[d];
                }
                mctp_captures.push_back(cl);
              }
            }
          }
        }
      }
    }

    /* If not set in the above routine, then set the metal fraction to zero. */

    int NoMetallicityAttribute = STARMAKE_METHOD(SINK_PARTICLE);
    if ((MetallicityField == FALSE || NoMetallicityAttribute) && NumberOfParticleAttributes > 2)
      for (i = 0; i < NumberOfNewParticles; i++)
        tg->ParticleAttribute[2][i] = 0.0;

    /* Move any new particles into their new homes. */

    if (NumberOfNewParticles > 0) {
      if (debug)
        enzo::print("Grid_StarParticleHandler: New StarParticles = {}\n", NumberOfNewParticles);

      /* Set the particle numbers.  The correct indices will be assigned in 
	 CommunicationUpdateStarParticleCount in StarParticleFinalize later.*/

      for (i = 0; i < NumberOfNewParticles; i++)
        tg->ParticleNumber[i] = INT_UNDEFINED;

      /* Move Particles into this grid (set cell size) using the fake grid. */

      mctp_num_newborn = NumberOfNewParticles;
      tg->NumberOfParticles = NumberOfNewParticles;
      if (enzo_omp::in_parallel() && this->IsStoreBackedParticleSlice() &&
          STARFEED_METHOD(NORMAL_STAR)) {
        std::vector<Real> tg_pre_fb_m;
        if (track_mctp) {
          tg_pre_fb_m.assign(tg->ParticleMass, tg->ParticleMass + NumberOfNewParticles);
        }
        strip_mhd_energy();
        Real tg_justburn = Real(0.0);
        FORTRAN_NAME(star_feedback2)(
            GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
            BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
            BaryonField[Vel3Num], MetalPointer, &DualEnergyFormalism, &MetallicityField,
            &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred,
            &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
            &StarMassEjectionFraction, &StarMetalYield, &StarFeedbackDistRadius,
            &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells, &NumberOfNewParticles,
            CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones, tg->ParticlePosition[0],
            tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
            tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
            tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
            tg->ParticleType, &tg_justburn, &CRModel, &CRFeedback,
            (CRModel ? BaryonField[CRNum] : NULL));
        justburn += tg_justburn;
        if (track_mctp) {
          for (int nb = 0; nb < NumberOfNewParticles; ++nb) {
            const Real dm = tg_pre_fb_m[static_cast<std::size_t>(nb)] - tg->ParticleMass[nb];
            if (tg_pre_fb_m[static_cast<std::size_t>(nb)] > static_cast<Real>(0) &&
                dm > static_cast<Real>(tiny_number)) {
              enzo::mctp::LocalStencilSourceEvent rev{};
              rev.existing_carrier_id = -1;
              rev.newborn_ordinal = nb;
              rev.pre_mass = tg_pre_fb_m[static_cast<std::size_t>(nb)];
              rev.ejected_mass = dm;
              for (int d = 0; d < GridRank && d < 3; ++d) {
                rev.center_ijk[d] = static_cast<int>(
                    (tg->ParticlePosition[d][nb] - CellLeftEdge[d][0]) / CellWidth[d][0]);
              }
              rev.dist_rad = std::max(0, StarFeedbackDistRadius);
              rev.dist_step = std::max(0, StarFeedbackDistCellStep);
              mctp_releases.push_back(rev);
            }
          }
        }
      }
      for (dim = 0; dim < GridRank; dim++) {
        tg->CellWidth[dim] = new FLOAT[1];
        tg->CellWidth[dim][0] = CellWidth[dim][0];
      }
      this->IngestNewParticlesFromTempGrid(tg);
      this->MarkHasNewParticlesForIndex();

    }  // end: if (NumberOfNewParticles > 0)

    /* Clean up and keep it quiet. */

    delete tg;  // temporary grid

    //    if (debug) printf("StarParticle: end\n");
  }

  /* Ensure magnetic energy is stripped before feedback routines modify density
     even when StarParticleCreation == 0. */
  strip_mhd_energy();
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0) {
    /* where values of the emissivity field is calculated */

    int EtaNum = FindField(Emissivity0, FieldType, NumberOfBaryonFields);
    if (EtaNum >= 0) {
      CalcEmiss(GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
                BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
                BaryonField[Vel3Num], (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer,
                &DualEnergyFormalism, &MetallicityField, &HydroMethod, &dtFixed,
                BaryonField[NumberOfBaryonFields], &CellWidthTemp, &Time, &zred, &DensityUnits,
                &LengthUnits, &VelocityUnits, &TimeUnits, &StarEnergyToThermalFeedback,
                &StarMassEjectionFraction, &StarMetalYield, &NumberOfParticles, CellLeftEdge[0],
                CellLeftEdge[1], CellLeftEdge[2], &GhostZones, ParticlePosition[0],
                ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0], ParticleVelocity[1],
                ParticleVelocity[2], ParticleMass, ParticleAttribute[1], ParticleAttribute[0],
                ParticleAttribute[2], &justburn, BaryonField[EtaNum], dtLevelAbove);
    }
  }
#endif

  /* ------------------------------------------------------------------- */
  /* 2) StarParticle feedback. */

  Real *mctp_fb_pre_mass = nullptr;
  int *mctp_ssn_expl = nullptr;
  if (track_mctp && NumberOfParticles > 0) {
    mctp_fb_pre_mass = scratch.alloc<Real>(static_cast<std::size_t>(NumberOfParticles));
    mctp_ssn_expl = scratch.alloc_zeroed<int>(static_cast<std::size_t>(NumberOfParticles));
    std::copy(ParticleMass, ParticleMass + NumberOfParticles, mctp_fb_pre_mass);
  }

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
    enzo::ScratchScope mom_scratch;
    Real *mu_field = mom_scratch.alloc<Real>(static_cast<std::size_t>(size));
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

    Real *metal_arg = (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer;
    Real *zfield1_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 1] : NULL;
    Real *zfield2_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 2] : NULL;

    FORTRAN_NAME(star_feedback3mom)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], mu_field,
        dmfield, BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], metal_arg, zfield1_arg, zfield2_arg, &DualEnergyFormalism,
        &MetallicityField, &MultiMetals, &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields],
        &CellWidthTemp, &Time, &zred, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &NumberOfParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones,
        ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0],
        ParticleVelocity[1], ParticleVelocity[2], ParticleMass, ParticleAttribute[1],
        ParticleAttribute[0], ParticleAttribute[2], ParticleType, &justburn,
        &StarFeedbackKineticFraction, &StarMakerExplosionDelayTime);

  }  // end: if UNIGRID_STAR

  if (STARFEED_METHOD(UNIGRID_STAR)) {
    //---- UNIGRID (NON-JEANS MASS) VERSION

    Real *metal_arg = (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer;
    Real *zfield1_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 1] : NULL;
    Real *zfield2_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 2] : NULL;

    FORTRAN_NAME(star_feedback3)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], metal_arg, zfield1_arg, zfield2_arg, &DualEnergyFormalism,
        &MetallicityField, &MultiMetals, &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields],
        &CellWidthTemp, &Time, &zred, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
        &NumberOfParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones,
        ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0],
        ParticleVelocity[1], ParticleVelocity[2], ParticleMass, ParticleAttribute[1],
        ParticleAttribute[0], ParticleAttribute[2], ParticleType, &justburn, &CRModel, &CRFeedback,
        (CRModel ? BaryonField[CRNum] : NULL));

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
    int xindex, yindex, zindex;
    for (i = 0; i < NumberOfParticles; i++) {
      xindex = (int)((ParticlePosition[0][i] - CellLeftEdge[0][0]) / CellWidthTemp);
      yindex = (int)((ParticlePosition[1][i] - CellLeftEdge[1][0]) / CellWidthTemp);
      zindex = (int)((ParticlePosition[2][i] - CellLeftEdge[2][0]) / CellWidthTemp);

      if (xindex < 0 || xindex > GridDimension[0] || yindex < 0 || yindex > GridDimension[1] ||
          zindex < 0 || zindex > GridDimension[2])
        enzo::print(stdout,
                    "particle out of grid (C level); xind, yind, zind, level = {}, {}, {}, {}\n",
                    xindex, yindex, zindex, level);
    }
#endif

    //----  Truly stochastic star formation and Supernovae.

    enzo::ScratchScope ssn_scratch;
    const std::size_t npart_s = static_cast<std::size_t>(NumberOfParticles);
    int *explosionFlag = ssn_scratch.alloc_zeroed<int>(npart_s);
    int *willExplode = ssn_scratch.alloc_zeroed<int>(npart_s);
    Real *soonestExplosion = ssn_scratch.alloc_zeroed<Real>(npart_s);
    Real *s49_tot = ssn_scratch.alloc_zeroed<Real>(npart_s);
    std::uint64_t rand_int;
    const Real year = static_cast<Real>(enzo::phys::yr_s);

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
            int k = 0;
            Real p = 1.0;
            while (p > L) {
              ++k;
              rand_int = mt_random();
              Real u = Real(rand_int % 32768) / 32768.0;
              p *= u;
            }
            // Now k-1 ~ Pois(lambda)
            int number_of_sn = k - 1;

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
              for (int kk = 0; kk < number_of_sn; ++kk) {
                // Draw the delay time for this SN event.
                rand_int = mt_random();
                Real x = Real(rand_int % 32768) / 32768.0;
                Real delayTime = p_delay[0] + p_delay[1] * x + p_delay[2] * x * x +
                                 p_delay[3] * x * x * x + p_delay[4] * x * x * x * x +
                                 p_delay[5] * x * x * x * x * x;  // in years.

                // Convert the delay time to a progenitor mass.
                Real td7 = delayTime * 1e-7;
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
                  s49_tot[i] +=
                      enzo::star::LookupParravanoS49(progenitor_mass);  // in 10^49 photons s^-1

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

    int metalII = 3 + StarMakerTypeIaSNe;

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
        soonestExplosion, &Mu, &TemperatureUnits,
        (MetalIINum >= 0) ? BaryonField[MetalIINum] : NULL, ParticleAttribute[metalII],
        &StarMakerTypeIISNeMetalField, s49_tot, &MaximumRefinementLevel, &StarFeedbackDistRadius,
        &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells);
    if (track_mctp && mctp_ssn_expl != nullptr) {
      for (int sp = 0; sp < NumberOfParticles; ++sp) {
        if (explosionFlag[sp] > 0) {
          mctp_ssn_expl[sp] = explosionFlag[sp];
        }
      }
    }
  }

  if (STARFEED_METHOD(INSTANT_STAR)) {
    // check whether the particles are correctly located in grids
    // Ji-hoon Kim in Nov.2009

#define NO_PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK
    int xindex, yindex, zindex;
    for (i = 0; i < NumberOfParticles; i++) {
      xindex = (int)((ParticlePosition[0][i] - CellLeftEdge[0][0]) / CellWidthTemp);
      yindex = (int)((ParticlePosition[1][i] - CellLeftEdge[1][0]) / CellWidthTemp);
      zindex = (int)((ParticlePosition[2][i] - CellLeftEdge[2][0]) / CellWidthTemp);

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
    Real *metal_arg = (MetalNum >= 0) ? BaryonField[MetalNum] : MetalPointer;
    Real *zfield1_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 1] : NULL;
    Real *zfield2_arg = (MultiMetals && MetalNum >= 0) ? BaryonField[MetalNum + 2] : NULL;

    FORTRAN_NAME(star_feedback10)(
        GridDimension, GridDimension + 1, GridDimension + 2, BaryonField[DensNum], dmfield,
        BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], metal_arg, zfield1_arg, zfield2_arg, &DualEnergyFormalism,
        &MetallicityField, &MultiMetals, &HydroMethod, &dtFixed, BaryonField[NumberOfBaryonFields],
        &CellWidthTemp, &Time, &zred, &DensityUnits, &LengthUnits, &VelocityUnits, &TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
        &NumberOfParticles, CellLeftEdge[0], CellLeftEdge[1], CellLeftEdge[2], &GhostZones,
        ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], ParticleVelocity[0],
        ParticleVelocity[1], ParticleVelocity[2], ParticleMass, ParticleAttribute[1],
        ParticleAttribute[0], ParticleAttribute[2], ParticleType, &justburn);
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
        (MetalIaNum >= 0) ? BaryonField[MetalIaNum] : NULL);
  }

  if (track_mctp && mctp_fb_pre_mass != nullptr && NumberOfParticles > 0) {
    double cell_vol_code = 1.0;
    for (int d = 0; d < GridRank && d < 3; ++d) {
      cell_vol_code *= static_cast<double>(CellWidth[d][0]);
    }
    int fb_rad = 0;
    int fb_step = 0;
    if (STARFEED_METHOD(MOM_STAR)) {
      fb_rad = 1;
      fb_step = 3;
    } else if (STARFEED_METHOD(NORMAL_STAR) || STARFEED_METHOD(UNIGRID_STAR) ||
               STARFEED_METHOD(DISTR_FEEDBACK) || STARFEED_METHOD(SINGLE_SUPERNOVA) ||
               StarMakerTypeIaSNe == 1 || StarMakerPlanetaryNebulae == 1) {
      fb_rad = std::max(0, StarFeedbackDistRadius);
      fb_step = std::max(0, StarFeedbackDistCellStep);
    }
    const int newborn_base = NumberOfParticles - mctp_num_newborn;
    for (int p = 0; p < NumberOfParticles; ++p) {
      const Real pre_m = mctp_fb_pre_mass[p];
      const Real dm = pre_m - ParticleMass[p];
      const int n_sn = (mctp_ssn_expl != nullptr && mctp_ssn_expl[p] > 0)
                           ? (mctp_ssn_expl[p] * std::max(0, MCTracerParams.TracersPerSupernova))
                           : 0;
      if ((!(pre_m > static_cast<Real>(0)) || !(dm > static_cast<Real>(tiny_number))) &&
          n_sn == 0) {
        continue;
      }
      enzo::mctp::LocalStencilSourceEvent rev{};
      if (ParticleNumber[p] >= 0 && ParticleNumber[p] != INT_UNDEFINED) {
        rev.existing_carrier_id = ParticleNumber[p];
        rev.newborn_ordinal = -1;
      } else if (mctp_num_newborn > 0 && p >= newborn_base) {
        rev.existing_carrier_id = -1;
        rev.newborn_ordinal = p - newborn_base;
      } else {
        continue;
      }
      rev.pre_mass = pre_m;
      rev.ejected_mass = std::max(static_cast<Real>(0), dm);
      rev.ejected_code_mass = static_cast<double>(rev.ejected_mass) * cell_vol_code;
      for (int d = 0; d < GridRank && d < 3; ++d) {
        rev.center_ijk[d] =
            static_cast<int>((ParticlePosition[d][p] - CellLeftEdge[d][0]) / CellWidth[d][0]);
      }
      rev.dist_rad = fb_rad;
      rev.dist_step = fb_step;
      rev.spawn_supernova_count = n_sn;
      mctp_releases.push_back(rev);
    }
  }
  if (track_mctp) {
    enzo::mctp::RecordPendingGridStarEvents(this, mctp_num_newborn, std::move(mctp_captures),
                                            std::move(mctp_releases), std::move(mctp_mergers));
  }

  if (justburn != 0.0) {
#ifdef _OPENMP
#pragma omp atomic
#endif
    RadiationData.IntegratedStarFormation += justburn;
  }

  /* Restore magnetic energy to total energy using the post-creation/feedback density
     so volumetric magnetic energy 0.5*B^2 remains invariant under gas mass changes. */
  if (mhd_energy_stripped) {
    for (int n = 0; n < size; n++) {
      BaryonField[TENum][n] +=
          enzo::eos::magnetic_specific(BaryonField[DensNum][n], BaryonField[B1Num][n],
                                       BaryonField[B2Num][n], BaryonField[B3Num][n], true);
    }
  }

  /* Convert the species back from fractional densities to real densities. */

  this->ConvertColorFieldsFromFractions();

  /* Clean up. */

  this->FreeBaryonFieldSlot(NumberOfBaryonFields);  // refinement flag field

  //if (debug) printf("StarParticle: end\n");

  LCAPERF_STOP("grid_StarParticleHandler");
  return SUCCESS;
}

bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], int NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out) {
  skip_star_out.assign(static_cast<std::size_t>(NumberOfGrids > 0 ? NumberOfGrids : 0), 0);
  if (!enzo::target::gpu_active() || NumberOfGrids <= 0 || Grids == NULL)
    return false;
  if (StarFormationOncePerRootGridTimeStep)
    return false;

  const int pop3_cluster_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER);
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
  std::vector<int> batch_gidx;
  std::vector<enzo::star::SubgridBox> all_subs;
  batch_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  batch_gidx.reserve(static_cast<std::size_t>(NumberOfGrids));

  bool have_units = false;
  FLOAT units_time = FLOAT(0.0);
  Real OverDensityThreshold = PopIIIOverDensityThreshold;

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == NULL || Grids[g1]->GridData == NULL)
      continue;
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber || g->ReturnNumberOfBaryonFields() == 0)
      continue;

    int rank = 0;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    if (rank != 3)
      continue;

    const FLOAT gtime = g->ReturnTime();
    if (!have_units || gtime != units_time) {
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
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

    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                      B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *d_slab = g->GetDeviceBaryonSlab();
    if (d_slab == nullptr)
      continue;

    const int gs[3] = {NumberOfGhostZones, NumberOfGhostZones, NumberOfGhostZones};
    const int ge[3] = {dims[0] - NumberOfGhostZones - 1, dims[1] - NumberOfGhostZones - 1,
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
      int srank = 0;
      int sdims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT sleft[MAX_DIMENSION] = {0, 0, 0};
      FLOAT sright[MAX_DIMENSION] = {0, 0, 0};
      sg->ReturnGridInfo(&srank, sdims, sleft, sright);
      bool overlap = true;
      int ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
      for (int d = 0; d < 3; d++) {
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
    bg.check_div = (StarMakerVelDivCrit != 0) ? 1 : 0;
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
