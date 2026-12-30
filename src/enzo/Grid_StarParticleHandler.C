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
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "LevelAdjacencyCache.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/SbcGraphRuntime.h"
#endif
#include "star/StarFeedbackKernels.h"
#include "star/IndividualStarMaker.h"
#include "star/IndividualStarParams.h"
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
#include "particles/RankParticleStore.h"

#include "phys_constants.h"

/* function prototypes */

void mt_init(unsigned int seed);
std::uint64_t mt_random();

#define NO_STAR1

namespace {

// Resolve the code-unit baryon overdensity threshold and velocity-divergence gate
// shared by GPU star-candidate pre-filters (POP3_STAR, STAR_CLUSTER, INDIVIDUAL_STAR).
// Inputs: CGS density conversion factor `density_units` (g cm^-3).
// Outputs: `out_overdensity_thresh` in code units (negative PopIIIOverDensityThreshold
// is converted from hydrogen number density n_H in cm^-3, clamping values below 1 to
// huge_number; INDIVIDUAL_STAR scales by 0.45 * m_H / density_units and takes the min
// when combined) and `out_require_vel_div` (ANDed when both method families are active).
// Host-only noexcept helper reading global star-maker parameters.
void ComputeStarCandidateFilterCriteria(Real density_units, Real &out_overdensity_thresh,
                                        bool &out_require_vel_div) noexcept {
  if (PopIIIOverDensityThreshold < 0) {
    out_overdensity_thresh = -PopIIIOverDensityThreshold * mh / density_units;
    if (out_overdensity_thresh < 1) {
      out_overdensity_thresh = huge_number;
    }
  } else {
    out_overdensity_thresh = PopIIIOverDensityThreshold;
  }
  const bool has_indiv = (STARMAKE_METHOD(INDIVIDUAL_STAR) != 0);
  const bool has_pop3_or_cl =
      (STARMAKE_METHOD(POP3_STAR) != 0) || (STARMAKE_METHOD(STAR_CLUSTER) != 0);
  if (has_indiv) {
    const Real indiv_thresh =
        (StarMakerOverDensityThreshold > 0)
            ? static_cast<Real>(0.45 * static_cast<double>(StarMakerOverDensityThreshold) * mh /
                                static_cast<double>(density_units))
            : static_cast<Real>(0);
    out_overdensity_thresh =
        has_pop3_or_cl ? enzo::min(out_overdensity_thresh, indiv_thresh) : indiv_thresh;
  }
  const bool indiv_div = (enzo::star::GlobalIndividualStarParams().check_velocity_div != 0);
  const bool pop3_div = (StarMakerVelDivCrit != 0);
  out_require_vel_div =
      (has_indiv && has_pop3_or_cl) ? (indiv_div && pop3_div) : (has_indiv ? indiv_div : pop3_div);
}

// Project child subgrids overlapping a parent grid onto inclusive parent active-cell
// index bounds [ss, se] and append them to `out_boxes` so GPU candidate pre-filters
// mask refined interiors consistently with ZERO_UNDER_SUBGRID_FIELD.
// Inputs: child linked list `first_subgrid`, code-unit parent edges and cell widths
// (`parent_left`, `parent_right`, `parent_dx`), and active bounds (`parent_gs`/`ge`).
// Host-only metadata traversal over sibling subgrid headers.
void AppendOverlappingChildSubgridBoxes(HierarchyEntry *first_subgrid, const FLOAT parent_left[3],
                                        const FLOAT parent_right[3], const FLOAT parent_dx[3],
                                        const int parent_gs[3], const int parent_ge[3],
                                        std::vector<enzo::star::SubgridBox> &out_boxes) {
  for (HierarchyEntry *sub = first_subgrid; sub != NULL; sub = sub->NextGridThisLevel) {
    grid *sg = sub->GridData;
    if (sg == NULL) {
      continue;
    }
    int srank = 0;
    int sdims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT sleft[MAX_DIMENSION] = {0, 0, 0};
    FLOAT sright[MAX_DIMENSION] = {0, 0, 0};
    sg->ReturnGridInfo(&srank, sdims, sleft, sright);
    bool overlap = true;
    int ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
    for (int d = 0; d < 3; d++) {
      if (sright[d] <= parent_left[d] || sleft[d] >= parent_right[d]) {
        overlap = false;
        break;
      }
      ss[d] = enzo::nint((sleft[d] - parent_left[d]) / parent_dx[d]) + parent_gs[d];
      se[d] = enzo::nint((sright[d] - parent_left[d]) / parent_dx[d]) + parent_gs[d] - 1;
      ss[d] = enzo::max(ss[d], parent_gs[d]);
      se[d] = enzo::min(se[d], parent_ge[d]);
      if (ss[d] > se[d]) {
        overlap = false;
        break;
      }
    }
    if (overlap) {
      out_boxes.push_back({static_cast<std::int32_t>(ss[0]), static_cast<std::int32_t>(se[0]),
                           static_cast<std::int32_t>(ss[1]), static_cast<std::int32_t>(se[1]),
                           static_cast<std::int32_t>(ss[2]), static_cast<std::int32_t>(se[2])});
    }
  }
}

// Host Pop III color-tracer maker mirroring Fortran pop3_color_maker. Scans unrefined
// interior cells (mask `r[c] == 0`) with physical density `d[c] * d1 >= odthresh`
// (g cm^-3), creating negative-type (`-ctype`) tracer particles of `tiny_number` mass
// at cell centers with 7-cell density-weighted velocities until `np == nmax`.
// Inputs: dims (`nx, ny, nz`), code-unit fields (`d, u, v, w`), mask `r`, code width
// `dx`, time `t`, CGS units (`d1, x1`), grid origins (`xstart..zstart`), ghost width
// `ibuff`, hydro scheme `imethod`, and threshold `odthresh`. Host-only CPU helper.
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

  // Iterate interior cells padded by `ibuff` so the 1-cell face stencil stays in bounds
  // (Zeus_Hydro additionally reads i+2/j+2/k+2 staggered faces). Physical density is
  // `d[c] * d1` (g cm^-3); `-ctype` marks a newly spawned tracer before sign flip.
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

        // Seven-cell density-weighted velocity average: Zeus_Hydro stores velocities
        // on staggered cell faces, so interpolate adjacent faces to cell centers first.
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
          // Cell-centered hydro schemes directly density-weight the 7-point stencil;
          // tracer particles receive `tiny_number` mass to avoid perturbing gravity.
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

namespace enzo::star {

// Per-grid working bundle shared across host star-handler phases. The scratch pointer
// borrows the enzo::ScratchScope owned by grid::StarParticleHandler, so allocated
// workspaces (temperature, dmfield, h2field, cooling_time, MetalPointer) stay valid
// across Prepare, Creation, and FeedbackAndRestore until StarParticleHandler returns.
struct StarHandlerGridCtx {
  HierarchyEntry *SubgridPointer = nullptr;
  int level = 0;
  Real dtLevelAbove = Real(0);
  Real TopGridTimeStep = Real(0);
  enzo::ScratchScope *scratch = nullptr;

  int size = 0;
  int GhostZones = 0;
  int DensNum = 0;
  int GENum = 0;
  int TENum = 0;
  int Vel1Num = 0;
  int Vel2Num = 0;
  int Vel3Num = 0;
  int B1Num = 0;
  int B2Num = 0;
  int B3Num = 0;
  int CRNum = 0;

  int DeNum = 0;
  int HINum = 0;
  int HIINum = 0;
  int HeINum = 0;
  int HeIINum = 0;
  int HeIIINum = 0;
  int HMNum = 0;
  int H2INum = 0;
  int H2IINum = 0;
  int DINum = 0;
  int DIINum = 0;
  int HDINum = 0;

  int MetalNum = -1;
  int MetalIaNum = -1;
  int MetalIINum = -1;
  int MetallicityField = FALSE;
  Real *MetalPointer = nullptr;

  int kdissH2INum = 0;
  int kphHINum = 0;

  bool is_mhd = false;
  bool mhd_energy_stripped = false;
  Real *Bfieldx = nullptr;
  Real *Bfieldy = nullptr;
  Real *Bfieldz = nullptr;

  int NormalStarType = PARTICLE_TYPE_STAR;
  int SinkParticleType = PARTICLE_TYPE_MUST_REFINE;
  int SingleStarType = PARTICLE_TYPE_SINGLE_STAR;
  int StarClusterType = PARTICLE_TYPE_CLUSTER;
  int MBHParticleType = PARTICLE_TYPE_MBH;
  int ColorStar = PARTICLE_TYPE_COLOR_STAR;
  int SimpleSource = PARTICLE_TYPE_SIMPLE_SOURCE;

  Real DensityUnits = Real(1);
  Real LengthUnits = Real(1);
  Real TemperatureUnits = Real(1);
  Real TimeUnits = Real(1);
  Real VelocityUnits = Real(1);
  FLOAT ExpansionFactor = FLOAT(1);
  Real zred = Real(0);

  Real OverDensityThreshold = Real(0);
  Real CellWidthTemp = Real(0);
  Real PopIIIMass = Real(0);
  Real justburn = Real(0);

  bool run_creation = false;
  Real *temperature = nullptr;
  Real *dmfield = nullptr;
  Real *h2field = nullptr;
  Real *cooling_time = nullptr;
};

struct StarParticleHandlerAccess {
  static void StripMhdEnergy(grid *self, StarHandlerGridCtx &hctx);
  static bool TryStarParticleHandlerNormalStarDevice(grid *self, HierarchyEntry *SubgridPointer,
                                                     int level, Real TopGridTimeStep);
  static bool PrepareStarHandlerContext(grid *self, StarHandlerGridCtx &hctx);
  static void ExecuteStarParticleCreation(grid *self, StarHandlerGridCtx &hctx);
  static void ExecuteStarParticleFeedbackAndRestore(grid *self, StarHandlerGridCtx &hctx);
};

// Subtract specific magnetic energy 0.5*B^2/rho from total energy once per grid
// before star_maker* or star_feedback* alters gas density. Keeping the flag in
// hctx prevents double subtraction across creation and feedback phases.
void StarParticleHandlerAccess::StripMhdEnergy(grid *self, StarHandlerGridCtx &hctx) {
  if (hctx.is_mhd && !hctx.mhd_energy_stripped) {
    for (int n = 0; n < hctx.size; n++) {
      self->BaryonField[hctx.TENum][n] -= enzo::eos::magnetic_specific(
          self->BaryonField[hctx.DensNum][n], self->BaryonField[hctx.B1Num][n],
          self->BaryonField[hctx.B2Num][n], self->BaryonField[hctx.B3Num][n], true);
    }
    hctx.mhd_energy_stripped = true;
  }
}

// Attempt the GPU-resident fast path for standard NORMAL_STAR creation and feedback.
//
// Purpose: Filter candidate star-forming cells and count active feedback stars on
// device (4 B D2H each, avoiding SubgridField allocation), then execute conserved
// star formation and star_feedback2 on device when no dual-metal or unsupported
// physics options are active. Returns true when handled completely on device, or
// false to fall through to the host pipeline.
//
// Algorithm Steps:
//   Step 1: Verify GPU residency, 3D NORMAL_STAR-only config, and no EMISSIVITY.
//   Step 2: Build child subgrid boxes via AppendOverlappingChildSubgridBoxes and
//           filter candidate cells on device.
//   Step 3: Run RunNormalStarFormationDevice if eligible and mark dirty flags.
//   Step 4: Count active feedback stars on device and run normal feedback kernels
//           for existing and newly appended particles, accumulating justburn.
//
// Residency & Concurrency: Uses RequireOnDevice read/write modes; updates
// RadiationData.IntegratedStarFormation atomically under _OPENMP.
bool StarParticleHandlerAccess::TryStarParticleHandlerNormalStarDevice(
    grid *self, HierarchyEntry *SubgridPointer, int level, Real TopGridTimeStep) {
  /* GPU-resident hybrid fast path for standard NORMAL_STAR creation/feedback:
     filters candidate cells and counts active feedback stars directly on GPU
     (4-byte D2H each, zero SubgridField allocation), and executes conserved
     star_feedback2 directly on device when no new stars form. */
  // Step 1: Verify GPU residency, 3D NORMAL_STAR-only config, and no EMISSIVITY.
  bool gpu_normal_star_only =
      enzo::target::gpu_active() && (self->GridRank == 3) &&
      (StarParticleCreation == (1 << NORMAL_STAR)) &&
      (StarParticleFeedback == 0 || StarParticleFeedback == (1 << NORMAL_STAR)) &&
      (StarMakerTypeIaSNe == 0) && (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    gpu_normal_star_only = false;
#endif
  if (!gpu_normal_star_only) {
    return false;
  }
  LCAPERF_START("grid_StarParticleHandler");
  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  if (self->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  int SNColourNum = -1, MetalNum = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
      Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
  if (self->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");
  }

  // Step 2: Build child subgrid boxes and filter candidate cells on device.
  std::int32_t cand_count = 0;
  std::vector<enzo::star::SubgridBox> sub_boxes;
  if (self->MakeStars || !StarFormationOncePerRootGridTimeStep) {
    self->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const FLOAT parent_dx[3] = {self->CellWidth[0][0], self->CellWidth[1][0],
                                self->CellWidth[2][0]};
    AppendOverlappingChildSubgridBoxes(SubgridPointer, self->GridLeftEdge, self->GridRightEdge,
                                       parent_dx, self->GridStartIndex, self->GridEndIndex,
                                       sub_boxes);

    // Pack grid/active bounds, baryon indices (MHD slots when active), and runtime
    // flags for the single-grid device candidate pre-filter (4-byte count D2H).
    enzo::star::StarCandidateFilterParams fprm;
    fprm.dim0 = static_cast<std::int32_t>(self->GridDimension[0]);
    fprm.dim1 = static_cast<std::int32_t>(self->GridDimension[1]);
    fprm.dim2 = static_cast<std::int32_t>(self->GridDimension[2]);
    fprm.gs0 = static_cast<std::int32_t>(self->GridStartIndex[0]);
    fprm.ge0 = static_cast<std::int32_t>(self->GridEndIndex[0]);
    fprm.gs1 = static_cast<std::int32_t>(self->GridStartIndex[1]);
    fprm.ge1 = static_cast<std::int32_t>(self->GridEndIndex[1]);
    fprm.gs2 = static_cast<std::int32_t>(self->GridStartIndex[2]);
    fprm.ge2 = static_cast<std::int32_t>(self->GridEndIndex[2]);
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
        self->GetDeviceBaryonSlab(), self->GetBaryonFieldStride(), fprm, sub_boxes, cands, true);
  }

  // Exclude dual-metal runs (star_maker2 tracks one active metal slot) and unsupported
  // EOS, cooling, problem-type, H2, or thermal-criterion flags from device creation.
  int n_color_fields = 0;
  for (int f = 0; f < self->NumberOfBaryonFields; ++f) {
    if (enzo::chem::is_passive_mass_scalar(self->FieldType[f])) {
      ++n_color_fields;
    }
  }
  const bool dual_metal = (MetalNum != -1 && SNColourNum != -1);
  const bool can_create_on_gpu =
      self->IsStoreBackedParticleSlice() && NumberOfParticleAttributes >= 3 &&
      n_color_fields <= MAX_NUMBER_OF_BARYON_FIELDS && !dual_metal && EOSType == 0 &&
      !GadgetEquilibriumCooling && ProblemType != 60 && ProblemType != 61 &&
      !(ProblemType == 31 && self->_GalaxySimulationInitialization == 1) && MultiSpecies <= 1 &&
      StarMakerH2Crit == 0 && StarMakerThermalCrit == 0;

  if ((cand_count == 0 || can_create_on_gpu) && !dual_metal) {
    std::int32_t app_begin = 0;
    std::int32_t app_created = 0;
    enzo::particles::DeviceAppendRecordPOD *d_app_recs = nullptr;

    // Step 3: Run device star formation when eligible and mark dirty flags.
    if (cand_count > 0) {
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   self->Time) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }

      // Carry code geometry/time (`TopGridTimeStep` when forming once per root step)
      // and CGS units into device star formation; ProblemType 7 uses mu=1 and tiny T.
      enzo::star::NormalStarFormationParams sf_prm;
      sf_prm.dim0 = static_cast<std::int32_t>(self->GridDimension[0]);
      sf_prm.dim1 = static_cast<std::int32_t>(self->GridDimension[1]);
      sf_prm.dim2 = static_cast<std::int32_t>(self->GridDimension[2]);
      sf_prm.gs0 = static_cast<std::int32_t>(self->GridStartIndex[0]);
      sf_prm.ge0 = static_cast<std::int32_t>(self->GridEndIndex[0]);
      sf_prm.gs1 = static_cast<std::int32_t>(self->GridStartIndex[1]);
      sf_prm.ge1 = static_cast<std::int32_t>(self->GridEndIndex[1]);
      sf_prm.gs2 = static_cast<std::int32_t>(self->GridStartIndex[2]);
      sf_prm.ge2 = static_cast<std::int32_t>(self->GridEndIndex[2]);
      sf_prm.xstart = self->CellLeftEdge[0][0];
      sf_prm.ystart = self->CellLeftEdge[1][0];
      sf_prm.zstart = self->CellLeftEdge[2][0];
      sf_prm.dx = Real(self->CellWidth[0][0]);
      sf_prm.time = self->Time;
      sf_prm.dt = StarFormationOncePerRootGridTimeStep ? TopGridTimeStep : self->dtFixed;
      sf_prm.d1 = DensityUnits;
      sf_prm.x1 = LengthUnits;
      sf_prm.v1 = VelocityUnits;
      sf_prm.t1 = TimeUnits;
      sf_prm.temp_units = TemperatureUnits;
      sf_prm.gamma = Gamma;
      sf_prm.mu = (ProblemType == 7) ? Real(1.0) : Mu;
      sf_prm.min_temp = (ProblemType == 7) ? tiny_number : Real(1.0);
      sf_prm.tiny_val = tiny_number;
      // Thresholds, store slot coordinates (for DeviceAppendRecordPOD), and physics
      // switches matching the CPU star_maker2 formation criteria.
      sf_prm.odthresh = StarMakerOverDensityThreshold;
      sf_prm.masseff = StarMakerMassEfficiency;
      sf_prm.smthresh = StarMakerMinimumMass;
      sf_prm.mintdyn = StarMakerMinimumDynamicalTime;
      sf_prm.level = static_cast<std::int32_t>(self->GetStoreGridLevel());
      sf_prm.local_grid_idx = static_cast<std::int32_t>(self->GetParticleStoreLocalGridIdx());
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
      // Bind baryon/MHD indices, the preferred metal slot (MetalNum over SNColourNum),
      // and optional 6-species chemistry indices when MultiSpecies is enabled.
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
        if (self->IdentifySpeciesFields(DeN, HIN, HIIN, HeIN, HeIIN, HeIIIN, HMN, H2IN, H2IIN, DIN,
                                        DIIN, HDIN) == FAIL) {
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
      for (int f = 0; f < self->NumberOfBaryonFields && ndr < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
        if (enzo::chem::is_passive_mass_scalar(self->FieldType[f])) {
          sf_prm.drain_fields[ndr++] = static_cast<std::int16_t>(f);
        }
      }
      sf_prm.n_drain_fields = ndr;

      // When gravity refinement reaches this level, pass the padded dark-matter mass
      // field and integer offsets `dm_off*` mapping CellLeftEdge into its mesh frame.
      const Real *d_dm_grav = nullptr;
      if (level <= MaximumGravityRefinementLevel && self->GravitatingMassFieldParticles != NULL) {
        self->RequireOnDevice(enzo::target::kGravMassParticles,
                              enzo::target::AccessMode::kReadOnly);
        d_dm_grav = self->GetDeviceGravitatingMassFieldParticles();
        sf_prm.dm_dim0 = static_cast<std::int32_t>(self->GravitatingMassFieldParticlesDimension[0]);
        sf_prm.dm_dim1 = static_cast<std::int32_t>(self->GravitatingMassFieldParticlesDimension[1]);
        sf_prm.dm_dim2 = static_cast<std::int32_t>(self->GravitatingMassFieldParticlesDimension[2]);
        sf_prm.dm_off0 = static_cast<std::int32_t>(
            enzo::nint((self->CellLeftEdge[0][0] - self->GravitatingMassFieldParticlesLeftEdge[0]) /
                       self->GravitatingMassFieldParticlesCellSize));
        sf_prm.dm_off1 = static_cast<std::int32_t>(
            enzo::nint((self->CellLeftEdge[1][0] - self->GravitatingMassFieldParticlesLeftEdge[1]) /
                       self->GravitatingMassFieldParticlesCellSize));
        sf_prm.dm_off2 = static_cast<std::int32_t>(
            enzo::nint((self->CellLeftEdge[2][0] - self->GravitatingMassFieldParticlesLeftEdge[2]) /
                       self->GravitatingMassFieldParticlesCellSize));
      }

      // Reserve `cand_count + 16` POD append slots in RankParticleStore on device and
      // flag new-particle/star indices dirty whenever stars are created.
      self->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      std::int32_t *d_app_cnt = nullptr;
      int app_cap = 0;
      enzo::particles::RankParticleStore::instance().prepare_device_append_buffer(
          self->GetStoreGridLevel(), static_cast<int>(cand_count) + 16, d_app_recs, d_app_cnt,
          app_cap);
      app_created = enzo::star::RunNormalStarFormationDevice(
          self->GetDeviceBaryonSlab(), self->GetBaryonFieldStride(), d_dm_grav, sf_prm, sub_boxes,
          d_app_recs, d_app_cnt, static_cast<std::int32_t>(app_cap), app_begin, true);
      if (app_created > 0) {
        self->MarkHasNewParticlesForIndex();
        self->MarkNewStarScanDirty();
        self->MarkStarParticlesDirty();
      }
    }

    if (StarFormationOncePerRootGridTimeStep)
      self->MakeStars = 0;

    // Step 4: Count active feedback stars and run device feedback kernels.
    std::int32_t active_fb = 0;
    if (STARFEED_METHOD(NORMAL_STAR) && self->NumberOfParticles > 0 &&
        NumberOfParticleAttributes >= 2) {
      self->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      active_fb = enzo::star::CountActiveNormalStarsDevice(
          self->GetDeviceParticleMass(), self->GetDeviceParticleType(),
          self->GetDeviceParticleAttribute(0), self->GetDeviceParticleAttribute(1),
          static_cast<std::int32_t>(self->NumberOfParticles), self->Time, PARTICLE_TYPE_STAR, true);
    }
    const bool need_app_fb = STARFEED_METHOD(NORMAL_STAR) && app_created > 0;

    if (active_fb == 0 && !need_app_fb) {
      LCAPERF_STOP("grid_StarParticleHandler");
      return true;
    }

    // Fetch CGS VelocityUnits at self->Time; promote kParticles to read-write only
    // when existing stars are active, avoiding particle transfers for appended stars.
    Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 self->Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.");
    }
    const std::uint32_t req_mask = (active_fb > 0)
                                       ? (enzo::target::kBaryons | enzo::target::kParticles)
                                       : enzo::target::kBaryons;
    self->RequireOnDevice(req_mask, enzo::target::AccessMode::kReadWrite);
    enzo::star::NormalStarFeedbackParams fb_prm;
    fb_prm.dim0 = static_cast<std::int32_t>(self->GridDimension[0]);
    fb_prm.dim1 = static_cast<std::int32_t>(self->GridDimension[1]);
    fb_prm.dim2 = static_cast<std::int32_t>(self->GridDimension[2]);
    fb_prm.gs0 = static_cast<std::int32_t>(self->GridStartIndex[0]);
    fb_prm.ge0 = static_cast<std::int32_t>(self->GridEndIndex[0]);
    fb_prm.gs1 = static_cast<std::int32_t>(self->GridStartIndex[1]);
    fb_prm.ge1 = static_cast<std::int32_t>(self->GridEndIndex[1]);
    fb_prm.gs2 = static_cast<std::int32_t>(self->GridStartIndex[2]);
    fb_prm.ge2 = static_cast<std::int32_t>(self->GridEndIndex[2]);
    fb_prm.ghost_zones = static_cast<std::int32_t>(NumberOfGhostZones);
    fb_prm.xstart = self->CellLeftEdge[0][0];
    fb_prm.ystart = self->CellLeftEdge[1][0];
    fb_prm.zstart = self->CellLeftEdge[2][0];
    fb_prm.dx = self->CellWidth[0][0];
    fb_prm.time = self->Time;
    fb_prm.dt = self->dtFixed;
    fb_prm.velocity_units = VelocityUnits;
    // Feedback energetics, distribution stencil radii/steps, hydro/MHD mode, and
    // active metal slot mirroring Fortran star_feedback2 inputs.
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
    // Bind baryon, MHD, metal, and optional CRDensity slots; collect remaining passive
    // mass scalars in `scale_fields` to rescale without double-scaling `active_metal`.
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
      const int crn = FindField(CRDensity, self->FieldType, self->NumberOfBaryonFields);
      fb_prm.f_cr = static_cast<std::int16_t>(crn);
    }
    std::int32_t nsc = 0;
    for (int f = 0; f < self->NumberOfBaryonFields && nsc < MAX_NUMBER_OF_BARYON_FIELDS; f++) {
      if (f == active_metal)
        continue;
      if (enzo::chem::is_passive_mass_scalar(self->FieldType[f])) {
        fb_prm.scale_fields[nsc++] = static_cast<std::int16_t>(f);
      }
    }
    fb_prm.n_scale_fields = nsc;

    // Sum `justburn` (code-unit star mass formed/burned) across existing and appended
    // stars, then merge atomically into RadiationData.IntegratedStarFormation.
    Real gpu_justburn = Real(0.0);
    if (active_fb > 0) {
      const Real *d_pattr2 =
          (NumberOfParticleAttributes >= 3) ? self->GetDeviceParticleAttribute(2) : nullptr;
      gpu_justburn += enzo::star::RunNormalStarFeedbackDevice(
          self->GetDeviceBaryonSlab(), self->GetBaryonFieldStride(),
          self->GetDeviceParticlePosition(0), self->GetDeviceParticlePosition(1),
          self->GetDeviceParticlePosition(2), self->GetDeviceParticleVelocity(0),
          self->GetDeviceParticleVelocity(1), self->GetDeviceParticleVelocity(2),
          self->GetDeviceParticleMass(), self->GetDeviceParticleType(),
          self->GetDeviceParticleAttribute(0), self->GetDeviceParticleAttribute(1), d_pattr2,
          static_cast<std::int32_t>(self->NumberOfParticles), fb_prm, true);
    }
    if (need_app_fb) {
      gpu_justburn += enzo::star::RunNormalStarFeedbackAppendedDevice(
          self->GetDeviceBaryonSlab(), self->GetBaryonFieldStride(), d_app_recs, app_begin,
          app_begin + app_created, fb_prm, true);
    }
    if (gpu_justburn != Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic
#endif
      RadiationData.IntegratedStarFormation += gpu_justburn;
    }

    LCAPERF_STOP("grid_StarParticleHandler");
    return true;
  }
  LCAPERF_STOP("grid_StarParticleHandler");
  return false;
}

// Prepare host-side baryon/particle residency, contexts, and scratch workspaces.
//
// Purpose: Transition an eligible grid onto the host, mask cells covered by child
// subgrids, identify baryon/MHD/species/colour indices and CGS units, apply the
// host NORMAL_STAR no-work early exit, and allocate temperature, dark-matter, H2,
// and combined-metal scratch arrays from the caller's ScratchScope.
//
// Algorithm Steps:
//   Step 1: Identify H2REG species and check any STAR_CLUSTER restriction
//           region (before starting LCAPERF or touching host baryon slabs).
//   Step 2: Start LCAPERF, RequireOnHost(kBaryons|kParticles), mask cells
//           covered by child subgrids, build the physics context, and populate
//           hctx indices, MHD pointers, units, and redshift.
//   Step 3: Skip temperature/DM work on NORMAL_STAR-only grids with no candidates;
//           free the temporary mask slot and stop LCAPERF if no feedback stars exist.
//   Step 4: Compute temperature and DM fields, convert colour fields to fractions,
//           build optional POP3 total H2 density, and resolve the metal field.
//
// Returns true to proceed to creation and feedback, or false after early exit.
// Residency & Conservation: Does not strip magnetic energy yet so
// ComputeTemperatureField and ComputeCoolingTime see full total energy.
bool StarParticleHandlerAccess::PrepareStarHandlerContext(grid *self, StarHandlerGridCtx &hctx) {
  // Step 1: Early STAR_CLUSTER region check and H2REG species lookup.
  hctx.GhostZones = NumberOfGhostZones;

  /* Find Multi-species fields. */
  if (STARMAKE_METHOD(H2REG_STAR))
    if (self->IdentifySpeciesFields(hctx.DeNum, hctx.HINum, hctx.HIINum, hctx.HeINum, hctx.HeIINum,
                                    hctx.HeIIINum, hctx.HMNum, hctx.H2INum, hctx.H2IINum,
                                    hctx.DINum, hctx.DIINum, hctx.HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  /* If only star cluster formation, check now if we're restricting
     formation in a region. */

  if (StarParticleCreation == (1 << STAR_CLUSTER))
    for (int dim = 0; dim < MAX_DIMENSION; dim++)
      if (StarClusterRegionLeftEdge[dim] >= self->GridRightEdge[dim] ||
          StarClusterRegionRightEdge[dim] <= self->GridLeftEdge[dim])
        return false;

  // Step 2: Start profiler, ensure host residency, mask subgrids, build physics context.
  LCAPERF_START("grid_StarParticleHandler");
  self->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                      enzo::target::AccessMode::kReadWrite);
  self->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
  for (HierarchyEntry *Subgrid = hctx.SubgridPointer; Subgrid; Subgrid = Subgrid->NextGridThisLevel)
    self->ZeroSolutionUnderSubgrid(Subgrid->GridData, ZERO_UNDER_SUBGRID_FIELD);

  enzo::ctx::PhysicsContextOptions ctx_opts;
  ctx_opts.include_hydro = true;
  ctx_opts.include_mhd = true;
  ctx_opts.include_cr = true;
  ctx_opts.include_colours = true;
  ctx_opts.include_units = true;
  const auto ctx = self->BuildPhysicsContext(ctx_opts);

  hctx.size = ctx.size;

  /* Find fields: density, total energy, velocity1-3. */

  self->DebugCheck("StarParticleHandler");
  hctx.DensNum = ctx.hydro.Dens;
  hctx.GENum = ctx.hydro.GE;
  hctx.TENum = ctx.hydro.TE;
  hctx.Vel1Num = ctx.hydro.Vel1;
  hctx.Vel2Num = ctx.hydro.Vel2;
  hctx.Vel3Num = ctx.hydro.Vel3;
  hctx.B1Num = ctx.mhd.B1;
  hctx.B2Num = ctx.mhd.B2;
  hctx.B3Num = ctx.mhd.B3;
  hctx.CRNum = ctx.hydro.CR;

  /* Expose magnetic field pointers for MHD star makers; magnetic energy is
     stripped from TENum only after ComputeTemperatureField and
     ComputeCoolingTime complete so neither double-subtracts 0.5*B^2/rho, and
     restored unconditionally after all star_maker* and star_feedback* calls
     so density updates keep volumetric 0.5*B^2 fixed. */

  hctx.is_mhd = (!enzo::eos::is_zeus_hydro()) && enzo::eos::is_mhd_active();
  hctx.Bfieldx = NULL;
  hctx.Bfieldy = NULL;
  hctx.Bfieldz = NULL;
  if (hctx.is_mhd) {
    hctx.Bfieldx = self->BaryonField[hctx.B1Num];
    hctx.Bfieldy = self->BaryonField[hctx.B2Num];
    hctx.Bfieldz = self->BaryonField[hctx.B3Num];
  }
  hctx.mhd_energy_stripped = false;

  if (MultiSpecies > 1) {
    hctx.H2INum = FindField(H2IDensity, self->FieldType, self->NumberOfBaryonFields);
    hctx.H2IINum = FindField(H2IIDensity, self->FieldType, self->NumberOfBaryonFields);
  } else {
    // set to total density so passing BaryonField[H2INum] to maker 2 is ok
    hctx.H2INum = hctx.DensNum;
    hctx.H2IINum = hctx.DensNum;
  }

  /* Find metallicity field and set flag. */

  hctx.MetalNum = ctx.colours.Metal;
  hctx.MetalIaNum = ctx.colours.MetalIa;
  hctx.MetalIINum = ctx.colours.MetalII;

  /* Set variables to type defines to pass to FORTRAN routines */

  hctx.NormalStarType = PARTICLE_TYPE_STAR;
  hctx.SinkParticleType = PARTICLE_TYPE_MUST_REFINE;
  hctx.SingleStarType = PARTICLE_TYPE_SINGLE_STAR;
  hctx.StarClusterType = PARTICLE_TYPE_CLUSTER;
  hctx.MBHParticleType = PARTICLE_TYPE_MBH;
  hctx.ColorStar = PARTICLE_TYPE_COLOR_STAR;
  hctx.SimpleSource = PARTICLE_TYPE_SIMPLE_SOURCE;

  /* Compute the redshift. */

  hctx.ExpansionFactor = ctx.units.a;
  hctx.zred = 1.0 * (1.0 + InitialRedshift) / hctx.ExpansionFactor - 1.0;

  // Step 3: Fast host scan for standard Cen & Ostriker (NORMAL_STAR) creation/feedback:
  // skip expensive temperature, cooling time, dark-matter copy, and temporary particle grid
  // allocations when no unrefined cell meets the overdensity threshold. Exclude MHD_RK,
  // dual-metal, Ia/PN, and emissivity runs because they require extra prep or feedback fields.
  hctx.run_creation = (StarParticleCreation > 0);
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
    if (self->MakeStars || !StarFormationOncePerRootGridTimeStep) {
      const Real *dens = self->BaryonField[hctx.DensNum];
      const Real *refine_flag = self->BaryonField[self->NumberOfBaryonFields];
      for (int k = self->GridStartIndex[2]; k <= self->GridEndIndex[2] && !has_candidate_cell;
           k++) {
        for (int j = self->GridStartIndex[1]; j <= self->GridEndIndex[1] && !has_candidate_cell;
             j++) {
          int index =
              (k * self->GridDimension[1] + j) * self->GridDimension[0] + self->GridStartIndex[0];
          for (int i = self->GridStartIndex[0]; i <= self->GridEndIndex[0]; i++, index++) {
            if (refine_flag[index] == 0.0 && dens[index] >= StarMakerOverDensityThreshold) {
              has_candidate_cell = true;
              break;
            }
          }
        }
      }
    }
    // With no candidate cells, clear MakeStars (if once per root step) and check
    // whether any NORMAL_STAR remains inside its 12 * tdp star_feedback2 active window.
    if (!has_candidate_cell) {
      hctx.run_creation = false;
      need_temp_and_dm = false;
      if (StarFormationOncePerRootGridTimeStep)
        self->MakeStars = 0;

      bool has_active_feedback_star = false;
      if (STARFEED_METHOD(NORMAL_STAR) && self->NumberOfParticles > 0) {
        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
        // Skip OpenMP thread fork below 2048 particles to avoid overhead on small
        // grids; free the temporary subgrid-mask slot before early return.
        if (inner_nt > 1 && self->NumberOfParticles >= 2048) {
          int active_cnt = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(inner_nt) schedule(static) reduction(+ : active_cnt)
#endif
          for (int pidx = 0; pidx < self->NumberOfParticles; pidx++) {
            if (self->ParticleType[pidx] == PARTICLE_TYPE_STAR && self->ParticleMass[pidx] > 0.0 &&
                self->ParticleAttribute[0][pidx] > 0.0 &&
                (self->Time - self->ParticleAttribute[0][pidx]) <=
                    12.0 * self->ParticleAttribute[1][pidx]) {
              active_cnt++;
            }
          }
          has_active_feedback_star = (active_cnt > 0);
        } else {
          for (int i = 0; i < self->NumberOfParticles; i++) {
            if (self->ParticleType[i] == PARTICLE_TYPE_STAR && self->ParticleMass[i] > 0.0 &&
                self->ParticleAttribute[0][i] > 0.0 &&
                (self->Time - self->ParticleAttribute[0][i]) <=
                    12.0 * self->ParticleAttribute[1][i]) {
              has_active_feedback_star = true;
              break;
            }
          }
        }
      }
      if (!has_active_feedback_star) {
        self->FreeBaryonFieldSlot(self->NumberOfBaryonFields);
        LCAPERF_STOP("grid_StarParticleHandler");
        return false;
      }
    }
  }

  // Step 4: Allocate workspaces, convert colour fractions, resolve metals.
  /* Compute the temperature field. */

  hctx.temperature = NULL;
  if (need_temp_and_dm) {
    hctx.temperature = hctx.scratch->alloc<Real>(static_cast<std::size_t>(hctx.size));
    self->ComputeTemperatureField(hctx.temperature);
  }

  /* Get the dark matter field in a usable size for star_maker. */

  hctx.dmfield = NULL;
  if (need_temp_and_dm) {
    hctx.dmfield = hctx.scratch->alloc<Real>(static_cast<std::size_t>(hctx.size));
    self->CopyDarkMatterFieldForSubgrid(hctx.level, hctx.dmfield);
  }

  /* Convert the species densities into fractional densities (i.e. divide
     by total baryonic density).  At the end we will multiply by the new
     density so that species fractions are maintained. */

  self->ConvertColorFieldsToFractions();

  /* If creating primordial stars, make a total H2 density field */

  hctx.h2field = NULL;
  hctx.kdissH2INum = 0;
  hctx.kphHINum = 0;
  if (STARMAKE_METHOD(POP3_STAR)) {
    hctx.h2field = hctx.scratch->alloc<Real>(static_cast<std::size_t>(hctx.size));
    for (int k = self->GridStartIndex[2]; k <= self->GridEndIndex[2]; k++)
      for (int j = self->GridStartIndex[1]; j <= self->GridEndIndex[1]; j++) {
        int index =
            (k * self->GridDimension[1] + j) * self->GridDimension[0] + self->GridStartIndex[0];
        for (int i = self->GridStartIndex[0]; i <= self->GridEndIndex[0]; i++, index++)
          hctx.h2field[index] =
              self->BaryonField[hctx.H2INum][index] + self->BaryonField[hctx.H2IINum][index];
      }

    // get H2 photo-dissociation and HI-ionizing fields
    hctx.kphHINum = FindField(kphHI, self->FieldType, self->NumberOfBaryonFields);
    hctx.kdissH2INum = FindField(kdissH2I, self->FieldType, self->NumberOfBaryonFields);
  }

  /* If both metal fields exist, make a total metal field */

  hctx.MetallicityField = FALSE;
  hctx.MetalPointer =
      self->ResolveTotalMetalField(hctx.size, ctx.colours, *hctx.scratch, hctx.MetallicityField);

  /* Set the units. */

  hctx.DensityUnits = ctx.units.DensityUnits;
  hctx.LengthUnits = ctx.units.LengthUnits;
  hctx.TemperatureUnits = ctx.units.TemperatureUnits;
  hctx.TimeUnits = ctx.units.TimeUnits;
  hctx.VelocityUnits = ctx.units.VelocityUnits;

  /* If we're using physical units for the overdensity threshold and
     it is more than 10 times the cosmic mean, convert it from /cm3 to
     overdensity.  Currently only for Pop II (radiating clusters)/III
     star particles.  */

  if (PopIIIOverDensityThreshold < 0) {
    hctx.OverDensityThreshold = -PopIIIOverDensityThreshold * mh / hctx.DensityUnits;
    if (hctx.OverDensityThreshold < 1)
      hctx.OverDensityThreshold = huge_number;
  } else
    hctx.OverDensityThreshold = PopIIIOverDensityThreshold;

  hctx.CellWidthTemp = Real(self->CellWidth[0][0]);
  hctx.PopIIIMass = (PopIIIInitialMassFunction == TRUE) ? PopIIILowerMassCutoff : PopIIIStarMass;
  hctx.justburn = 0.0;

  return true;
}

// Execute all enabled star-particle creation algorithms and enroll new particles.
//
// Purpose: Allocate a temporary particle holder grid and cooling-time scratch
// array, strip MHD specific magnetic energy once cooling time is computed, run
// every enabled star_maker*/pop3/cluster/mbh/individual/sink maker, and ingest
// newly created particles into this grid's particle arrays.
//
// Algorithm Steps:
//   Step 1: Validate attribute count, allocate temp grid tg and cooling_time,
//           and call StripMhdEnergy before modifying gas density.
//   Step 2: Dispatch enabled creation algorithms (NORMAL_STAR, MOM_STAR,
//           UNIGRID_STAR, KRAVTSOV_STAR, POP3_STAR, COLORED_POP3_STAR,
//           STAR_CLUSTER, MBH_PARTICLE, SINGLE_SUPERNOVA, INSTANT_STAR,
//           SPRINGEL_HERNQUIST_STAR, H2REG_STAR, DISTR_FEEDBACK, INDIVIDUAL_STAR,
//           and SINK_PARTICLE / BigStarFormation with merged-particle compaction).
//   Step 3: Default metallicity attribute, run optional in-parallel normal feedback
//           for store-backed OpenMP execution, ingest tg particles, and delete tg.
//
// Residency & Conservation: Assumes PrepareStarHandlerContext succeeded with host
// read/write residency and colour fields stored as mass fractions. Guards H2REG
// RNG state and NumberOfStarParticles updates under _OPENMP.
void StarParticleHandlerAccess::ExecuteStarParticleCreation(grid *self, StarHandlerGridCtx &hctx) {
  /* ------------------------------------------------------------------- */
  /* 1) StarParticle creation. */

  //  if (StarParticleCreation > 0 && level == MaximumRefinementLevel) {
  if (!hctx.run_creation) {
    return;
  }

  // Step 1: Allocate temp particle grid, compute cooling time, strip MHD energy.
  /* Generate a fake grid to keep the particles in. */

  grid *tg = new grid;
  tg->GridRank = self->GridRank;
  tg->ProcessorNumber = self->ProcessorNumber;

  /* Allocate space for new particles. */
  if (STARMAKE_METHOD(INDIVIDUAL_STAR) && NumberOfParticleAttributes < 4) {
    ENZO_VFAIL(
        "Grid_StarParticleHandler: INDIVIDUAL_STAR requires NumberOfParticleAttributes >= 4 "
        "(got {}). Ensure EnsureParticleAttributeCountForStarMethods() ran at startup.\n",
        NumberOfParticleAttributes);
  }

  int MaximumNumberOfNewParticles = int(0.25 * Real(hctx.size)) + 5;
  tg->AllocateNewParticles(MaximumNumberOfNewParticles);

  /* Compute the cooling time before stripping magnetic energy. */

  hctx.cooling_time = hctx.scratch->alloc<Real>(static_cast<std::size_t>(hctx.size));
  self->ComputeCoolingTime(hctx.cooling_time);

  StripMhdEnergy(self, hctx);

  // Step 2: Dispatch across enabled star-particle creation algorithms.

  /* Call FORTRAN routine to do the actual work. */

  int NumberOfNewParticlesSoFar = 0;
  int NumberOfNewParticles = 0;

  if (STARMAKE_METHOD(NORMAL_STAR) && (self->MakeStars || !StarFormationOncePerRootGridTimeStep)) {
    //---- MODIFIED CEN OSTRIKER FOLLOWING HOPKINS ET AL 2013 ("STANDARD VERSION")

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    /* If StarFormationOncePerRootGridTimeStep, use the root grid
         timestep for the star particle creation. Stars are only
         created once per root level time step. */
    Real TimeStep;
    if (StarFormationOncePerRootGridTimeStep)
      TimeStep = hctx.TopGridTimeStep;
    else
      TimeStep = self->dtFixed;

    FORTRAN_NAME(star_maker2)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], self->BaryonField[hctx.H2INum], hctx.cooling_time,
        &TimeStep, self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer,
        &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits,
        &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
        self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
        &hctx.MetallicityField, &HydroMethod, &StarMakerTimeIndependentFormation,
        &StarMakerMinimumDynamicalTime, &StarMakerVelDivCrit, &StarMakerSelfBoundCrit,
        &StarMakerThermalCrit, &StarMakerUseJeansMass, &StarMakerH2Crit,
        &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass,
        &StarMakerTemperatureThreshold, &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0],
        tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
        tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
        tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
        &StarMakerTypeIaSNe, (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
        tg->ParticleAttribute[3]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;

    /* If StarFormationOncePerRootGridTimeStep, reset
	      this::MakeStars to 0, to prevent further star formation until
	      next top level time step has been taken. */
    if (StarFormationOncePerRootGridTimeStep)
      self->MakeStars = 0;
  }

  if (STARMAKE_METHOD(MOM_STAR)) {
    //---- UNIGRID ALGORITHM (NO JEANS MASS)

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    Real *metal_arg = (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer;
    Real *zfield1_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 1] : NULL;
    Real *zfield2_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 2] : NULL;

    FORTRAN_NAME(star_maker3mom)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], hctx.cooling_time, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], metal_arg, zfield1_arg, zfield2_arg,
        &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits,
        &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
        self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
        &hctx.MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
        &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass,
        &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
        tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
        tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
        tg->ParticleAttribute[0], tg->ParticleAttribute[2], &StarMakerTypeIaSNe,
        (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
        tg->ParticleAttribute[3], &StarMakerExplosionDelayTime);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;
  }

  if (STARMAKE_METHOD(UNIGRID_STAR)) {
    //---- UNIGRID ALGORITHM (NO JEANS MASS)

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    Real *metal_arg = (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer;
    Real *zfield1_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 1] : NULL;
    Real *zfield2_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 2] : NULL;

    FORTRAN_NAME(star_maker3)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], hctx.cooling_time, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], metal_arg, zfield1_arg, zfield2_arg,
        &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits,
        &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
        self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
        &hctx.MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
        &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass,
        &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
        tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
        tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
        tg->ParticleAttribute[0], tg->ParticleAttribute[2], &StarMakerTypeIaSNe,
        (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
        tg->ParticleAttribute[3]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;
  }

  if (STARMAKE_METHOD(KRAVTSOV_STAR)) {
    //---- KRAVTSOV SF ALGORITHM

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    FORTRAN_NAME(star_maker4)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer, &hctx.CellWidthTemp,
        &self->Time, &hctx.zred, &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits,
        &hctx.TimeUnits, &MaximumNumberOfNewParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, &hctx.MetallicityField, &HydroMethod,
        &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold, &StarMakerMinimumMass,
        &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
        tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
        tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
        tg->ParticleAttribute[0], tg->ParticleAttribute[2], &StarMakerTypeIaSNe,
        (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
        tg->ParticleAttribute[3]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;
  }

  if (STARMAKE_METHOD(POP3_STAR)) {
    //---- POPULATION III (SINGLE STAR)

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    FORTRAN_NAME(pop3_maker)
    (self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
     self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.h2field,
     self->BaryonField[hctx.kdissH2INum], self->BaryonField[hctx.kphHINum], hctx.temperature,
     self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
     self->BaryonField[hctx.Vel3Num], hctx.cooling_time, &self->dtFixed,
     self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer, &hctx.CellWidthTemp,
     &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits, &hctx.LengthUnits,
     &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles, self->CellLeftEdge[0],
     self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones, &hctx.MetallicityField,
     &HydroMethod, &PopIIIH2CriticalFraction, &PopIIIMetalCriticalFraction,
     &hctx.OverDensityThreshold, &hctx.PopIIIMass, &hctx.level, &NumberOfNewParticles,
     tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
     tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
     tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2], tg->ParticleType,
     &hctx.SingleStarType, &hctx.justburn, &RadiativeTransfer);
  }

  if (STARMAKE_METHOD(COLORED_POP3_STAR)) {
    //---- POPULATION III (SINGLE STAR)

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    pop3_color_maker_host(
        self->GridDimension[0], self->GridDimension[1], self->GridDimension[2],
        self->BaryonField[hctx.DensNum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num],
        self->BaryonField[self->NumberOfBaryonFields], hctx.CellWidthTemp, self->Time,
        hctx.DensityUnits, hctx.LengthUnits, MaximumNumberOfNewParticles, self->CellLeftEdge[0][0],
        self->CellLeftEdge[1][0], self->CellLeftEdge[2][0], hctx.GhostZones, HydroMethod,
        PopIIIColorDensityThreshold, NumberOfNewParticles, tg->ParticlePosition[0],
        tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
        tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
        tg->ParticleAttribute[2], tg->ParticleType, hctx.ColorStar);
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
    (self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
     StarClusterRegionLeftEdge, StarClusterRegionRightEdge, self->BaryonField[hctx.DensNum],
     hctx.dmfield, hctx.temperature, self->BaryonField[hctx.Vel1Num],
     self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.cooling_time,
     &self->dtFixed, self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer,
     &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits,
     &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
     self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
     &hctx.MetallicityField, &HydroMethod, &MultiSpecies, &StarClusterFormEfficiency,
     &PopIIIMetalCriticalFraction, &hctx.OverDensityThreshold, &StarClusterLifeTime, &hctx.level,
     &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
     tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
     tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1], tg->ParticleAttribute[0],
     tg->ParticleAttribute[2], tg->ParticleType, &hctx.StarClusterType, &hctx.justburn,
     &RadiativeTransfer, &StarMakerTypeIaSNe,
     (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL, tg->ParticleAttribute[3]);
  }

  if (STARMAKE_METHOD(MBH_PARTICLE)) {
    //---- MASSIVE BLACK HOLE PARTICLE
    //     (particles are put by hand; location picked at MBHInsertLocationFilename,
    //      once MBH particles are inserted throughout the whole grid hierarchy,
    //      turn off MBH creation --> this is done in EvolveLevel at the bottom of the hierarchy)

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    if (mbh_maker(self->GridDimension, self->GridDimension + 1, self->GridDimension + 2, &hctx.size,
                  self->BaryonField[hctx.DensNum], self->BaryonField[hctx.Vel1Num],
                  self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], &self->dtFixed,
                  self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time,
                  &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
                  &MaximumNumberOfNewParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
                  self->CellLeftEdge[2], &hctx.GhostZones, &hctx.level, &NumberOfNewParticles,
                  tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
                  tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2],
                  tg->ParticleMass, tg->ParticleAttribute[0], tg->ParticleAttribute[1],
                  tg->ParticleType, &hctx.MBHParticleType) == FAIL) {
      ENZO_FAIL("Error in mbh_maker.");
    }
  }

  if (STARMAKE_METHOD(SINGLE_SUPERNOVA)) {
    //---- MODIFIED SF ALGORITHM BASED ROUGHLY ON STANDARD VERSION

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    // Convert overdensity threshold to number density.
    // The user provides an o.d. threshold in particles/cc; convert to code units
    // for comparison with Density. We used to include a factor of Mu here (first in
    // the denominator, then in the numerator), though Mu appears hard-coded to 7/5.
    Real odthresh = StarMakerOverDensityThreshold * mh / hctx.DensityUnits;

    // Only form stars on the maximum refinement level

    if (hctx.level == MaximumRefinementLevel) {
      // Call fortran star maker routine

      int metalII = 3 + StarMakerTypeIaSNe;

      FORTRAN_NAME(star_maker_ssn)(
          self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
          self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
          self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
          self->BaryonField[hctx.Vel3Num], &self->dtFixed,
          self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer, &hctx.CellWidthTemp,
          &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits, &hctx.LengthUnits,
          &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles, self->CellLeftEdge[0],
          self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones, &hctx.MetallicityField,
          &HydroMethod, &StarMakerTimeIndependentFormation, &odthresh,
          &StarMakerUseOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass,
          &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
          tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
          tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
          tg->ParticleAttribute[0], tg->ParticleAttribute[2], &StarMakerTypeIaSNe,
          (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
          tg->ParticleAttribute[3], &StarMakerTypeIISNeMetalField,
          (hctx.MetalIINum >= 0) ? self->BaryonField[hctx.MetalIINum] : NULL,
          tg->ParticleAttribute[metalII], &StarMakerMaximumFractionCell);
    }

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++) {
      tg->ParticleType[i] = hctx.NormalStarType;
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
      instant_odthresh *= mh / hctx.DensityUnits;

    FORTRAN_NAME(star_maker7)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], hctx.cooling_time, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer, &hctx.CellWidthTemp,
        &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits, &hctx.LengthUnits,
        &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles, self->CellLeftEdge[0],
        self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones, &hctx.MetallicityField,
        &HydroMethod, &StarMakerMinimumDynamicalTime, &instant_odthresh, &StarMakerMassEfficiency,
        &StarMakerMinimumMass, &hctx.level, &NumberOfNewParticles, &self->NumberOfParticles,
        tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
        tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
        tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
        self->ParticlePosition[0], self->ParticlePosition[1], self->ParticlePosition[2],
        self->ParticleType, &hctx.MBHParticleType, &MBHTurnOffStarFormation, &StarMakerTypeIaSNe,
        (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
        tg->ParticleAttribute[3]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;
  }

  if (STARMAKE_METHOD(SPRINGEL_HERNQUIST_STAR)) {
    //---- Springel & Hernquist 2003 SF algorithm

    enzo::ScratchScope sh_scratch;
    Real *coolingrate = sh_scratch.alloc<Real>(static_cast<std::size_t>(hctx.size));
    for (int coolindex = 0; coolindex < hctx.size; coolindex++) {
      Real cgsdensity = self->BaryonField[hctx.DensNum][coolindex] * hctx.DensityUnits;
      Real *electronguessptr;
      Real electronguess = 0.01;
      electronguessptr = &electronguess;
      coolingrate[coolindex] = self->GadgetCoolingRate(log10(hctx.temperature[coolindex]),
                                                       cgsdensity, electronguessptr, hctx.zred);
    }

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    FORTRAN_NAME(star_maker5)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature, coolingrate,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], hctx.MetalPointer, &hctx.CellWidthTemp,
        &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits, &hctx.LengthUnits,
        &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles, self->CellLeftEdge[0],
        self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones, &hctx.MetallicityField,
        &HydroMethod, &StarMakerMinimumDynamicalTime, &StarMakerOverDensityThreshold,
        &StarMakerSHDensityThreshold, &StarMakerMinimumMass, &hctx.level, &NumberOfNewParticles,
        tg->ParticlePosition[0], tg->ParticlePosition[1], tg->ParticlePosition[2],
        tg->ParticleVelocity[0], tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
        tg->ParticleAttribute[1], tg->ParticleAttribute[0], tg->ParticleAttribute[2],
        &RefineRegionLeftEdge[0], &RefineRegionLeftEdge[1], &RefineRegionLeftEdge[2],
        &RefineRegionRightEdge[0], &RefineRegionRightEdge[1], &RefineRegionRightEdge[2],
        &StarMakerTypeIaSNe, (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL,
        tg->ParticleAttribute[3]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;
  }

  /* H2-regulated star formation. */

  if (STARMAKE_METHOD(H2REG_STAR) && (self->MakeStars || !StarFormationOncePerRootGridTimeStep)) {
    if (self->IdentifySpeciesFields(hctx.DeNum, hctx.HINum, hctx.HIINum, hctx.HeINum, hctx.HeIINum,
                                    hctx.HeIIINum, hctx.HMNum, hctx.H2INum, hctx.H2IINum,
                                    hctx.DINum, hctx.DIINum, hctx.HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    /* If StarFormationOncePerRootGridTimeStep, use the root grid
	 timestep for the star particle creation. Stars are only
	 created once per root level time step. */
    Real TimeStep;
    if (StarFormationOncePerRootGridTimeStep)
      TimeStep = hctx.TopGridTimeStep;
    else
      TimeStep = self->dtFixed;

#ifdef _OPENMP
#pragma omp critical(star_maker_h2reg_rng)
#endif
    FORTRAN_NAME(star_maker_h2reg)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], self->BaryonField[hctx.HINum], hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], &TimeStep, self->BaryonField[self->NumberOfBaryonFields],
        hctx.MetalPointer, &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &MaximumNumberOfNewParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, &hctx.MetallicityField, &HydroMethod,
        &H2StarMakerEfficiency, &H2StarMakerNumberDensityThreshold, &H2StarMakerMinimumMass,
        &H2StarMakerMinimumH2FractionForStarFormation, &H2StarMakerStochastic,
        &H2StarMakerUseSobolevColumn, &H2StarMakerSigmaOverR,
        &H2StarMakerAssumeColdWarmPressureBalance, &H2StarMakerH2DissociationFlux_MW,
        &H2StarMakerH2FloorInColdGas, &H2StarMakerColdGasTemperature, &ran1_init, &hctx.level,
        &self->ID, &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
        tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
        tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
        tg->ParticleAttribute[0], tg->ParticleAttribute[2]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;

    /* If StarFormationOncePerRootGridTimeStep, reset
	 this::MakeStars to 0, to prevent further star formation until
	 next top level time step has been taken. */
    if (StarFormationOncePerRootGridTimeStep)
      self->MakeStars = 0;
  }

  if (STARMAKE_METHOD(DISTR_FEEDBACK)) {
    NumberOfNewParticlesSoFar = NumberOfNewParticles;

    Real *metal_arg = (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer;
    Real *zfield1_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 1] : NULL;
    Real *zfield2_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 2] : NULL;

    FORTRAN_NAME(star_maker10)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, hctx.temperature,
        self->BaryonField[hctx.Vel1Num], self->BaryonField[hctx.Vel2Num],
        self->BaryonField[hctx.Vel3Num], hctx.cooling_time, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], metal_arg, zfield1_arg, zfield2_arg,
        &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits,
        &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
        self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
        &hctx.MetallicityField, &HydroMethod, &StarMakerMinimumDynamicalTime,
        &StarMakerOverDensityThreshold, &StarMakerMassEfficiency, &StarMakerMinimumMass,
        &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
        tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
        tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
        tg->ParticleAttribute[0], tg->ParticleAttribute[2]);

    for (int i = NumberOfNewParticlesSoFar; i < NumberOfNewParticles; i++)
      tg->ParticleType[i] = hctx.NormalStarType;
  }

  if (STARMAKE_METHOD(INDIVIDUAL_STAR) &&
      (self->MakeStars || !StarFormationOncePerRootGridTimeStep)) {
    const Real TimeStep =
        StarFormationOncePerRootGridTimeStep ? hctx.TopGridTimeStep : self->dtFixed;
    if (enzo::star::RunIndividualStarMakerOnGrid(
            *self, hctx.dmfield, hctx.temperature, TimeStep, MaximumNumberOfNewParticles,
            NumberOfNewParticles, *tg, /*color_fields_are_fractions=*/true, hctx.level) == FAIL) {
      ENZO_FAIL("Error in enzo::star::RunIndividualStarMakerOnGrid.\n");
    }
    if (StarFormationOncePerRootGridTimeStep) {
      self->MakeStars = 0;
    }
  }

  /* This creates sink particles which suck up mass off the grid. */

  //    if (STARMAKE_METHOD(SINK_PARTICLE))     printf("   Sink Particle\n");
  //if (level == MaximumRefinementLevel)     printf("   Max Refinement\n");
  if ((STARMAKE_METHOD(SINK_PARTICLE) && hctx.level == MaximumRefinementLevel) ||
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
            pow(RefineBy, hctx.level * MinimumMassForRefinementLevelExponent[method]);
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
        nx_jet = self->ParticleAttribute[3];
        ny_jet = self->ParticleAttribute[4];
        nz_jet = self->ParticleAttribute[5];
      }
#endif
      //printf("      test line\n");
      if (star_maker9(
              self->GridDimension, self->GridDimension + 1, self->GridDimension + 2, &hctx.size,
              self->BaryonField[hctx.DensNum], self->BaryonField[hctx.TENum],
              self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
              self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.Bfieldx,
              hctx.Bfieldy, hctx.Bfieldz, &self->dtFixed,
              self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time,
              &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits, &hctx.LengthUnits,
              &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
              self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
              &ihydro, &DualEnergyFormalism, &SinkParticleMassThreshold, &hctx.level,
              &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
              tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
              tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[0],
              tg->ParticleAttribute[1], tg->ParticleAttribute[2], tg->ParticleType,
              &self->NumberOfParticles, self->ParticlePosition[0], self->ParticlePosition[1],
              self->ParticlePosition[2], self->ParticleVelocity[0], self->ParticleVelocity[1],
              self->ParticleVelocity[2], self->ParticleMass, self->ParticleAttribute[0],
              self->ParticleAttribute[1], self->ParticleAttribute[2], nx_jet, ny_jet, nz_jet,
              self->ParticleType, self->ParticleNumber, &hctx.SimpleSource, &JeansLengthRefinement,
              hctx.temperature, &Gamma, &Mu, &MyProcessorNumber, &NumberOfStarParticles) == FAIL) {
        ENZO_FAIL("Error in star_maker9.\n");
      }
    } else if (StellarWindFeedback || HydroMethod == MHD_RK || HydroMethod == HD_RK ||
               ProblemType == 107) {
      /* set pointer to the wind direction if wind feedback is used*/

      Real *nx_jet = NULL, *ny_jet = NULL, *nz_jet = NULL;
      /*printf("Grid_StarParticleHandler l479 - just made nx_jet etc.\n");*/
#ifdef WINDS
      if (StellarWindFeedback) {
        nx_jet = self->ParticleAttribute[3];
        ny_jet = self->ParticleAttribute[4];
        nz_jet = self->ParticleAttribute[5];
      }
#endif
      //printf("      test line\n");
      // star_maker8 handles RK hydro/MHD, ProblemType 107, and WINDS jet axes
      // (ParticleAttribute[3..5]); non-RK/non-wind runs fall back to sink_maker below.
      if (star_maker8(
              self->GridDimension, self->GridDimension + 1, self->GridDimension + 2, &hctx.size,
              self->BaryonField[hctx.DensNum], self->BaryonField[hctx.TENum],
              self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
              self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.Bfieldx,
              hctx.Bfieldy, hctx.Bfieldz, &self->dtFixed,
              self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time,
              &hctx.zred, &MyProcessorNumber, &hctx.DensityUnits, &hctx.LengthUnits,
              &hctx.VelocityUnits, &hctx.TimeUnits, &MaximumNumberOfNewParticles,
              self->CellLeftEdge[0], self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
              &ihydro, &DualEnergyFormalism, &SinkParticleMassThreshold, &hctx.level,
              &NumberOfNewParticles, tg->ParticlePosition[0], tg->ParticlePosition[1],
              tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
              tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[0],
              tg->ParticleAttribute[1], tg->ParticleAttribute[2], tg->ParticleType,
              &self->NumberOfParticles, self->ParticlePosition[0], self->ParticlePosition[1],
              self->ParticlePosition[2], self->ParticleVelocity[0], self->ParticleVelocity[1],
              self->ParticleVelocity[2], self->ParticleMass, self->ParticleAttribute[0],
              self->ParticleAttribute[1], self->ParticleAttribute[2], nx_jet, ny_jet, nz_jet,
              self->ParticleType, self->ParticleNumber, &hctx.SinkParticleType,
              &JeansLengthRefinement, hctx.temperature, &Gamma, &Mu, &MyProcessorNumber,
              &NumberOfStarParticles) == FAIL) {
        ENZO_FAIL("Error in star_maker8.\n");
      }
    } else {
      // Legacy non-RK/non-wind sink maker using JeansRefinementColdTemperature.
      enzo::print("Grid_StarParticleHandler 784 - sink maker called (NOT STAR_MAKER8)\n");
      if (sink_maker(self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
                     &hctx.size, self->BaryonField[hctx.DensNum], self->BaryonField[hctx.Vel1Num],
                     self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num],
                     &self->dtFixed, self->BaryonField[self->NumberOfBaryonFields],
                     &hctx.CellWidthTemp, &self->Time, &hctx.zred, &MyProcessorNumber,
                     &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
                     &MaximumNumberOfNewParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
                     self->CellLeftEdge[2], &hctx.GhostZones, &ihydro, &SinkParticleMassThreshold,
                     &hctx.level, &NumberOfNewParticles, tg->ParticlePosition[0],
                     tg->ParticlePosition[1], tg->ParticlePosition[2], tg->ParticleVelocity[0],
                     tg->ParticleVelocity[1], tg->ParticleVelocity[2], tg->ParticleMass,
                     tg->ParticleAttribute[0], tg->ParticleAttribute[1], tg->ParticleType,
                     &self->NumberOfParticles, self->ParticlePosition[0], self->ParticlePosition[1],
                     self->ParticlePosition[2], self->ParticleVelocity[0],
                     self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
                     self->ParticleAttribute[0], self->ParticleAttribute[1], self->ParticleType,
                     &hctx.SinkParticleType, &JeansLengthRefinement, hctx.temperature,
                     &JeansRefinementColdTemperature) == FAIL) {
        ENZO_FAIL("Error in sink_maker.\n");
      }
    }

    /* Delete any merged particles (Mass == FLOAT_UNDEFINED) */

    for (int n = 0; n < self->NumberOfParticles; n++)
      if (self->ParticleType[n] == hctx.SinkParticleType &&
          self->ParticleMass[n] == FLOAT_UNDEFINED) {
#ifdef _OPENMP
#pragma omp atomic
#endif
        NumberOfStarParticles--;
      }

    self->CompactMarkedParticles();

  }  // ENDIF sinks

  /* If not set in the above routine, then set the metal fraction to zero. */

  int NoMetallicityAttribute = STARMAKE_METHOD(SINK_PARTICLE);
  if ((hctx.MetallicityField == FALSE || NoMetallicityAttribute) &&
      !STARMAKE_METHOD(INDIVIDUAL_STAR) && NumberOfParticleAttributes > 2)
    for (int i = 0; i < NumberOfNewParticles; i++)
      tg->ParticleAttribute[2][i] = 0.0;

  // Step 3: Enroll newly formed particles into this grid and free temp grid.
  /* Move any new particles into their new homes. */

  if (NumberOfNewParticles > 0) {
    if (debug)
      enzo::print("Grid_StarParticleHandler: New StarParticles = {}\n", NumberOfNewParticles);

    /* Set the particle numbers.  The correct indices will be assigned in
       CommunicationUpdateStarParticleCount in StarParticleFinalize later. */

    for (int i = 0; i < NumberOfNewParticles; i++)
      tg->ParticleNumber[i] = INT_UNDEFINED;

    /* Move Particles into this grid (set cell size) using the fake grid. */

    tg->NumberOfParticles = NumberOfNewParticles;
    if (enzo_omp::in_parallel() && self->IsStoreBackedParticleSlice() &&
        STARFEED_METHOD(NORMAL_STAR)) {
      StripMhdEnergy(self, hctx);
      Real tg_justburn = Real(0.0);
      FORTRAN_NAME(star_feedback2)(
          self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
          self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
          self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
          self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
          &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
          self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time,
          &hctx.zred, &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
          &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
          &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
          &NumberOfNewParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
          self->CellLeftEdge[2], &hctx.GhostZones, tg->ParticlePosition[0], tg->ParticlePosition[1],
          tg->ParticlePosition[2], tg->ParticleVelocity[0], tg->ParticleVelocity[1],
          tg->ParticleVelocity[2], tg->ParticleMass, tg->ParticleAttribute[1],
          tg->ParticleAttribute[0], tg->ParticleAttribute[2], tg->ParticleType, &tg_justburn,
          &CRModel, &CRFeedback, (CRModel ? self->BaryonField[hctx.CRNum] : NULL));
      hctx.justburn += tg_justburn;
    }
    for (int dim = 0; dim < self->GridRank; dim++) {
      tg->CellWidth[dim] = new FLOAT[1];
      tg->CellWidth[dim][0] = self->CellWidth[dim][0];
    }
    self->IngestNewParticlesFromTempGrid(tg);
    self->MarkHasNewParticlesForIndex();

  }  // end: if (NumberOfNewParticles > 0)

  /* Clean up and keep it quiet. */

  delete tg;  // temporary grid

  //    if (debug) printf("StarParticle: end\n");
}

// Run all enabled stellar feedback kernels and restore grid state before exit.
//
// Purpose: Ensure MHD specific magnetic energy is stripped even when creation was
// skipped, invoke optional emissivity and enabled star_feedback* routines, record
// integrated star formation, restore volumetric magnetic energy 0.5*B^2 using the
// updated density, convert colour fields back to densities, and release the
// refinement-flag slot.
//
// Algorithm Steps:
//   Step 1: Strip MHD energy if creation did not run; compute optional EMISSIVITY.
//   Step 2: Dispatch enabled feedback routines (NORMAL_STAR, MOM_STAR,
//           UNIGRID_STAR, KRAVTSOV_STAR, SINGLE_SUPERNOVA, INSTANT_STAR,
//           SPRINGEL_HERNQUIST_STAR, DISTR_FEEDBACK, PN/SNIa).
//   Step 3: Atomically add hctx.justburn to RadiationData.IntegratedStarFormation.
//   Step 4: Restore 0.5*B^2/rho, convert colour fractions back to densities, free
//           the temporary mask slot, and stop LCAPERF.
//
// Residency & Conservation: Preserves volumetric magnetic energy across mass
// updates and balances every LCAPERF_START issued by PrepareStarHandlerContext.
void StarParticleHandlerAccess::ExecuteStarParticleFeedbackAndRestore(grid *self,
                                                                      StarHandlerGridCtx &hctx) {
  /* Ensure magnetic energy is stripped before feedback routines modify density
     even when StarParticleCreation == 0. */
  // Step 1: Ensure MHD energy is stripped and run optional emissivity.
  StripMhdEnergy(self, hctx);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0) {
    /* where values of the emissivity field is calculated */

    int EtaNum = FindField(Emissivity0, self->FieldType, self->NumberOfBaryonFields);
    if (EtaNum >= 0) {
      CalcEmiss(self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
                self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
                self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
                self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num],
                (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer,
                &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
                self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time,
                &hctx.zred, &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits,
                &hctx.TimeUnits, &StarEnergyToThermalFeedback, &StarMassEjectionFraction,
                &StarMetalYield, &self->NumberOfParticles, self->CellLeftEdge[0],
                self->CellLeftEdge[1], self->CellLeftEdge[2], &hctx.GhostZones,
                self->ParticlePosition[0], self->ParticlePosition[1], self->ParticlePosition[2],
                self->ParticleVelocity[0], self->ParticleVelocity[1], self->ParticleVelocity[2],
                self->ParticleMass, self->ParticleAttribute[1], self->ParticleAttribute[0],
                self->ParticleAttribute[2], &hctx.justburn, self->BaryonField[EtaNum],
                hctx.dtLevelAbove);
    }
  }
#endif

  /* ------------------------------------------------------------------- */
  /* 2) StarParticle feedback. */
  // Step 2: Dispatch across enabled stellar feedback algorithms.

  if (STARFEED_METHOD(NORMAL_STAR)) {
    //---- THIS IS THE MODIFIED STAR FORMATION ALGORITHM

    FORTRAN_NAME(star_feedback2)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
        &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time, &hctx.zred,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, &hctx.justburn, &CRModel, &CRFeedback,
        (CRModel ? self->BaryonField[hctx.CRNum] : NULL));

  }  // end: if NORMAL_STAR

  if (STARFEED_METHOD(MOM_STAR)) {
    //---- UNIGRID (NON-JEANS MASS) VERSION WITH MOMENTUM

    // Compute mu across grid
    enzo::ScratchScope mom_scratch;
    Real *mu_field = mom_scratch.alloc<Real>(static_cast<std::size_t>(hctx.size));
    for (int k = self->GridStartIndex[2]; k <= self->GridEndIndex[2]; k++) {
      for (int j = self->GridStartIndex[1]; j <= self->GridEndIndex[1]; j++) {
        for (int i = self->GridStartIndex[0]; i <= self->GridEndIndex[0]; i++) {
          int index =
              i + j * self->GridDimension[0] + k * self->GridDimension[0] * self->GridDimension[1];
          mu_field[index] = 0.0;
          // calculate mu

          if (MultiSpecies == 0) {
            mu_field[index] = Mu;
          } else {
            if (self->IdentifySpeciesFields(hctx.DeNum, hctx.HINum, hctx.HIINum, hctx.HeINum,
                                            hctx.HeIINum, hctx.HeIIINum, hctx.HMNum, hctx.H2INum,
                                            hctx.H2IINum, hctx.DINum, hctx.DIINum,
                                            hctx.HDINum) == FAIL) {
              ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
            }

            mu_field[index] =
                self->BaryonField[hctx.DeNum][index] + self->BaryonField[hctx.HINum][index] +
                self->BaryonField[hctx.HIINum][index] +
                (self->BaryonField[hctx.HeINum][index] + self->BaryonField[hctx.HeIINum][index] +
                 self->BaryonField[hctx.HeIIINum][index]) /
                    4.0;
            if (MultiSpecies > 1) {
              mu_field[index] +=
                  self->BaryonField[hctx.HMNum][index] +
                  (self->BaryonField[hctx.H2INum][index] + self->BaryonField[hctx.H2IINum][index]) /
                      2.0;
            }
            if (MultiSpecies > 2) {
              mu_field[index] +=
                  (self->BaryonField[hctx.DINum][index] + self->BaryonField[hctx.DIINum][index]) /
                      2.0 +
                  (self->BaryonField[hctx.HDINum][index] / 3.0);
            }
          }
        }
      }
    }

    // Pass cell-wise mean molecular weight `mu_field` (H, He, optional H2/D/HD) plus
    // optional MultiMetals companion fields and kinetic momentum fraction.
    Real *metal_arg = (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer;
    Real *zfield1_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 1] : NULL;
    Real *zfield2_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 2] : NULL;

    FORTRAN_NAME(star_feedback3mom)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], mu_field, hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], metal_arg, zfield1_arg,
        zfield2_arg, &DualEnergyFormalism, &hctx.MetallicityField, &MultiMetals, &HydroMethod,
        &self->dtFixed, self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp,
        &self->Time, &hctx.zred, &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits,
        &hctx.TimeUnits, &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, &hctx.justburn, &StarFeedbackKineticFraction,
        &StarMakerExplosionDelayTime);

  }  // end: if UNIGRID_STAR

  if (STARFEED_METHOD(UNIGRID_STAR)) {
    //---- UNIGRID (NON-JEANS MASS) VERSION

    Real *metal_arg = (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer;
    Real *zfield1_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 1] : NULL;
    Real *zfield2_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 2] : NULL;

    FORTRAN_NAME(star_feedback3)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], metal_arg, zfield1_arg,
        zfield2_arg, &DualEnergyFormalism, &hctx.MetallicityField, &MultiMetals, &HydroMethod,
        &self->dtFixed, self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp,
        &self->Time, &hctx.zred, &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits,
        &hctx.TimeUnits, &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, &hctx.justburn, &CRModel, &CRFeedback,
        (CRModel ? self->BaryonField[hctx.CRNum] : NULL));

  }  // end: if UNIGRID_STAR

  if (STARFEED_METHOD(KRAVTSOV_STAR)) {
    //---- KRAVTSOV STAR FORMATION ALGORITHM

    FORTRAN_NAME(star_feedback4)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
        &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time, &hctx.zred,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType);

  }  // end: if KRAVSTOV STAR

  if (STARFEED_METHOD(SINGLE_SUPERNOVA)) {  // John Forbes - Dec. 2013
    // Previous guard: STARFEED_METHOD(SINGLE_SUPERNOVA) && level==MaximumRefinementLevel

#define NO_PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK
    int xindex, yindex, zindex;
    for (int i = 0; i < self->NumberOfParticles; i++) {
      xindex =
          (int)((self->ParticlePosition[0][i] - self->CellLeftEdge[0][0]) / hctx.CellWidthTemp);
      yindex =
          (int)((self->ParticlePosition[1][i] - self->CellLeftEdge[1][0]) / hctx.CellWidthTemp);
      zindex =
          (int)((self->ParticlePosition[2][i] - self->CellLeftEdge[2][0]) / hctx.CellWidthTemp);

      if (xindex < 0 || xindex > self->GridDimension[0] || yindex < 0 ||
          yindex > self->GridDimension[1] || zindex < 0 || zindex > self->GridDimension[2])
        enzo::print(stdout,
                    "particle out of grid (C level); xind, yind, zind, level = {}, {}, {}, {}\n",
                    xindex, yindex, zindex, hctx.level);
    }
#endif

    //----  Truly stochastic star formation and Supernovae.

    enzo::ScratchScope ssn_scratch;
    const std::size_t npart_s = static_cast<std::size_t>(self->NumberOfParticles);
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

    for (int i = 0; i < self->NumberOfParticles; ++i) {
      if (self->ParticleType[i] == PARTICLE_TYPE_STAR ||
          self->ParticleType[i] == PARTICLE_TYPE_MUST_REFINE)
        if ((self->Time - self->ParticleAttribute[0][i]) < 3.7e7 * year / hctx.TimeUnits) {
          soonestExplosion[i] = -1.0;

        // Seed the RNG for this particle.  This allows us to
        // reproduceably calculate the SN properties of each
        // particle each timestep.
#ifdef _OPENMP
#pragma omp critical(star_feedback_ssn_rng)
#endif
          {
            mt_init(self->ParticleNumber[i]);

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

                delayTime *= year / hctx.TimeUnits;  // convert years -> seconds -> code units.
                Real relativeTime =
                    self->Time - self->ParticleAttribute[0][i];  // in simulation units.
                if (delayTime > relativeTime && delayTime < relativeTime + self->dtFixed) {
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
                if (relativeTime < delayTime + 0.1 * Myr_s / hctx.TimeUnits) {
                  // refine!
                  self->ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
                } else {
                  self->ParticleType[i] = PARTICLE_TYPE_STAR;
                }
              }
              if (explosionFlag[i] == -1)
                explosionFlag[i] = 0;
            }
          }
        }
    }

    // Type II SN metal fraction sits in ParticleAttribute[3 + StarMakerTypeIaSNe]
    // after optional Type Ia metadata; s49_tot carries 10^49 ionizing photons s^-1.
    int metalII = 3 + StarMakerTypeIaSNe;

    FORTRAN_NAME(star_feedback_ssn)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
        &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time, &hctx.zred,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &StarMetalYield, &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, &hctx.level, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, explosionFlag, &StarMakerMinimumMass, willExplode, soonestExplosion,
        &Mu, &hctx.TemperatureUnits,
        (hctx.MetalIINum >= 0) ? self->BaryonField[hctx.MetalIINum] : NULL,
        self->ParticleAttribute[metalII], &StarMakerTypeIISNeMetalField, s49_tot,
        &MaximumRefinementLevel, &StarFeedbackDistRadius, &StarFeedbackDistCellStep,
        &StarFeedbackDistTotalCells);
  }

  if (STARFEED_METHOD(INSTANT_STAR)) {
    // check whether the particles are correctly located in grids
    // Ji-hoon Kim in Nov.2009

#define NO_PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK
    int xindex, yindex, zindex;
    for (int i = 0; i < self->NumberOfParticles; i++) {
      xindex =
          (int)((self->ParticlePosition[0][i] - self->CellLeftEdge[0][0]) / hctx.CellWidthTemp);
      yindex =
          (int)((self->ParticlePosition[1][i] - self->CellLeftEdge[1][0]) / hctx.CellWidthTemp);
      zindex =
          (int)((self->ParticlePosition[2][i] - self->CellLeftEdge[2][0]) / hctx.CellWidthTemp);

      if (xindex < 0 || xindex > self->GridDimension[0] || yindex < 0 ||
          yindex > self->GridDimension[1] || zindex < 0 || zindex > self->GridDimension[2])
        enzo::print(stdout,
                    "particle out of grid (C level); xind, yind, zind, level = {}, {}, {}, {}\n",
                    xindex, yindex, zindex, hctx.level);
    }
#endif

    //---- MODIFIED SF ALGORITHM (NO-JEANS MASS, NO dt DEPENDENCE, NO STOCHASTIC SF)

    Real mbhradius = MBHFeedbackThermalRadius * pc_cm / hctx.LengthUnits;

    FORTRAN_NAME(star_feedback7)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
        &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time, &hctx.zred,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, &hctx.level, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, &hctx.justburn, &hctx.MBHParticleType, &mbhradius);
  }

  if (STARFEED_METHOD(SPRINGEL_HERNQUIST_STAR)) {
    //---- SPRINGEL & HERNQUIST ALGORITHM

    FORTRAN_NAME(star_feedback5)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
        &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time, &hctx.zred,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &StarMetalYield, &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType);
    //fprintf(stderr,"After feedback is called");

  }  // end: if (StarParticleFeedback == 5)

  if (STARFEED_METHOD(DISTR_FEEDBACK)) {
    Real *metal_arg = (hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum] : hctx.MetalPointer;
    Real *zfield1_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 1] : NULL;
    Real *zfield2_arg =
        (MultiMetals && hctx.MetalNum >= 0) ? self->BaryonField[hctx.MetalNum + 2] : NULL;

    FORTRAN_NAME(star_feedback10)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], metal_arg, zfield1_arg,
        zfield2_arg, &DualEnergyFormalism, &hctx.MetallicityField, &MultiMetals, &HydroMethod,
        &self->dtFixed, self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp,
        &self->Time, &hctx.zred, &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits,
        &hctx.TimeUnits, &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, &hctx.justburn);
  }

  // Delayed PN and Type Ia SN feedback runs independently of StarParticleFeedback,
  // reusing StarFeedbackDist* and writing optional Ia ejecta to MetalIaNum.
  if (StarMakerTypeIaSNe == 1 || StarMakerPlanetaryNebulae == 1) {
    FORTRAN_NAME(star_feedback_pn_snia)(
        self->GridDimension, self->GridDimension + 1, self->GridDimension + 2,
        self->BaryonField[hctx.DensNum], hctx.dmfield, self->BaryonField[hctx.TENum],
        self->BaryonField[hctx.GENum], self->BaryonField[hctx.Vel1Num],
        self->BaryonField[hctx.Vel2Num], self->BaryonField[hctx.Vel3Num], hctx.MetalPointer,
        &DualEnergyFormalism, &hctx.MetallicityField, &HydroMethod, &self->dtFixed,
        self->BaryonField[self->NumberOfBaryonFields], &hctx.CellWidthTemp, &self->Time, &hctx.zred,
        &hctx.DensityUnits, &hctx.LengthUnits, &hctx.VelocityUnits, &hctx.TimeUnits,
        &StarEnergyToThermalFeedback, &StarMassEjectionFraction, &StarMetalYield,
        &StarFeedbackDistRadius, &StarFeedbackDistCellStep, &StarFeedbackDistTotalCells,
        &self->NumberOfParticles, self->CellLeftEdge[0], self->CellLeftEdge[1],
        self->CellLeftEdge[2], &hctx.GhostZones, self->ParticlePosition[0],
        self->ParticlePosition[1], self->ParticlePosition[2], self->ParticleVelocity[0],
        self->ParticleVelocity[1], self->ParticleVelocity[2], self->ParticleMass,
        self->ParticleAttribute[1], self->ParticleAttribute[0], self->ParticleAttribute[2],
        self->ParticleType, &hctx.justburn, &StarMakerPlanetaryNebulae, &StarMakerTypeIaSNe,
        (hctx.MetalIaNum >= 0) ? self->BaryonField[hctx.MetalIaNum] : NULL);
  }

  // Step 3: Accumulate integrated star formation.
  if (hctx.justburn != 0.0) {
#ifdef _OPENMP
#pragma omp atomic
#endif
    RadiationData.IntegratedStarFormation += hctx.justburn;
  }

  /* Restore magnetic energy to total energy using the post-creation/feedback density
     so volumetric magnetic energy 0.5*B^2 remains invariant under gas mass changes. */
  // Step 4: Restore magnetic energy, colour densities, and temp mask slot.
  if (hctx.mhd_energy_stripped) {
    for (int n = 0; n < hctx.size; n++) {
      self->BaryonField[hctx.TENum][n] += enzo::eos::magnetic_specific(
          self->BaryonField[hctx.DensNum][n], self->BaryonField[hctx.B1Num][n],
          self->BaryonField[hctx.B2Num][n], self->BaryonField[hctx.B3Num][n], true);
    }
  }

  /* Convert the species back from fractional densities to real densities. */

  self->ConvertColorFieldsFromFractions();

  /* Clean up. */

  self->FreeBaryonFieldSlot(self->NumberOfBaryonFields);  // refinement flag field

  //if (debug) printf("StarParticle: end\n");

  LCAPERF_STOP("grid_StarParticleHandler");
}

}  // namespace enzo::star

// Coordinate per-grid star particle creation and feedback on GPU or host.
//
// Purpose: Top-level driver in the EvolveLevel star-formation pipeline. Attempts
// GPU-resident fast paths before falling back to host preparation, creation, and
// feedback phases backed by a single grid-scoped enzo::ScratchScope.
//
// Algorithm Steps:
//   Step 1: Return early when star physics are disabled, grid is remote, or there
//           are no baryon fields.
//   Step 2: Try the GPU NORMAL_STAR creation/feedback fast path.
//   Step 3: Run the GPU POP3/STAR_CLUSTER/INDIVIDUAL_STAR empty-grid pre-filter.
//   Step 4: Own a ScratchScope and execute PrepareStarHandlerContext,
//           ExecuteStarParticleCreation, and ExecuteStarParticleFeedbackAndRestore.
//
// Residency & Concurrency: Owns the ScratchScope covering all host phase pointers
// so no scratch allocation expires before feedback and restoration complete.
int grid::StarParticleHandler(HierarchyEntry *SubgridPointer, int level, Real dtLevelAbove,
                              Real TopGridTimeStep) {
  // Step 1: Skip disabled, remote, or baryon-free grids.
  if (!StarParticleCreation && !StarParticleFeedback)
    return SUCCESS;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  // Step 2: Try GPU-resident NORMAL_STAR creation/feedback fast path.
  if (enzo::star::StarParticleHandlerAccess::TryStarParticleHandlerNormalStarDevice(
          this, SubgridPointer, level, TopGridTimeStep)) {
    return SUCCESS;
  }

  // Step 3: GPU-resident pre-filter for POP3_STAR / STAR_CLUSTER / INDIVIDUAL_STAR.
  /* GPU-resident fast pre-filter for POP3_STAR / STAR_CLUSTER / INDIVIDUAL_STAR creation:
     none of these methods executes feedback inside Grid_StarParticleHandler, and all require
     an unrefined cell exceeding the overdensity threshold. When 0 candidate cells exist
     (99.9%+ of grids), return immediately with 0 B kBaryons / kParticles D2H. */
  const int pop3_cluster_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER) | (1 << INDIVIDUAL_STAR);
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

    // Skip STAR_CLUSTER grids outside the active region box; otherwise run the device
    // filter on read-only kBaryons (4-byte count D2H, zero host copy on empty grids).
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
      // Memoize density units per timestamp and scan active cells for OverDensityThreshold.
      Real OverDensityThreshold = 0;
      bool req_div = false;
      ComputeStarCandidateFilterCriteria(DensityUnits, OverDensityThreshold, req_div);

      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const FLOAT parent_dx[3] = {CellWidth[0][0], CellWidth[1][0], CellWidth[2][0]};
      std::vector<enzo::star::SubgridBox> sub_boxes;
      AppendOverlappingChildSubgridBoxes(SubgridPointer, GridLeftEdge, GridRightEdge, parent_dx,
                                         GridStartIndex, GridEndIndex, sub_boxes);

      // MHD slots are omitted because the POP3/cluster/individual pre-filter only
      // inspects density, optional velocity divergence, and child-subgrid overlap.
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
      fprm.check_div = req_div ? 1 : 0;
      fprm.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      fprm.dual_energy = DualEnergyFormalism ? 1 : 0;
      fprm.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
      fprm.rho_thresh = OverDensityThreshold;
      std::vector<enzo::star::StarCandidateCell> cands;
      cand_count = enzo::star::FilterStarCandidatesDevice(
          this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), fprm, sub_boxes, cands, true);
    }

    // Zero candidates guarantees no creation or feedback here; reset MakeStars under
    // once-per-root-step mode before returning.
    if (cand_count == 0) {
      if (StarFormationOncePerRootGridTimeStep)
        this->MakeStars = 0;
      LCAPERF_STOP("grid_StarParticleHandler");
      return SUCCESS;
    }
    LCAPERF_STOP("grid_StarParticleHandler");
  }

  // Step 3b: Host CPU fast pre-filter for POP3_STAR / STAR_CLUSTER / INDIVIDUAL_STAR
  // (mirrors Step 3 GPU pre-filter: avoids allocating temp grid + ComputeTemperatureField +
  // ComputeCoolingTime across 99.9%+ of grids that have zero cells above OverDensityThreshold).
  bool cpu_pop3_cluster_only = !enzo::target::gpu_active() && (GridRank == 3) &&
                               (StarParticleCreation != 0) &&
                               ((StarParticleCreation & ~pop3_cluster_mask) == 0) &&
                               ((StarParticleFeedback & ~pop3_cluster_mask) == 0) &&
                               (StarMakerTypeIaSNe == 0) && (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    cpu_pop3_cluster_only = false;
#endif
  if (cpu_pop3_cluster_only) {
    if (StarParticleCreation == (1 << STAR_CLUSTER)) {
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        if (StarClusterRegionLeftEdge[d] >= GridRightEdge[d] ||
            StarClusterRegionRightEdge[d] <= GridLeftEdge[d]) {
          return SUCCESS;
        }
      }
    }
    if (!(this->MakeStars || !StarFormationOncePerRootGridTimeStep)) {
      return SUCCESS;
    }
    int DensNum =
        (FieldType[0] == Density) ? 0 : FindField(Density, FieldType, NumberOfBaryonFields);
    if (DensNum >= 0 && BaryonField[DensNum] != NULL) {
      struct StarFilterUnitsMemo {
        bool valid = false;
        FLOAT time = FLOAT(0.0);
        Real dens_units = Real(1.0);
      };
      thread_local StarFilterUnitsMemo units_memo;
      if (!units_memo.valid || units_memo.time != Time) {
        Real d_u = 1, l_u = 1, t_u = 1, ti_u = 1, v_u = 1;
        if (GetUnits(&d_u, &l_u, &t_u, &ti_u, &v_u, Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        units_memo.dens_units = d_u;
        units_memo.time = Time;
        units_memo.valid = true;
      }
      // Memoize density units per timestamp and scan active cells for OverDensityThreshold.
      Real OverDensityThreshold = 0;
      bool req_div = false;
      ComputeStarCandidateFilterCriteria(units_memo.dens_units, OverDensityThreshold, req_div);
      const Real *const rho = BaryonField[DensNum];
      const int d0 = GridDimension[0];
      const int plane = d0 * GridDimension[1];
      const int gs0 = GridStartIndex[0], ge0 = GridEndIndex[0];
      const int gs1 = GridStartIndex[1], ge1 = GridEndIndex[1];
      const int gs2 = GridStartIndex[2], ge2 = GridEndIndex[2];
      bool has_cand = false;
      for (int k = gs2; k <= ge2 && !has_cand; ++k) {
        const int kbase = k * plane;
        for (int j = gs1; j <= ge1 && !has_cand; ++j) {
          const Real *const row = rho + kbase + j * d0;
          Real rmax = Real(0.0);
          for (int i = gs0; i <= ge0; ++i) {
            if (row[i] > rmax) {
              rmax = row[i];
            }
          }
          if (rmax >= OverDensityThreshold) {
            has_cand = true;
          }
        }
      }
      if (!has_cand) {
        if (StarFormationOncePerRootGridTimeStep) {
          this->MakeStars = 0;
        }
        return SUCCESS;
      }
    }
  }

  // Step 4: Host prepare, creation, and feedback phases sharing one ScratchScope.
  enzo::ScratchScope scratch;
  enzo::star::StarHandlerGridCtx hctx;
  hctx.SubgridPointer = SubgridPointer;
  hctx.level = level;
  hctx.dtLevelAbove = dtLevelAbove;
  hctx.TopGridTimeStep = TopGridTimeStep;
  hctx.scratch = &scratch;

  if (!enzo::star::StarParticleHandlerAccess::PrepareStarHandlerContext(this, hctx)) {
    return SUCCESS;
  }

  enzo::star::StarParticleHandlerAccess::ExecuteStarParticleCreation(this, hctx);
  enzo::star::StarParticleHandlerAccess::ExecuteStarParticleFeedbackAndRestore(this, hctx);
  return SUCCESS;
}

// Batched GPU pre-filter across a level's grids for POP3_STAR, STAR_CLUSTER, and
// INDIVIDUAL_STAR creation, flagging empty grids to skip host StarParticleHandler work.
//
// Purpose & Pipeline Role: Called ahead of per-grid StarParticleHandler dispatch on a
// level so grids with zero unrefined candidate cells avoid host baryon/particle copies
// and preparation overhead.
//
// Governing Criteria: Uses ComputeStarCandidateFilterCriteria (code-unit density
// threshold, including n_H or 0.45 * m_H INDIVIDUAL_STAR scaling, and velocity
// divergence flag) plus AppendOverlappingChildSubgridBoxes to match the single-grid
// pre-filter and ZERO_UNDER_SUBGRID_FIELD masking identically.
//
// Algorithm Steps:
//   Step 1: Initialize `skip_star_out` and reject ineligible GPU/physics modes
//           (including StarFormationOncePerRootGridTimeStep, non-POP3/cluster/indiv
//           creation or feedback bits, Ia/PN, and EMISSIVITY).
//   Step 2: Gather owned 3D grids with baryon fields, lazily caching GetUnits per
//           unique grid time, and pack device slabs plus child-subgrid slices into
//           contiguous `batch_grids` and `all_subs` arrays.
//   Step 3: Run FilterStarCandidatesBatchDevice and mark `skip_star_out[g] = 1` only
//           for evaluated grids that returned zero candidates.
//
// Residency & Invariants: Calls RequireOnDevice(kBaryons, kReadOnly) without forcing
// host transfers. Returns false if batching is ineligible (caller must run all grids).
// Non-batched grids (remote, non-3D, null slab) remain 0 so callers still visit them.
namespace {

struct StarFilterLevelCache {
  bool valid = false;
  int dev = -1;
  int level = -1;
  int num_grids = 0;
  std::uint64_t lvl_gen = 0;
  std::uint64_t child_gen = 0;
  std::uint64_t lvl_sib_ep = 0;
  std::uint64_t child_sib_ep = 0;
  const grid *first_grid = nullptr;
  std::uint64_t first_grid_id = 0;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  void *h_flags_pinned = nullptr;
  std::size_t h_flags_bytes = 0;
  enzo::star::StarCandidateBatchGrid *d_grids = nullptr;
  const enzo::batch::BatchTile *d_tiles = nullptr;
  const enzo::star::SubgridBox *d_subs = nullptr;
  std::uint8_t *d_flags = nullptr;
  std::size_t ntiles = 0;
  std::vector<enzo::star::StarCandidateBatchGrid> h_grids;
  std::vector<int> batch_gidx;
  std::vector<grid *> grids_ptr;
  std::vector<std::uint64_t> grid_ids;

  void release() noexcept {
    if (d_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_slab, slab_bytes);
      d_slab = nullptr;
      slab_bytes = 0;
    }
    if (h_flags_pinned != nullptr) {
      enzo::device_pool::free_host_slab(h_flags_pinned, h_flags_bytes);
      h_flags_pinned = nullptr;
      h_flags_bytes = 0;
    }
    d_grids = nullptr;
    d_tiles = nullptr;
    d_subs = nullptr;
    d_flags = nullptr;
    ntiles = 0;
    valid = false;
  }
};

constexpr int kStarFilterCacheSlots = 16;
static StarFilterLevelCache g_star_filter_cache[kStarFilterCacheSlots];
static std::uint64_t g_star_filter_lru = 0;
static bool g_star_filter_evictor_reg = false;

void ensure_star_filter_evictor_registered() {
  if (!g_star_filter_evictor_reg) {
    g_star_filter_evictor_reg = true;
    enzo::device_pool::register_vram_cache_evictor([]() noexcept {
      for (int si = 0; si < kStarFilterCacheSlots; ++si) {
        g_star_filter_cache[si].release();
      }
    });

  }
}

}  // namespace

bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], int NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out) {
  // Step 1: Zero output mask and bail out for unsupported GPU or physics modes
  // (once-per-root-step mode requires per-grid MakeStars state updates).
  skip_star_out.assign(static_cast<std::size_t>(NumberOfGrids > 0 ? NumberOfGrids : 0), 0);
  if (!enzo::target::gpu_active() || NumberOfGrids <= 0 || Grids == NULL)
    return false;
  if (StarFormationOncePerRootGridTimeStep)
    return false;

  const int pop3_cluster_mask = (1 << POP3_STAR) | (1 << STAR_CLUSTER) | (1 << INDIVIDUAL_STAR);
  bool ok = (StarParticleCreation != 0) && ((StarParticleCreation & ~pop3_cluster_mask) == 0) &&
            ((StarParticleFeedback & ~pop3_cluster_mask) == 0) && (StarMakerTypeIaSNe == 0) &&
            (StarMakerPlanetaryNebulae == 0);
#ifdef EMISSIVITY
  if (StarMakerEmissivityField > 0)
    ok = false;
#endif
  if (!ok)
    return false;

  const int dev = enzo::target::target_device();
  grid *fg = (Grids[0] != NULL) ? Grids[0]->GridData : NULL;
  const int lvl = (fg != NULL) ? fg->GetLevel() : -1;
  const bool can_cache =
#if defined(ENZO_GPU_GRAPHS)
      (fg != NULL && lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY &&
       !enzo::target::unified_memory_compiled() && enzo::graph::graphs_enabled());
#else
      false;
#endif
  const std::uint64_t fg_id = (fg != NULL) ? fg->GetGridInstanceID() : 0u;
  const std::uint64_t lvl_gen =
      can_cache ? enzo::device_pool::level_epoch_cache_generation(lvl) : 0u;
  const std::uint64_t child_gen =
      (can_cache && lvl + 1 < MAX_DEPTH_OF_HIERARCHY)
          ? enzo::device_pool::level_epoch_cache_generation(lvl + 1)
          : 0u;
  const std::uint64_t lvl_sib_ep = can_cache ? GetLevelSiblingEpoch(lvl) : 0u;
  const std::uint64_t child_sib_ep =
      (can_cache && lvl + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(lvl + 1) : 0u;

  int cache_slot = -1;
  if (can_cache) {
    ensure_star_filter_evictor_registered();
    const int active_slots = enzo::device_pool::vram_cache_max_slots(kStarFilterCacheSlots);
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < active_slots; ++si) {
      const StarFilterLevelCache &cand = g_star_filter_cache[si];
      const std::uint64_t c_lg =
          (cand.valid && cand.level >= 0)
              ? enzo::device_pool::level_epoch_cache_generation(cand.level)
              : 0u;
      const std::uint64_t c_cg =
          (cand.valid && cand.level >= 0 && cand.level + 1 < MAX_DEPTH_OF_HIERARCHY)
              ? enzo::device_pool::level_epoch_cache_generation(cand.level + 1)
              : 0u;
      if (!cand.valid || cand.lvl_gen != c_lg || cand.child_gen != c_cg) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.level == lvl && cand.num_grids == NumberOfGrids &&
          cand.lvl_gen == lvl_gen && cand.child_gen == child_gen &&
          cand.lvl_sib_ep == lvl_sib_ep && cand.child_sib_ep == child_sib_ep &&
          cand.first_grid == fg && cand.first_grid_id == fg_id) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
#if defined(ENZO_GPU_GRAPHS)
    StarFilterLevelCache &c = g_star_filter_cache[cache_slot];
    if (c.valid && c.dev == dev && c.level == lvl && c.num_grids == NumberOfGrids &&
        c.lvl_gen == lvl_gen && c.child_gen == child_gen && c.lvl_sib_ep == lvl_sib_ep &&
        c.child_sib_ep == child_sib_ep && c.first_grid == fg && c.first_grid_id == fg_id) {
      const FLOAT ref_time = fg->ReturnTime();
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   ref_time) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }
      Real OverDensityThreshold = PopIIIOverDensityThreshold;
      bool require_div = false;
      ComputeStarCandidateFilterCriteria(DensityUnits, OverDensityThreshold, require_div);
      const int chk_div_i = require_div ? 1 : 0;

      bool hit = true;
      bool grids_dirty = false;
      const std::size_t nb = c.h_grids.size();
      if (NumberOfProcessors > 1) {
        std::size_t cur_loc = 0u;
        for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
          if (Grids[g1] != NULL && Grids[g1]->GridData != NULL &&
              Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
              Grids[g1]->GridData->ReturnNumberOfBaryonFields() > 0) {
            ++cur_loc;
          }
        }
        if (cur_loc != nb) {
          hit = false;
        }
      }
      for (std::size_t bi = 0; hit && bi < nb; ++bi) {
        const int g1 = c.batch_gidx[bi];
        if (g1 < 0 || g1 >= NumberOfGrids || Grids[g1] == NULL ||
            Grids[g1]->GridData != c.grids_ptr[bi] ||
            Grids[g1]->GridData->GetGridInstanceID() != c.grid_ids[bi] ||
            Grids[g1]->GridData->ReturnProcessorNumber() != MyProcessorNumber ||
            Grids[g1]->GridData->ReturnTime() != ref_time) {
          hit = false;
          break;
        }
        grid *g = Grids[g1]->GridData;
        if (!g->IsBaryonsStrictlyDeviceResident()) {
          g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        }
        const Real *d_slab = g->GetDeviceBaryonSlab();
        if (d_slab == nullptr) {
          hit = false;
          break;
        }
        auto &bg = c.h_grids[bi];
        const std::size_t cur_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
        if (bg.bslab != d_slab || bg.fstride != cur_stride) {
          bg.bslab = d_slab;
          bg.fstride = cur_stride;
          grids_dirty = true;
        }
      }
      if (hit && c.valid && c.d_slab != nullptr && c.h_flags_pinned != nullptr) {
        c.last_use = ++g_star_filter_lru;
        if (nb == 0 || c.ntiles == 0) {
          return true;
        }
        auto *h_flags = static_cast<std::uint8_t *>(c.h_flags_pinned);
        const std::size_t h2d_bytes =
            grids_dirty ? (nb * sizeof(enzo::star::StarCandidateBatchGrid)) : 0u;
        if (enzo::sbc::runtime::try_launch_star_filter_batch_direct(
                c.d_grids, c.h_grids.data(), h2d_bytes,
                reinterpret_cast<const enzo::part_dev::StarFilterTilePOD *>(c.d_tiles), c.ntiles,
                c.d_grids, c.d_subs, c.d_flags, h_flags, nb, /*zero_flags_async=*/true,
                OverDensityThreshold, chk_div_i)) {
          for (std::size_t bi = 0; bi < nb; ++bi) {
            if (h_flags[bi] == 0) {
              skip_star_out[static_cast<std::size_t>(c.batch_gidx[bi])] = 1;
            }
          }
          return true;
        }
      }
    }
#endif
  }

  // Step 2: Pack owned 3D device baryon slabs and flattened child-subgrid overlap
  // boxes (each grid indexes `all_subs[sub_start .. sub_start + sub_count)`).
  std::vector<enzo::star::StarCandidateBatchGrid> batch_grids;
  std::vector<int> batch_gidx;
  std::vector<enzo::star::SubgridBox> all_subs;
  batch_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  batch_gidx.reserve(static_cast<std::size_t>(NumberOfGrids));

  bool have_units = false;
  FLOAT units_time = FLOAT(0.0);
  Real OverDensityThreshold = PopIIIOverDensityThreshold;
  bool require_div = false;
  int cached_nbf = -1;
  int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int c_DensNum = 0, c_Vel1Num = 0, c_Vel2Num = 0, c_Vel3Num = 0;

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

    // Lazily refresh GetUnits and filter thresholds only when grid time changes so
    // synchronized level grids share one cosmology evaluation.
    const FLOAT gtime = g->ReturnTime();
    if (!have_units || gtime != units_time) {
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   gtime) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }
      ComputeStarCandidateFilterCriteria(DensityUnits, OverDensityThreshold, require_div);
      units_time = gtime;
      have_units = true;
    }

    int DensNum = c_DensNum, Vel1Num = c_Vel1Num, Vel2Num = c_Vel2Num, Vel3Num = c_Vel3Num;
    const int nbf = g->ReturnNumberOfBaryonFields();
    bool ft_match = (cached_nbf == nbf && nbf > 0 && nbf <= MAX_NUMBER_OF_BARYON_FIELDS);
    if (ft_match) {
      for (int f = 0; f < nbf; ++f) {
        if (g->getField(f) != cached_ft[f]) {
          ft_match = false;
          break;
        }
      }
    }
    if (!ft_match) {
      int GENum = 0, TENum = 0, B1Num = 0, B2Num = 0, B3Num = 0;
      DensNum = Vel1Num = Vel2Num = Vel3Num = 0;
      if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                        B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
      if (nbf > 0 && nbf <= MAX_NUMBER_OF_BARYON_FIELDS) {
        cached_nbf = nbf;
        for (int f = 0; f < nbf; ++f) {
          cached_ft[f] = g->getField(f);
        }
        c_DensNum = DensNum;
        c_Vel1Num = Vel1Num;
        c_Vel2Num = Vel2Num;
        c_Vel3Num = Vel3Num;
      }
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
    AppendOverlappingChildSubgridBoxes(Grids[g1]->NextGridNextLevel, left, right, dx, gs, ge,
                                       all_subs);
    const std::int32_t sub_count = static_cast<std::int32_t>(all_subs.size()) - sub_start;

    // Pack slab stride, active bounds derived from NumberOfGhostZones, child-subgrid
    // slice, and density/velocity field slots for the batched device scan kernel.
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
    bg.check_div = require_div ? 1 : 0;
    bg.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
    bg.rho_thresh = OverDensityThreshold;

    batch_grids.push_back(bg);
    batch_gidx.push_back(g1);
  }

  if (batch_grids.empty())
    return true;

  // Step 3: Populate persistent StarFilterLevelCache when eligible, or launch one-shot filter.
#if defined(ENZO_GPU_GRAPHS)
  if (can_cache && cache_slot >= 0) {
    constexpr std::int32_t kTile = 256;
    const std::vector<enzo::batch::BatchTile> h_tiles = enzo::batch::build_batch_tiles(
        batch_grids.size(),
        [&](std::size_t gi) -> std::int32_t {
          const auto &g = batch_grids[gi];
          if (g.bslab == nullptr || g.f_dens < 0)
            return 0;
          const std::int32_t nact = (g.ge0 - g.gs0 + 1) * (g.ge1 - g.gs1 + 1) * (g.ge2 - g.gs2 + 1);
          return (nact > 0) ? nact : 0;
        },
        kTile);
    if (!h_tiles.empty()) {
      auto align128 = [](std::size_t x) noexcept -> std::size_t {
        return (x + 127u) & ~std::size_t(127u);
      };
      const std::size_t nb = batch_grids.size();
      const std::size_t b_grids = nb * sizeof(enzo::star::StarCandidateBatchGrid);
      const std::size_t off_tiles = align128(b_grids);
      const std::size_t b_tiles = h_tiles.size() * sizeof(enzo::batch::BatchTile);
      const std::size_t off_subs = align128(off_tiles + b_tiles);
      const std::size_t n_subs_alloc = all_subs.empty() ? 1u : all_subs.size();
      const std::size_t b_subs = n_subs_alloc * sizeof(enzo::star::SubgridBox);
      const std::size_t off_flags = align128(off_subs + b_subs);
      const std::size_t tot_bytes = align128(off_flags + nb);
      const std::size_t h_fl_bytes = align128(nb);

      StarFilterLevelCache &c = g_star_filter_cache[cache_slot];
      c.release();
      c.d_slab = enzo::device_pool::alloc_device_slab(tot_bytes);
      c.h_flags_pinned = enzo::device_pool::alloc_host_slab(h_fl_bytes);
      if (c.h_flags_pinned != nullptr) {
        enzo::device_pool::pin_host_slab(c.h_flags_pinned);
      }
      if (c.d_slab != nullptr && c.h_flags_pinned != nullptr) {
        c.slab_bytes = tot_bytes;
        c.h_flags_bytes = h_fl_bytes;
        auto *db = static_cast<std::uint8_t *>(c.d_slab);
        c.d_grids = reinterpret_cast<enzo::star::StarCandidateBatchGrid *>(db);
        c.d_tiles = reinterpret_cast<const enzo::batch::BatchTile *>(db + off_tiles);
        c.d_subs = reinterpret_cast<const enzo::star::SubgridBox *>(db + off_subs);
        c.d_flags = db + off_flags;
        c.ntiles = h_tiles.size();
        c.h_grids = batch_grids;
        c.batch_gidx = batch_gidx;
        c.grids_ptr.resize(nb);
        c.grid_ids.resize(nb);
        for (std::size_t bi = 0; bi < nb; ++bi) {
          grid *g = Grids[batch_gidx[bi]]->GridData;
          c.grids_ptr[bi] = g;
          c.grid_ids[bi] = g->GetGridInstanceID();
        }
        // Pack initial upload once into a temporary host buffer and upload asynchronously.
        enzo::device_pool::ScopedStagingBuffer init_stage(tot_bytes);
        auto *hb = static_cast<std::uint8_t *>(init_stage.host());
        std::memcpy(hb, c.h_grids.data(), b_grids);
        std::memcpy(hb + off_tiles, h_tiles.data(), b_tiles);
        if (!all_subs.empty()) {
          std::memcpy(hb + off_subs, all_subs.data(), b_subs);
        } else {
          std::memset(hb + off_subs, 0, b_subs);
        }
        std::memset(hb + off_flags, 0, nb);
        auto *h_flags = static_cast<std::uint8_t *>(c.h_flags_pinned);
        if (enzo::sbc::runtime::try_launch_star_filter_batch_direct(
                c.d_slab, hb, tot_bytes,
                reinterpret_cast<const enzo::part_dev::StarFilterTilePOD *>(c.d_tiles), c.ntiles,
                c.d_grids, c.d_subs, c.d_flags, h_flags, nb, /*zero_flags_async=*/false)) {
          c.valid = true;
          c.dev = dev;
          c.level = lvl;
          c.num_grids = NumberOfGrids;
          c.lvl_gen = lvl_gen;
          c.child_gen = child_gen;
          c.lvl_sib_ep = lvl_sib_ep;
          c.child_sib_ep = child_sib_ep;
          c.first_grid = fg;
          c.first_grid_id = fg_id;
          c.last_use = ++g_star_filter_lru;
          for (std::size_t bi = 0; bi < nb; ++bi) {
            if (h_flags[bi] == 0) {
              skip_star_out[static_cast<std::size_t>(batch_gidx[bi])] = 1;
            }
          }
          return true;
        }
        c.release();
      } else {
        c.release();
      }
    }
  }
#endif

  std::vector<std::uint8_t> has_cand;
  enzo::star::FilterStarCandidatesBatchDevice(batch_grids, all_subs, has_cand);
  for (std::size_t bi = 0; bi < batch_gidx.size(); ++bi) {
    if (has_cand[bi] == 0) {
      skip_star_out[static_cast<std::size_t>(batch_gidx[bi])] = 1;
    }
  }
  return true;
}

namespace enzo::graph {

bool get_cached_star_filter_level(int level, int num_grids, const grid *first_grid,
                                  StarFilterCacheSnap &out) noexcept {
  out = StarFilterCacheSnap{};
#if !defined(ENZO_GPU_GRAPHS)
  (void)level;
  (void)num_grids;
  (void)first_grid;
  return false;
#else
  if (level < 0 || num_grids <= 0 || first_grid == nullptr) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const std::uint64_t lvl_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t child_gen =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY)
          ? enzo::device_pool::level_epoch_cache_generation(level + 1)
          : 0u;
  const std::uint64_t lvl_sib_ep = GetLevelSiblingEpoch(level);
  const std::uint64_t child_sib_ep =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  const std::uint64_t fg_id = first_grid->GetGridInstanceID();
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kStarFilterCacheSlots);
  for (int si = 0; si < active_slots; ++si) {
    const auto &c = g_star_filter_cache[si];
    if (c.valid && c.dev == dev && c.level == level && c.num_grids == num_grids &&
        c.lvl_gen == lvl_gen && c.child_gen == child_gen && c.lvl_sib_ep == lvl_sib_ep &&
        c.child_sib_ep == child_sib_ep && c.first_grid == first_grid &&
        c.first_grid_id == fg_id && c.d_slab != nullptr) {
      out.valid = true;
      out.d_grids = reinterpret_cast<const enzo::part_dev::StarCandidateBatchGridPOD *>(c.d_grids);
      out.d_tiles = reinterpret_cast<const enzo::part_dev::StarFilterTilePOD *>(c.d_tiles);
      out.d_subs = reinterpret_cast<const enzo::part_dev::SubgridBoxPOD *>(c.d_subs);
      out.d_flags = c.d_flags;
      out.ntiles = static_cast<std::int32_t>(c.ntiles);
      out.nb = static_cast<std::int32_t>(c.h_grids.size());
      return true;
    }
  }
  return false;
#endif
}

}  // namespace enzo::graph
