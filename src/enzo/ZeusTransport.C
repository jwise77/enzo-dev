/***********************************************************************
/
/  TRANSPORT TERMS IN X/Y/Z DIRECTIONS FOR ZEUS HYDRO (CARTESIAN ONLY)
/
/  written by: Greg Bryan (implemented from Stone & Norman, ApJS 80, 753)
/  date:       February, 1997
/  modified1:  Unified x/y/z transport via ZeusTransportDirection<Axis>
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdio>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "Fluxes.h"
#include "fortran.def"
#include "EnzoDirectionalAxis.h"
#include "EnzoScratchPool.h"

Eint vanlr1_zc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint is, Eint ie, Eint j, Eint k,
               Real dx[], Real dt, Real u[], Real qstar[]);
Eint vanlr1_fc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint is, Eint ie, Eint j, Eint k,
               Real dx[], Real dt, Real u[], Real qstar[]);
Eint vanlr2_zc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint js, Eint je, Eint i, Eint k,
               Real dy[], Real dt, Real v[], Real qstar[]);
Eint vanlr2_fc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint js, Eint je, Eint i, Eint k,
               Real dy[], Real dt, Real v[], Real qstar[]);
Eint vanlr3_zc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint ks, Eint ke, Eint i, Eint j,
               Real dz[], Real dt, Real w[], Real qstar[]);
Eint vanlr3_fc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint ks, Eint ke, Eint i, Eint j,
               Real dz[], Real dt, Real w[], Real qstar[]);

namespace {

template <int Axis>
inline void CallVanLeerZC(Real *q, Eint in, Eint jn, Eint kn, Eint s_start, Eint s_end, Eint c1,
                          Eint c2, Real ds[], Real dt, Real vel[], Real qstar[]) {
  if constexpr (Axis == 0) {
    vanlr1_zc(q, in, jn, kn, s_start, s_end, c1, c2, ds, dt, vel, qstar);
  } else if constexpr (Axis == 1) {
    vanlr2_zc(q, in, jn, kn, s_start, s_end, c1, c2, ds, dt, vel, qstar);
  } else {
    vanlr3_zc(q, in, jn, kn, s_start, s_end, c1, c2, ds, dt, vel, qstar);
  }
}

template <int Axis>
inline void CallVanLeerFC(Real *q, Eint in, Eint jn, Eint kn, Eint s_start, Eint s_end, Eint c1,
                          Eint c2, Real ds[], Real dt, Real vel[], Real qstar[]) {
  if constexpr (Axis == 0) {
    vanlr1_fc(q, in, jn, kn, s_start, s_end, c1, c2, ds, dt, vel, qstar);
  } else if constexpr (Axis == 1) {
    vanlr2_fc(q, in, jn, kn, s_start, s_end, c1, c2, ds, dt, vel, qstar);
  } else {
    vanlr3_fc(q, in, jn, kn, s_start, s_end, c1, c2, ds, dt, vel, qstar);
  }
}

template <int Axis>
Eint ZeusTransportDirection(Real *d, Real *e, Real *u, Real *v, Real *w, Eint in, Eint jn, Eint kn,
                            Eint rank, Eint is, Eint ie, Eint js, Eint je, Eint ks, Eint ke,
                            Real dt, Real ds[], Real *f1, Eint /*bottom*/, Eint nsubgrids,
                            std::int64_t GridGlobalStart[], fluxes *SubgridFluxes[], Eint DensNum,
                            Eint TENum, Eint /*Vel1Num*/, Eint /*Vel2Num*/, Eint /*Vel3Num*/,
                            Real *BaryonField[], Eint ncolor, Eint colnum[]) {
  constexpr Eint idim = enzo::axis::kFaceTransverseAxes[Axis][0];
  constexpr Eint jdim = enzo::axis::kFaceTransverseAxes[Axis][1];
  constexpr char axis_char = enzo::axis::kDirChar[Axis];

  const Eint dims[3] = {in, jn, kn};
  const Eint starts[3] = {is, js, ks};
  const Eint ends[3] = {ie, je, ke};
  const Eint n0 = dims[Axis];
  const Eint n1 = dims[idim];
  const Eint n2 = dims[jdim];
  const Eint s_start = starts[Axis];
  const Eint s_end = ends[Axis];

  Real *vel[3] = {u, v, w};
  Real *vel_s = vel[Axis];
  Real *vel_t1 = vel[idim];
  Real *vel_t2 = vel[jdim];

  auto idx_sc = [&](Eint s, Eint c1, Eint c2) -> Eint {
    Eint coord[3];
    coord[Axis] = s;
    coord[idim] = c1;
    coord[jdim] = c2;
    return enzo::axis::cell_index_3d(coord[0], coord[1], coord[2], in, jn);
  };

  enzo::ScratchScope scratch;
  const std::size_t stride_n = static_cast<std::size_t>(n0);
  Real *line_buf = scratch.alloc<Real>(13 * stride_n);
  Real *f_s = line_buf + 0 * stride_n;
  Real *f_t1 = line_buf + 1 * stride_n;
  Real *f_t2 = line_buf + 2 * stride_n;
  Real *f5 = line_buf + 3 * stride_n;
  Real *dstar = line_buf + 4 * stride_n;
  Real *estar = line_buf + 5 * stride_n;
  Real *vs_star = line_buf + 6 * stride_n;
  Real *vt1_star = line_buf + 7 * stride_n;
  Real *vt2_star = line_buf + 8 * stride_n;
  Real *uavg_s = line_buf + 9 * stride_n;
  Real *uavg_t1 = line_buf + 10 * stride_n;
  Real *uavg_t2 = line_buf + 11 * stride_n;
  Real *ueff = line_buf + 12 * stride_n;

  Real *colstar[MAX_COLOR];
  Real *colstar_buf =
      (ncolor > 0)
          ? scratch.alloc<Real>(static_cast<std::size_t>(ncolor) * static_cast<std::size_t>(n0))
          : nullptr;
  for (Eint ic = 0; ic < ncolor; ++ic) {
    colstar[ic] = colstar_buf + static_cast<std::size_t>(ic) * static_cast<std::size_t>(n0);
  }

  // 1) Compute mass flux f1 over the entire field

  for (Eint c2 = 0; c2 < n2; ++c2) {
    for (Eint c1 = 0; c1 < n1; ++c1) {
      for (Eint s = 0; s < n0; ++s) {
        ueff[s] = vel_s[idx_sc(s, c1, c2)];
      }

      CallVanLeerZC<Axis>(d, in, jn, kn, s_start - 1, s_end + 2, c1, c2, ds, dt, ueff, dstar);

      for (Eint s = s_start - 2; s <= s_end + 3; ++s) {
        const Eint idx = idx_sc(s, c1, c2);
        f1[idx] = dstar[s] * ueff[s];
        if (std::fabs(vel_s[idx]) > 0.5 * ds[s] / dt) {
          const Eint sm1 = enzo::max(s - 1, Eint(0));
          const Eint sp1 = enzo::min(s + 1, n0 - 1);
          Eint coord[3];
          coord[Axis] = s;
          coord[idim] = c1;
          coord[jdim] = c2;
          enzo::print("{}t warning 1: v={:g},{:g},{:g}  dstar={:g},{:g},{:g}  i,j,k={},{},{}\n",
                      axis_char, vel_s[idx_sc(sm1, c1, c2)], vel_s[idx], vel_s[idx_sc(sp1, c1, c2)],
                      dstar[sm1], dstar[s], dstar[sp1], coord[0], coord[1], coord[2]);
          enzo::print("  d={:g},{:g},{:g}  ds={:g},{:g}   dt={:g}\n", d[idx_sc(sm1, c1, c2)],
                      d[idx], d[idx_sc(sp1, c1, c2)], ds[s], ds[sp1], dt);
        }
      }
    }
  }

  // 2) Update quantities (loop backwards on transverse indices so c-1 holds old values)

  const bool update_transverse = (Axis != 0 || rank > 1);
  const bool interp_t1 = (idim == 0 || rank > idim);
  const bool interp_t2 = (rank > jdim);

  for (Eint c2 = n2 - 1; c2 >= 0; --c2) {
    for (Eint c1 = n1 - 1; c1 >= 0; --c1) {
      const Eint c1m1 = enzo::max(c1 - 1, 0);
      const Eint c2m1 = enzo::max(c2 - 1, 0);

      for (Eint s = 0; s < n0; ++s) {
        ueff[s] = vel_s[idx_sc(s, c1, c2)];
      }

      // Interpolate energy
      CallVanLeerZC<Axis>(e, in, jn, kn, s_start - 1, s_end + 2, c1, c2, ds, dt, ueff, estar);

      // Compute color flux (density-like) and advect color variables
      for (Eint ic = 0; ic < ncolor; ++ic) {
        CallVanLeerZC<Axis>(BaryonField[colnum[ic]], in, jn, kn, s_start - 1, s_end + 2, c1, c2, ds,
                            dt, ueff, colstar[ic]);

        for (Eint s = s_start - 2; s <= s_end + 3; ++s) {
          colstar[ic][s] *= ueff[s];
        }

        for (Eint s = s_start - 2; s <= s_end + 2; ++s) {
          BaryonField[colnum[ic]][idx_sc(s, c1, c2)] +=
              dt * (colstar[ic][s] - colstar[ic][s + 1]) / ds[s];
        }
      }

      // Compute energy flux
      for (Eint s = s_start - 2; s <= s_end + 3; ++s) {
        f5[s] = estar[s] * f1[idx_sc(s, c1, c2)];
      }

      // Compute averaged advection velocities
      for (Eint s = s_start - 3; s <= s_end + 2; ++s) {
        uavg_s[s] = 0.5 * (ueff[s] + ueff[s + 1]);
      }
      for (Eint s = s_start - 3; s <= s_end + 3; ++s) {
        uavg_t1[s] = 0.5 * (vel_s[idx_sc(s, c1, c2)] + vel_s[idx_sc(s, c1m1, c2)]);
        uavg_t2[s] = 0.5 * (vel_s[idx_sc(s, c1, c2)] + vel_s[idx_sc(s, c1, c2m1)]);
      }

      // Interpolate velocities
      CallVanLeerFC<Axis>(vel_s, in, jn, kn, s_start - 1, s_end + 1, c1, c2, ds, dt, uavg_s,
                          vs_star);
      if (interp_t1) {
        CallVanLeerZC<Axis>(vel_t1, in, jn, kn, s_start - 1, s_end + 2, c1, c2, ds, dt, uavg_t1,
                            vt1_star);
      }
      if (interp_t2) {
        CallVanLeerZC<Axis>(vel_t2, in, jn, kn, s_start - 1, s_end + 2, c1, c2, ds, dt, uavg_t2,
                            vt2_star);
      }

      // Compute momentum fluxes
      for (Eint s = s_start - 2; s <= s_end + 2; ++s) {
        f_s[s] = vs_star[s] * 0.5 * (f1[idx_sc(s, c1, c2)] + f1[idx_sc(s + 1, c1, c2)]);
      }

      if (update_transverse) {
        for (Eint s = s_start - 1; s <= s_end + 2; ++s) {
          f_t1[s] = vt1_star[s] * 0.5 * (f1[idx_sc(s, c1, c2)] + f1[idx_sc(s, c1m1, c2)]);
          f_t2[s] = vt2_star[s] * 0.5 * (f1[idx_sc(s, c1, c2)] + f1[idx_sc(s, c1, c2m1)]);
        }
      }

      // Convert velocities to momenta and apply momentum fluxes
      for (Eint s = s_start - 1; s <= s_end + 2; ++s) {
        const Eint idx = idx_sc(s, c1, c2);
        vel_s[idx] = vel_s[idx] * 0.5 * (d[idx] + d[idx_sc(s - 1, c1, c2)]);
        vel_s[idx] = vel_s[idx] + dt * (f_s[s - 1] - f_s[s]) / ds[s];
      }
      if (update_transverse) {
        for (Eint s = s_start - 1; s <= s_end + 1; ++s) {
          const Eint idx = idx_sc(s, c1, c2);
          vel_t1[idx] = vel_t1[idx] * 0.5 * (d[idx] + d[idx_sc(s, c1m1, c2)]);
          vel_t2[idx] = vel_t2[idx] * 0.5 * (d[idx] + d[idx_sc(s, c1, c2m1)]);

          vel_t1[idx] = vel_t1[idx] + dt * (f_t1[s] - f_t1[s + 1]) / ds[s];
          vel_t2[idx] = vel_t2[idx] + dt * (f_t2[s] - f_t2[s + 1]) / ds[s];
        }
      }

      // Update mass and internal energy
      for (Eint s = s_start - 2; s <= s_end + 2; ++s) {
        const Eint idx = idx_sc(s, c1, c2);
        const Real dnew = d[idx] + dt * (f1[idx] - f1[idx_sc(s + 1, c1, c2)]) / ds[s];

        if constexpr (Axis == 0) {
          if (dnew / d[idx] < 0.15) {
            enzo::print("zeus_x d warning: d,dnew={:g},{:g}  i,j,k={},{},{}  f1={:g},{:g}\n",
                        d[idx], dnew, s, c1, c2, f1[idx], f1[idx_sc(s + 1, c1, c2)]);
          }
        }

        e[idx] = (e[idx] * d[idx] + dt * (f5[s] - f5[s + 1]) / ds[s]) / dnew;

        if (e[idx] <= 0.0 || dnew <= 0.0) {
          ENZO_VFAIL("zeus_{} negative e or d error: d,e,dnew,dt={:g},{:g},{:g},{:g}\n", axis_char,
                     d[idx], e[idx], dnew, dt)
        }

        d[idx] = dnew;
      }

      // Convert longitudinal momentum back to velocity
      for (Eint s = s_start - 1; s <= s_end + 2; ++s) {
        const Eint idx = idx_sc(s, c1, c2);
        vel_s[idx] = vel_s[idx] / (0.5 * (d[idx] + d[idx_sc(s - 1, c1, c2)]));

        if (std::fabs(vel_s[idx]) > ds[s] / dt) {
          Eint coord[3];
          coord[Axis] = s;
          coord[idim] = c1;
          coord[jdim] = c2;
          enzo::print("zeus_{} u{} error: i,j,k={},{},{}  ie,je,ke={},{},{}  ds,dt={:g},{:g}\n",
                      axis_char, axis_char, coord[0], coord[1], coord[2], ie, je, ke, ds[s], dt);
          enzo::print("               : v,d,d={:g},{:g},{:g}\n", vel_s[idx], d[idx],
                      d[idx_sc(s - 1, c1, c2)]);
          for (Eint s1 = 1; s1 < n0; ++s1) {
            const Eint i1 = idx_sc(s1, c1, c2);
            enzo::print(
                "{} d,u,v,e,w,d-1,f,v*,f1,uav={:g},{:g},{:g},{:g},{:g},{:g},{:g},{:g},{:g},{:g}\n",
                s1, d[i1], u[i1], v[i1], e[i1], w[i1], d[idx_sc(s1 - 1, c1, c2)], f_s[s1],
                vs_star[s1], f1[i1], uavg_s[s1]);
          }
          ENZO_FAIL("Velocity too fast!\n");
        }
      }

      // Save subgrid boundary fluxes (zero-based)
      for (Eint n = 0; n < nsubgrids; ++n) {
        const Eint fistart =
            SubgridFluxes[n]->RightFluxStartGlobalIndex[Axis][idim] - GridGlobalStart[idim];
        const Eint fiend =
            SubgridFluxes[n]->RightFluxEndGlobalIndex[Axis][idim] - GridGlobalStart[idim];
        const Eint fjstart =
            SubgridFluxes[n]->RightFluxStartGlobalIndex[Axis][jdim] - GridGlobalStart[jdim];
        const Eint fjend =
            SubgridFluxes[n]->RightFluxEndGlobalIndex[Axis][jdim] - GridGlobalStart[jdim];
        const Eint lface =
            SubgridFluxes[n]->LeftFluxStartGlobalIndex[Axis][Axis] - GridGlobalStart[Axis];
        const Eint rface =
            SubgridFluxes[n]->RightFluxStartGlobalIndex[Axis][Axis] - GridGlobalStart[Axis] + 1;

        if (c1 >= fistart && c1 <= fiend && c2 >= fjstart && c2 <= fjend) {
          const Eint offset = (c1 - fistart) + (c2 - fjstart) * (fiend - fistart + 1);
          SubgridFluxes[n]->LeftFluxes[DensNum][Axis][offset] =
              f1[idx_sc(lface, c1, c2)] * dt / ds[lface];
          SubgridFluxes[n]->RightFluxes[DensNum][Axis][offset] =
              f1[idx_sc(rface, c1, c2)] * dt / ds[rface];
          SubgridFluxes[n]->LeftFluxes[TENum][Axis][offset] = f5[lface] * dt / ds[lface];
          SubgridFluxes[n]->RightFluxes[TENum][Axis][offset] = f5[rface] * dt / ds[rface];
          for (Eint ic = 0; ic < ncolor; ++ic) {
            SubgridFluxes[n]->LeftFluxes[colnum[ic]][Axis][offset] =
                colstar[ic][lface] * dt / ds[lface];
            SubgridFluxes[n]->RightFluxes[colnum[ic]][Axis][offset] =
                colstar[ic][rface] * dt / ds[rface];
          }
        }
      }
    }
  }

  // 3) Convert transverse momenta back to velocities

  if (update_transverse) {
    for (Eint c2 = 0; c2 < n2; ++c2) {
      for (Eint c1 = 0; c1 < n1; ++c1) {
        const Eint c1m1 = enzo::max(c1 - 1, 0);
        const Eint c2m1 = enzo::max(c2 - 1, 0);
        for (Eint s = s_start - 1; s <= s_end + 1; ++s) {
          const Eint idx = idx_sc(s, c1, c2);
          const Eint idx_t1m1 = idx_sc(s, c1m1, c2);
          const Eint idx_t2m1 = idx_sc(s, c1, c2m1);
          vel_t1[idx] = vel_t1[idx] / (0.5 * (d[idx] + d[idx_t1m1]));
          vel_t2[idx] = vel_t2[idx] / (0.5 * (d[idx] + d[idx_t2m1]));

          if (std::fabs(vel_t1[idx]) > ds[s] / dt) {
            Eint coord[3];
            coord[Axis] = s;
            coord[idim] = c1;
            coord[jdim] = c2;
            enzo::print("zeus_{} vt1 warning: i,j,k={},{},{}  ie,je,ke,c1m1 = {},{},{},{}\n",
                        axis_char, coord[0], coord[1], coord[2], ie, je, ke, c1m1);
            enzo::print("zeus_{} vt1 warning: v,d,d-1={:g},{:g},{:g}  ds,dt={:g},{:g}\n", axis_char,
                        vel_t1[idx], d[idx], d[idx_t1m1], ds[s], dt);
          }
          if (std::fabs(vel_t2[idx]) > ds[s] / dt) {
            Eint coord[3];
            coord[Axis] = s;
            coord[idim] = c1;
            coord[jdim] = c2;
            enzo::print("zeus_{} vt2 warning: i,j,k={},{},{}  ie,je,ke,c2m1 = {},{},{},{}\n",
                        axis_char, coord[0], coord[1], coord[2], ie, je, ke, c2m1);
            enzo::print("zeus_{} vt2 warning: v,d,d-1={:g},{:g},{:g}\n", axis_char, vel_t2[idx],
                        d[idx], d[idx_t2m1]);
          }
        }
      }
    }
  }

  return SUCCESS;
}

}  // namespace

Eint Zeus_xTransport(Real *d, Real *e, Real *u, Real *v, Real *w, Eint in, Eint jn, Eint kn,
                     Eint rank, Eint is, Eint ie, Eint js, Eint je, Eint ks, Eint ke, Real dt,
                     Real dx[], Real *f1, Eint bottom, Eint nsubgrids,
                     std::int64_t GridGlobalStart[], fluxes *SubgridFluxes[], Eint DensNum,
                     Eint TENum, Eint Vel1Num, Eint Vel2Num, Eint Vel3Num, Real *BaryonField[],
                     Eint ncolor, Eint colnum[]) {
  return ZeusTransportDirection<0>(d, e, u, v, w, in, jn, kn, rank, is, ie, js, je, ks, ke, dt, dx,
                                   f1, bottom, nsubgrids, GridGlobalStart, SubgridFluxes, DensNum,
                                   TENum, Vel1Num, Vel2Num, Vel3Num, BaryonField, ncolor, colnum);
}

Eint Zeus_yTransport(Real *d, Real *e, Real *u, Real *v, Real *w, Eint in, Eint jn, Eint kn,
                     Eint rank, Eint is, Eint ie, Eint js, Eint je, Eint ks, Eint ke, Real dt,
                     Real dy[], Real *f1, Eint bottom, Eint nsubgrids,
                     std::int64_t GridGlobalStart[], fluxes *SubgridFluxes[], Eint DensNum,
                     Eint TENum, Eint Vel1Num, Eint Vel2Num, Eint Vel3Num, Real *BaryonField[],
                     Eint ncolor, Eint colnum[]) {
  return ZeusTransportDirection<1>(d, e, u, v, w, in, jn, kn, rank, is, ie, js, je, ks, ke, dt, dy,
                                   f1, bottom, nsubgrids, GridGlobalStart, SubgridFluxes, DensNum,
                                   TENum, Vel1Num, Vel2Num, Vel3Num, BaryonField, ncolor, colnum);
}

Eint Zeus_zTransport(Real *d, Real *e, Real *u, Real *v, Real *w, Eint in, Eint jn, Eint kn,
                     Eint rank, Eint is, Eint ie, Eint js, Eint je, Eint ks, Eint ke, Real dt,
                     Real dz[], Real *f1, Eint bottom, Eint nsubgrids,
                     std::int64_t GridGlobalStart[], fluxes *SubgridFluxes[], Eint DensNum,
                     Eint TENum, Eint Vel1Num, Eint Vel2Num, Eint Vel3Num, Real *BaryonField[],
                     Eint ncolor, Eint colnum[]) {
  return ZeusTransportDirection<2>(d, e, u, v, w, in, jn, kn, rank, is, ie, js, je, ks, ke, dt, dz,
                                   f1, bottom, nsubgrids, GridGlobalStart, SubgridFluxes, DensNum,
                                   TENum, Vel1Num, Vel2Num, Vel3Num, BaryonField, ncolor, colnum);
}
