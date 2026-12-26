/***********************************************************************
/
/  GRID CLASS (INTERPOLATE BOUNDARIES FROM PARENT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/    This function interpolates boundary values from the parent grid
/    (specified in the argument) to the current grid.  The interpolation
/    used should be monotonic and conservative (and preferably third-
/    order accurate).  The values are also interpolated linearly in time,
/    using the OldBaryonField and BaryonField of the parent.  Make sure
/    that both of these fields have intact boundary values.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "rk/RkProlongHP.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "communication.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, int parentdim[], int refine[], Real *childx,
    Real *childy, Real *childz, int childdim[], int childstart[], int refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, int otherdim[], int otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    int *DBxFlag, int *DByFlag, int *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey, FLOAT *cellsizez,
    int *face, int *step, int *counter);

extern "C" void FORTRAN_NAME(interpolate)(int *rank, Real *pfield, int pdim[], int pis[], int pie[],
                                          int r[], Real *field, int dim[], int is[], Real *work,
                                          interpolation_type *imethod, int *posflag, int *ierror);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                    int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                    int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                    int *rstart1, int *rstart2, int *rstart3, int *rend1,
                                    int *rend2, int *rend3);
extern "C" void FORTRAN_NAME(combine3d)(Real *source1, Real *weight1, Real *source2, Real *weight2,
                                        Real *dest, int *sdim1, int *sdim2, int *sdim3, int *ddim1,
                                        int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                        int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                        int *ivel_flag, int *irefine);

/* InterpolateBoundaryFromParent function */
int MakeFieldConservative(field_type field);

namespace {

enum InterpMethodCode : std::uint8_t {
  kMethodSkip = 0,
  kMethodDebugZero = 1,
  kMethodSecondOrderA = 2,
  kMethodCIC = 3,
  kMethodNGP = 4,
};

struct InterpFieldMeta {
  std::uint8_t valid_ptr = 0;
  std::uint8_t is_conservative = 0;
  std::uint8_t method = 0;
  std::uint8_t posflag = 0;
};

struct InterpSubDesc {
  Real *d_child = nullptr;
  const Real *d_pnew = nullptr;
  const Real *d_pold = nullptr;
  Real *d_ptemp = nullptr;
  Real *d_work = nullptr;
  int child_stride = 0;
  int pnew_stride = 0;
  int pold_stride = 0;
  int gd0 = 1;
  int gd1 = 1;
  int gd2 = 1;
  int gplane = 1;
  int gs0 = 0;
  int gs1 = 0;
  int gs2 = 0;
  int ge0 = 0;
  int ge1 = 0;
  int ge2 = 0;
  int pd0 = 1;
  int pd1 = 1;
  int ps0 = 0;
  int ps1 = 0;
  int ps2 = 0;
  int ptd0 = 1;
  int ptd1 = 1;
  int ptd2 = 1;
  int ptplane = 1;
  int ptsz = 1;
  int cdim0 = 1;
  int cdim1 = 1;
  int cdim2 = 1;
  int cplane = 1;
  int ncoarse = 1;
  int w0 = 2;
  int w1 = 2;
  int w2 = 2;
  int wplane = 4;
  int ncorners = 8;
  int psc0 = 1;
  int psc1 = 1;
  int psc2 = 1;
  int pts_i0 = 1;
  int pts_i1 = 1;
  int pts_i2 = 1;
  int r0 = 1;
  int r1 = 1;
  int r2 = 1;
  int off0 = 0;
  int off1 = 0;
  int off2 = 0;
  int nbf = 0;
  int meta_off = 0;
  int dens_f = -1;
  int conservative_interp = 0;
  int dual_energy = 0;
  int use_mhd_rk = 0;
  int ge_f = -1;
  int te_f = -1;
  int v1_f = -1;
  int v2_f = -1;
  int v3_f = -1;
  int b1_f = -1;
  int b2_f = -1;
  int b3_f = -1;
  int n_shell = 0;
  int hole_i0 = 1;
  int hole_i1 = 0;
  int hole_j0 = 1;
  int hole_j1 = 0;
  int hole_k0 = 1;
  int hole_k1 = 0;
  int n_coarse_shell = 1;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
};

ENZO_BEGIN_DECLARE_TARGET
inline Real interp_load_parent_3d(const Real *pold_f, const Real *pnew_f, Real coef1, Real coef2,
                                  std::size_t pd0_s, std::size_t pplane_s, int px, int py,
                                  int pz) noexcept {
  const std::size_t pidx = static_cast<std::size_t>(pz) * pplane_s +
                           static_cast<std::size_t>(py) * pd0_s + static_cast<std::size_t>(px);
  return coef1 * pold_f[pidx] + coef2 * pnew_f[pidx];
}

inline void decode_coarse_shell_3d(const InterpSubDesc &sd, int sh, int &i, int &j,
                                   int &k) noexcept {
  if (sd.hole_i0 > sd.hole_i1 || sd.hole_j0 > sd.hole_j1 || sd.hole_k0 > sd.hole_k1) {
    enzo::geo::unflatten_3d_plane(sh, sd.cdim0, sd.cplane, i, j, k);
    return;
  }
  const int nz_lo = sd.hole_k0;
  const int nz_hi = sd.cdim2 - 1 - sd.hole_k1;
  const int nz_mid = sd.hole_k1 - sd.hole_k0 + 1;
  const int ny_lo = sd.hole_j0;
  const int ny_hi = sd.cdim1 - 1 - sd.hole_j1;
  const int ny_mid = sd.hole_j1 - sd.hole_j0 + 1;
  const int nx_lo = sd.hole_i0;
  const int n_z = (nz_lo + nz_hi) * sd.cplane;
  const int n_y = (ny_lo + ny_hi) * sd.cdim0 * nz_mid;
  if (sh < n_z) {
    int kz = 0;
    enzo::geo::unflatten_3d_plane(sh, sd.cdim0, sd.cplane, i, j, kz);
    k = (kz < nz_lo) ? kz : (sd.hole_k1 + 1 + (kz - nz_lo));
  } else if (sh < n_z + n_y) {
    const int r = sh - n_z;
    const int slab_y = sd.cdim0 * nz_mid;
    int jy = 0, kk = 0;
    enzo::geo::unflatten_3d_plane(r, sd.cdim0, slab_y, i, kk, jy);
    k = sd.hole_k0 + kk;
    j = (jy < ny_lo) ? jy : (sd.hole_j1 + 1 + (jy - ny_lo));
  } else {
    const int r = sh - n_z - n_y;
    const int slab_x = ny_mid * nz_mid;
    int ix = 0, jj = 0, kk = 0;
    enzo::geo::unflatten_3d_plane(r, ny_mid, slab_x, jj, kk, ix);
    k = sd.hole_k0 + kk;
    j = sd.hole_j0 + jj;
    i = (ix < nx_lo) ? ix : (sd.hole_i1 + 1 + (ix - nx_lo));
  }
}

struct InterpTemporalParentLoader {
  const Real *pold_f;
  const Real *pnew_f;
  Real coef1;
  Real coef2;
  std::size_t pd0_s;
  std::size_t pplane_s;

  inline Real operator()(int px, int py, int pz) const noexcept {
    return interp_load_parent_3d(pold_f, pnew_f, coef1, coef2, pd0_s, pplane_s, px, py, pz);
  }
};

struct InterpField3DLoader {
  const Real *data;
  std::size_t d0_s;
  std::size_t plane_s;

  inline Real operator()(int x, int y, int z) const noexcept {
    return data[static_cast<std::size_t>(z) * plane_s + static_cast<std::size_t>(y) * d0_s +
                static_cast<std::size_t>(x)];
  }
};
struct ParentPackDesc {
  const Real *d_pnew = nullptr;
  const Real *d_pold = nullptr;
  int pnew_stride = 0;
  int pold_stride = 0;
  int pd0 = 1;
  int pd1 = 1;
  int ps0 = 0;
  int ps1 = 0;
  int ps2 = 0;
  int ptd0 = 1;
  int ptd1 = 1;
  int ptd2 = 1;
  int ptplane = 1;
  int ptsz = 1;
  int nbf = 0;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
  std::size_t buf_offset = 0;
};
ENZO_END_DECLARE_TARGET

struct InterpPrepInput {
  grid *child = nullptr;
  grid *parent = nullptr;
  Real *direct_recv_buf = nullptr;
  Real *direct_recv_device_buf = nullptr;
  bool preblended_recv = false;
  enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons;
  int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempStartIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempEndIndex[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempDim[MAX_DIMENSION] = {1, 1, 1};
  int ParentDim[MAX_DIMENSION] = {1, 1, 1};
  int Refinement[MAX_DIMENSION] = {1, 1, 1};
  int Offset[MAX_DIMENSION] = {0, 0, 0};
  int ParentTempSize = 1;
  int WorkSize = 1;
  int densfield = -1;
  int nbf = 0;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
  int FieldTypes[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  std::uint8_t has_new[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  std::uint8_t has_old[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
};

bool check_subgrid_shell_eligible(int grid_rank, int nbf, enzo::amr::BoundaryFieldTarget target,
                                  const int field_types[], const int SecondOrderBFlag[]) {
  const bool block_mhd_ct =
      !enzo::amr::is_accel_target(target) && enzo::hydro::is_mhd_ct(HydroMethod);
  if (block_mhd_ct || grid_rank != 3 || nbf <= 0) {
    return false;
  }
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = static_cast<field_type>(field_types[f]);
    interpolation_type lm = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro) {
      lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
    }
    if (FieldTypeNoInterpolate(ft) == TRUE) {
      lm = FirstOrderA;
      if (ft == RaySegments) {
        continue;
      }
    }
    if (ft == DebugField) {
      continue;
    }
    const bool ok_method = (lm == SecondOrderA) ||
                           (lm == SecondOrderB && SecondOrderBFlag[f] == 2) ||
                           (lm == SecondOrderC) || (lm == FirstOrderA);
    if (!ok_method) {
      return false;
    }
  }
  return true;
}

bool check_subgrid_gpu_eligible(int grid_rank, int nbf, enzo::amr::BoundaryFieldTarget target,
                                const int field_types[], const int SecondOrderBFlag[]) {
  return enzo::target::gpu_active() &&
         check_subgrid_shell_eligible(grid_rank, nbf, target, field_types, SecondOrderBFlag);
}

template <typename LoaderT>
inline void prolong_shell_field_host_3d(const LoaderT &load_p, Real *__restrict__ dst_f,
                                        std::uint8_t method, std::uint8_t posflag, int gd0, int gd1,
                                        int gd2, int gs0, int gs1, int gs2, int ge0, int ge1,
                                        int ge2, int ps0, int ps1, int ps2, int psc0, int psc1,
                                        int psc2, int pts_i0, int pts_i1, int pts_i2, int cdim0,
                                        int cdim1, int cdim2, int r0, int r1, int r2, int off0,
                                        int off1, int off2, Real tiny_val, Real eps_denom,
                                        std::int32_t &err_out) noexcept {
  const std::size_t gd0_s = static_cast<std::size_t>(gd0);
  const std::size_t gplane = gd0_s * static_cast<std::size_t>(gd1);
  const Real inv_r0 = Real(1.0) / static_cast<Real>(r0);
  const Real inv_r1 = Real(1.0) / static_cast<Real>(r1);
  const Real inv_r2 = Real(1.0) / static_cast<Real>(r2);
  const int right_skip_i = (ge0 + 1 + off0) / r0;

  for (int k = 0; k < cdim2; ++k) {
    const int ck_lo = k * r2 - off2;
    const int ck_hi = ck_lo + r2 - 1;
    if (ck_hi < 0 || ck_lo >= gd2) {
      continue;
    }
    const bool k_all_in = (ck_lo >= gs2 && ck_hi <= ge2);
    const int pk_c = ps2 + psc2 + k;
    for (int j = 0; j < cdim1; ++j) {
      const int cj_lo = j * r1 - off1;
      const int cj_hi = cj_lo + r1 - 1;
      if (cj_hi < 0 || cj_lo >= gd1) {
        continue;
      }
      const bool kj_all_in = k_all_in && (cj_lo >= gs1 && cj_hi <= ge1);
      const int pj_c = ps1 + psc1 + j;
      for (int i = 0; i < cdim0; ++i) {
        const int ci_lo = i * r0 - off0;
        const int ci_hi = ci_lo + r0 - 1;
        if (ci_hi < 0 || ci_lo >= gd0) {
          continue;
        }
        if (kj_all_in && ci_lo >= gs0 && ci_hi <= ge0) {
          if (right_skip_i > i) {
            i = right_skip_i - 1;
          }
          continue;
        }
        const int pi_c = ps0 + psc0 + i;

        if (method == kMethodSecondOrderA) {
          Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
          enzo::prolong::compute_second_order_a_slopes_3d(load_p, pi_c, pj_c, pk_c, tiny_val,
                                                          eps_denom, &err_out, fbar, fx, fy, fz);
          for (int k1 = 0; k1 < r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= gd2) {
              continue;
            }
            const bool k_in = (ck >= gs2 && ck <= ge2);
            const Real wz =
                (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(r2)) * inv_r2 *
                fz;
            for (int j1 = 0; j1 < r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= gd1) {
                continue;
              }
              const bool kj_in = k_in && (cj >= gs1 && cj <= ge1);
              const Real wy =
                  (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(r1)) * inv_r1 *
                  fy;
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= gd0) {
                  continue;
                }
                if (kj_in && ci >= gs0 && ci <= ge0) {
                  continue;
                }
                const Real wx =
                    (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(r0)) *
                    inv_r0 * fx;
                dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
              }
            }
          }
        } else if (method == kMethodCIC) {
          const Real xshift = (posflag == 1) ? Real(1.0) : Real(0.5);
          const Real yshift = (posflag == 2) ? Real(1.0) : Real(0.5);
          const Real zshift = (posflag == 3) ? Real(1.0) : Real(0.5);
          for (int k1 = 0; k1 < r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= gd2) {
              continue;
            }
            const bool k_in = (ck >= gs2 && ck <= ge2);
            const int kf = k * r2 + k1;
            const Real zpos = (static_cast<Real>(pts_i2 + 1 + kf) - zshift) * inv_r2 + Real(1.0);
            const int kp1 = static_cast<int>(zpos - (Real(1.0) - zshift));
            const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
            const int kp = ps2 + kp1 - 1;
            for (int j1 = 0; j1 < r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= gd1) {
                continue;
              }
              const bool kj_in = k_in && (cj >= gs1 && cj <= ge1);
              const int jf = j * r1 + j1;
              const Real ypos = (static_cast<Real>(pts_i1 + 1 + jf) - yshift) * inv_r1 + Real(1.0);
              const int jp1 = static_cast<int>(ypos - (Real(1.0) - yshift));
              const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
              const int jp = ps1 + jp1 - 1;
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= gd0) {
                  continue;
                }
                if (kj_in && ci >= gs0 && ci <= ge0) {
                  continue;
                }
                const int if_ = i * r0 + i1;
                const Real xpos =
                    (static_cast<Real>(pts_i0 + 1 + if_) - xshift) * inv_r0 + Real(1.0);
                const int ip1 = static_cast<int>(xpos - (Real(1.0) - xshift));
                const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
                const int ip = ps0 + ip1 - 1;
                dst_f[row + static_cast<std::size_t>(ci)] =
                    enzo::prolong::eval_trilinear_3d(load_p, ip, jp, kp, dx, dy, dz);
              }
            }
          }
        } else {
          for (int k1 = 0; k1 < r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= gd2) {
              continue;
            }
            const bool k_in = (ck >= gs2 && ck <= ge2);
            const int kp = ps2 + (pts_i2 + k * r2 + k1) / r2;
            for (int j1 = 0; j1 < r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= gd1) {
                continue;
              }
              const bool kj_in = k_in && (cj >= gs1 && cj <= ge1);
              const int jp = ps1 + (pts_i1 + j * r1 + j1) / r1;
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= gd0) {
                  continue;
                }
                if (kj_in && ci >= gs0 && ci <= ge0) {
                  continue;
                }
                const int ip = ps0 + (pts_i0 + i * r0 + i1) / r0;
                dst_f[row + static_cast<std::size_t>(ci)] = load_p(ip, jp, kp);
              }
            }
          }
        }
      }
    }
  }
}

int run_interp_boundary_host_shell_only(
    grid *child, grid *parent, const Real *direct_recv_buf, bool recv_is_preblended,
    enzo::amr::BoundaryFieldTarget target, const int ParentStartIndex[MAX_DIMENSION],
    const int ParentTempStartIndex[MAX_DIMENSION], const int ParentTempEndIndex[MAX_DIMENSION],
    const int ParentDim[MAX_DIMENSION], const int Refinement[MAX_DIMENSION],
    const int Offset[MAX_DIMENSION], int ParentTempSize, int nbf, const int TargetFieldTypes[],
    const int SecondOrderBFlag[], Real coef1, Real coef2, bool same_time, int inner_nt,
    int f_begin = 0, int f_end = -1, bool do_restore_energy = true) {
  const bool accel_mode = enzo::amr::is_accel_target(target);
  const int gd0 = child->GetGridDimension(0);
  const int gd1 = child->GetGridDimension(1);
  const int gd2 = child->GetGridDimension(2);
  const int gs0 = child->GetGridStartIndex(0);
  const int gs1 = child->GetGridStartIndex(1);
  const int gs2 = child->GetGridStartIndex(2);
  const int ge0 = child->GetGridEndIndex(0);
  const int ge1 = child->GetGridEndIndex(1);
  const int ge2 = child->GetGridEndIndex(2);
  const int ps0 = ParentStartIndex[0];
  const int ps1 = ParentStartIndex[1];
  const int ps2 = ParentStartIndex[2];
  const int r0 = Refinement[0];
  const int r1 = Refinement[1];
  const int r2 = Refinement[2];
  const int off0 = Offset[0];
  const int off1 = Offset[1];
  const int off2 = Offset[2];
  const int pts_i0 = ParentTempStartIndex[0];
  const int pts_i1 = ParentTempStartIndex[1];
  const int pts_i2 = ParentTempStartIndex[2];
  const int psc0 = pts_i0 / r0;
  const int psc1 = pts_i1 / r1;
  const int psc2 = pts_i2 / r2;
  const int cdim0 = (ParentTempEndIndex[0] - pts_i0 + 1) / r0;
  const int cdim1 = (ParentTempEndIndex[1] - pts_i1 + 1) / r1;
  const int cdim2 = (ParentTempEndIndex[2] - pts_i2 + 1) / r2;
  const std::size_t pd0_s = static_cast<std::size_t>(ParentDim[0]);
  const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(ParentDim[1]);
  const std::size_t ptsz_s = static_cast<std::size_t>(ParentTempSize);
  const std::size_t gd0_s = static_cast<std::size_t>(gd0);
  const std::size_t gplane = gd0_s * static_cast<std::size_t>(gd1);
  const Real tiny_val = static_cast<Real>(tiny_number);
  const Real eps_denom = static_cast<Real>(1.0e-35);

  const int fb = enzo::max(0, f_begin);
  const int fe = (f_end < 0 || f_end > nbf) ? nbf : f_end;
  const bool par_fields = (inner_nt > 1 && (fe - fb) > 1 && cdim0 * cdim1 * cdim2 >= 256);
  int failed_field = -1;

#ifdef _OPENMP
#pragma omp parallel for if (par_fields) num_threads(inner_nt) schedule(dynamic, 1)
#endif
  for (int f = fb; f < fe; ++f) {
    const field_type ft = static_cast<field_type>(TargetFieldTypes[f]);
    if (ft == RaySegments && FieldTypeNoInterpolate(ft) == TRUE) {
      continue;
    }
    Real *dst_f = child->GetBoundaryTargetFieldHost(target, f);
    if (dst_f == nullptr) {
      continue;
    }

    const Real *pnew_f = (direct_recv_buf != nullptr)
                             ? (direct_recv_buf + static_cast<std::size_t>(f) * ptsz_s)
                             : parent->GetBoundaryTargetFieldHost(target, f);
    const Real *pold_f =
        (direct_recv_buf != nullptr)
            ? ((same_time || recv_is_preblended)
                   ? pnew_f
                   : (direct_recv_buf + static_cast<std::size_t>(nbf + f) * ptsz_s))
            : (same_time ? pnew_f : parent->GetBoundaryTargetOldFieldHost(target, f));
    if (accel_mode && pold_f == nullptr) {
      pold_f = pnew_f;
    }

    if (ft == DebugField || pnew_f == nullptr || pold_f == nullptr) {
      for (int kk = 0; kk < gd2; ++kk) {
        const bool k_in = (kk >= gs2 && kk <= ge2);
        for (int jj = 0; jj < gd1; ++jj) {
          const bool kj_in = k_in && (jj >= gs1 && jj <= ge1);
          const std::size_t row =
              static_cast<std::size_t>(kk) * gplane + static_cast<std::size_t>(jj) * gd0_s;
          if (!kj_in) {
            std::fill_n(dst_f + row, gd0_s, Real(0.0));
          } else {
            std::fill_n(dst_f + row, static_cast<std::size_t>(gs0), Real(0.0));
            std::fill_n(dst_f + row + static_cast<std::size_t>(ge0 + 1),
                        static_cast<std::size_t>(gd0 - ge0 - 1), Real(0.0));
          }
        }
      }
      continue;
    }

    std::uint8_t method = kMethodNGP;
    if (FieldTypeNoInterpolate(ft) != TRUE) {
      interpolation_type lm = InterpolationMethod;
      if (HydroMethod == Zeus_Hydro) {
        lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
      }
      if (lm == SecondOrderA || (lm == SecondOrderB && SecondOrderBFlag[f] == 2)) {
        method = kMethodSecondOrderA;
      } else if (lm == SecondOrderC) {
        method = kMethodCIC;
      } else {
        method = kMethodNGP;
      }
    }

    std::int32_t loc_err = 0;
    const std::uint8_t pflag = static_cast<std::uint8_t>(SecondOrderBFlag[f]);
    if (pold_f == pnew_f) {
      const InterpField3DLoader load_p{pnew_f, pd0_s, pplane_s};
      prolong_shell_field_host_3d(load_p, dst_f, method, pflag, gd0, gd1, gd2, gs0, gs1, gs2, ge0,
                                  ge1, ge2, ps0, ps1, ps2, psc0, psc1, psc2, pts_i0, pts_i1, pts_i2,
                                  cdim0, cdim1, cdim2, r0, r1, r2, off0, off1, off2, tiny_val,
                                  eps_denom, loc_err);
    } else {
      const InterpTemporalParentLoader load_p{pold_f, pnew_f, coef1, coef2, pd0_s, pplane_s};
      prolong_shell_field_host_3d(load_p, dst_f, method, pflag, gd0, gd1, gd2, gs0, gs1, gs2, ge0,
                                  ge1, ge2, ps0, ps1, ps2, psc0, psc1, psc2, pts_i0, pts_i1, pts_i2,
                                  cdim0, cdim1, cdim2, r0, r1, r2, off0, off1, off2, tiny_val,
                                  eps_denom, loc_err);
    }
    if (loc_err != 0) {
#ifdef _OPENMP
#pragma omp critical(interp_boundary_host_shell_err)
#endif
      {
        if (failed_field < 0 || f < failed_field) {
          failed_field = f;
        }
      }
    }
  }

  if (failed_field >= 0) {
    ENZO_VFAIL("P{}: NaN/error interpolating field {} in shell-only host prolongation.\n",
               MyProcessorNumber, failed_field);
  }

  if (do_restore_energy && !accel_mode && DualEnergyFormalism) {
    if (child->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
      ENZO_FAIL("Error in grid->RestoreEnergyConsistency.\n");
    }
  }
  return SUCCESS;
}

int run_interp_boundary_batch_gpu(const InterpPrepInput *inputs, int nsub) {
  if (nsub <= 0) {
    return SUCCESS;
  }

  static thread_local std::vector<InterpSubDesc> h_subs;
  static thread_local std::vector<InterpFieldMeta> h_metas;
  h_subs.clear();
  h_metas.clear();
  std::vector<Real *> temp_recv_allocs;
  std::vector<std::size_t> temp_recv_bytes;
  h_subs.reserve(static_cast<std::size_t>(nsub));

  std::size_t total_ptemp_elems = 0;
  std::size_t total_work_elems = 0;
  int max_ptsz = 0;
  int max_nbf_ncorners = 0;
  int max_nbf_ncoarse = 0;
  int max_n_shell = 0;
  bool any_second_order_a = false;
  bool any_post_pass = false;
  bool any_conservative = false;

  static thread_local std::vector<std::size_t> ptemp_offs;
  static thread_local std::vector<std::size_t> work_offs;
  ptemp_offs.assign(static_cast<std::size_t>(nsub), 0);
  work_offs.assign(static_cast<std::size_t>(nsub), 0);

  grid *prev_parent = nullptr;
  std::uint32_t prev_pmask = 0;
  bool prev_parent_accel = false;
  int cached_def_nbf = -1;
  int cached_d_n = 0, cached_ge_n = 0, cached_v1_n = 0, cached_v2_n = 0, cached_v3_n = 0,
      cached_te_n = 0, cached_b1_n = 0, cached_b2_n = 0, cached_b3_n = 0;
  int last_meta_off = -1;
  int last_meta_nbf = -1;
  bool last_meta_sub_soa = false;
  InterpFieldMeta tmp_metas[MAX_NUMBER_OF_BARYON_FIELDS];

  for (int s = 0; s < nsub; ++s) {
    const InterpPrepInput &in = inputs[s];
    grid *child = in.child;
    grid *parent = in.parent;
    const bool accel_mode = enzo::amr::is_accel_target(in.target);
    const bool same_time = in.preblended_recv || (child->ReturnTime() == parent->ReturnTime());
    const int nbf = in.nbf;

    if (accel_mode && child->GetAccelerationFieldHost(0) == NULL) {
      child->AllocateAccelSlab(child->GetGridSize(), true);
    }
    const std::uint32_t child_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;
    child->RequireOnDevice(child_mask, enzo::target::AccessMode::kReadWrite);
    Real *d_child_slab = child->GetDeviceBoundaryTargetSlab(in.target);
    const int child_stride = child->GetBoundaryTargetStride(in.target);

    const Real *d_pnew = nullptr;
    const Real *d_pold = nullptr;
    int pnew_stride = 0;
    int pold_stride = 0;

    if (in.direct_recv_device_buf != nullptr) {
      d_pnew = in.direct_recv_device_buf;
      d_pold = same_time ? d_pnew
                         : (in.direct_recv_device_buf +
                            static_cast<std::size_t>(nbf) *
                                static_cast<std::size_t>(in.ParentTempSize));
      pnew_stride = in.ParentTempSize;
      pold_stride = in.ParentTempSize;
    } else if (in.direct_recv_buf != NULL) {
      const std::size_t recv_fields =
          same_time ? static_cast<std::size_t>(nbf) : static_cast<std::size_t>(2 * nbf);
      const std::size_t rbytes =
          recv_fields * static_cast<std::size_t>(in.ParentTempSize) * sizeof(Real);
      Real *d_recv = nullptr;
      if (enzo::target::unified_memory_compiled()) {
        d_recv = in.direct_recv_buf;
      } else {
        d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(rbytes));
        enzo::device_pool::memcpy_h2d(d_recv, in.direct_recv_buf, rbytes, 0,
                                      accel_mode ? enzo::target::FieldGroupIndex::kAccel
                                                 : enzo::target::FieldGroupIndex::kBaryons);
        temp_recv_allocs.push_back(d_recv);
        temp_recv_bytes.push_back(rbytes);
      }
      d_pnew = d_recv;
      d_pold = same_time ? d_recv
                         : (d_recv + static_cast<std::size_t>(nbf) *
                                         static_cast<std::size_t>(in.ParentTempSize));
      pnew_stride = in.ParentTempSize;
      pold_stride = in.ParentTempSize;
    } else if (accel_mode) {
      const bool has_old_acc = (parent->GetOldAccelerationFieldHost(0) != NULL);
      const std::uint32_t pmask = (same_time || !has_old_acc)
                                      ? enzo::target::kAccel
                                      : (enzo::target::kAccel | enzo::target::kOldAccel);
      if (parent != prev_parent || pmask != prev_pmask || !prev_parent_accel) {
        parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
        prev_parent = parent;
        prev_pmask = pmask;
        prev_parent_accel = true;
      }
      d_pnew = parent->GetDeviceAccelSlab();
      pnew_stride = parent->GetAccelFieldStride();
      d_pold = (same_time || !has_old_acc) ? d_pnew : parent->GetDeviceOldAccelSlab();
      pold_stride = (same_time || !has_old_acc) ? pnew_stride : parent->GetOldAccelFieldStride();
      if (d_pold == nullptr) {
        d_pold = d_pnew;
        pold_stride = pnew_stride;
      }
    } else {
      const std::uint32_t pmask =
          same_time ? enzo::target::kBaryons : (enzo::target::kBaryons | enzo::target::kOldBaryons);
      if (parent != prev_parent || pmask != prev_pmask || prev_parent_accel) {
        parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
        prev_parent = parent;
        prev_pmask = pmask;
        prev_parent_accel = false;
      }
      d_pnew = parent->GetDeviceBaryonSlab();
      pnew_stride = parent->GetBaryonFieldStride();
      d_pold = same_time ? d_pnew : parent->GetDeviceOldBaryonSlab();
      pold_stride = same_time ? pnew_stride : parent->GetOldBaryonFieldStride();
      if (d_pold == nullptr) {
        d_pold = d_pnew;
        pold_stride = pnew_stride;
      }
    }

    InterpSubDesc sd{};
    sd.d_child = d_child_slab;
    sd.d_pnew = d_pnew;
    sd.d_pold = d_pold;
    sd.child_stride = child_stride;
    sd.pnew_stride = pnew_stride;
    sd.pold_stride = pold_stride;
    sd.gd0 = child->GetGridDimension(0);
    sd.gd1 = child->GetGridDimension(1);
    sd.gd2 = child->GetGridDimension(2);
    sd.gplane = sd.gd0 * sd.gd1;
    sd.gs0 = child->GetGridStartIndex(0);
    sd.gs1 = child->GetGridStartIndex(1);
    sd.gs2 = child->GetGridStartIndex(2);
    sd.ge0 = child->GetGridEndIndex(0);
    sd.ge1 = child->GetGridEndIndex(1);
    sd.ge2 = child->GetGridEndIndex(2);
    sd.pd0 = in.ParentDim[0];
    sd.pd1 = in.ParentDim[1];
    sd.ps0 = in.ParentStartIndex[0];
    sd.ps1 = in.ParentStartIndex[1];
    sd.ps2 = in.ParentStartIndex[2];
    sd.ptd0 = in.ParentTempDim[0];
    sd.ptd1 = in.ParentTempDim[1];
    sd.ptd2 = in.ParentTempDim[2];
    sd.ptplane = sd.ptd0 * sd.ptd1;
    sd.ptsz = in.ParentTempSize;
    sd.cdim0 = (in.ParentTempEndIndex[0] - in.ParentTempStartIndex[0] + 1) / in.Refinement[0];
    sd.cdim1 = (in.ParentTempEndIndex[1] - in.ParentTempStartIndex[1] + 1) / in.Refinement[1];
    sd.cdim2 = (in.ParentTempEndIndex[2] - in.ParentTempStartIndex[2] + 1) / in.Refinement[2];
    sd.cplane = sd.cdim0 * sd.cdim1;
    sd.ncoarse = sd.cplane * sd.cdim2;
    sd.w0 = sd.cdim0 + 1;
    sd.w1 = sd.cdim1 + 1;
    sd.w2 = sd.cdim2 + 1;
    sd.wplane = sd.w0 * sd.w1;
    sd.ncorners = sd.wplane * sd.w2;
    sd.psc0 = in.ParentTempStartIndex[0] / in.Refinement[0];
    sd.psc1 = in.ParentTempStartIndex[1] / in.Refinement[1];
    sd.psc2 = in.ParentTempStartIndex[2] / in.Refinement[2];
    sd.pts_i0 = in.ParentTempStartIndex[0];
    sd.pts_i1 = in.ParentTempStartIndex[1];
    sd.pts_i2 = in.ParentTempStartIndex[2];
    sd.r0 = in.Refinement[0];
    sd.r1 = in.Refinement[1];
    sd.r2 = in.Refinement[2];
    sd.off0 = in.Offset[0];
    sd.off1 = in.Offset[1];
    sd.off2 = in.Offset[2];
    sd.nbf = nbf;
    sd.meta_off = static_cast<int>(h_metas.size());
    sd.dens_f = in.densfield;
    sd.conservative_interp =
        (!accel_mode && ConservativeInterpolation && in.densfield >= 0) ? 1 : 0;
    sd.dual_energy = (!accel_mode && DualEnergyFormalism) ? 1 : 0;
    sd.use_mhd_rk = (HydroMethod == MHD_RK) ? 1 : 0;
    sd.coef1 = in.coef1;
    sd.coef2 = in.coef2;

    if (sd.dual_energy) {
      if (cached_def_nbf == nbf && cached_d_n >= 0 && cached_d_n < nbf &&
          in.FieldTypes[cached_d_n] == Density && cached_ge_n >= 0 && cached_ge_n < nbf &&
          in.FieldTypes[cached_ge_n] == InternalEnergy && cached_te_n >= 0 && cached_te_n < nbf &&
          in.FieldTypes[cached_te_n] == TotalEnergy && cached_v1_n >= 0 && cached_v1_n < nbf &&
          in.FieldTypes[cached_v1_n] == Velocity1) {
        sd.dens_f = cached_d_n;
        sd.ge_f = cached_ge_n;
        sd.te_f = cached_te_n;
        sd.v1_f = cached_v1_n;
        sd.v2_f = cached_v2_n;
        sd.v3_f = cached_v3_n;
        sd.b1_f = cached_b1_n;
        sd.b2_f = cached_b2_n;
        sd.b3_f = cached_b3_n;
      } else {
        int d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0, b1_n = 0, b2_n = 0,
            b3_n = 0;
        if (child->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n,
                                              b3_n) == FAIL) {
          for (std::size_t k = 0; k < temp_recv_allocs.size(); ++k) {
            enzo::device_pool::free_device_slab(temp_recv_allocs[k], temp_recv_bytes[k]);
          }
          ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
        }
        cached_def_nbf = nbf;
        cached_d_n = d_n;
        cached_ge_n = ge_n;
        cached_te_n = te_n;
        cached_v1_n = v1_n;
        cached_v2_n = v2_n;
        cached_v3_n = v3_n;
        cached_b1_n = b1_n;
        cached_b2_n = b2_n;
        cached_b3_n = b3_n;
        sd.dens_f = d_n;
        sd.ge_f = ge_n;
        sd.te_f = te_n;
        sd.v1_f = v1_n;
        sd.v2_f = v2_n;
        sd.v3_f = v3_n;
        sd.b1_f = b1_n;
        sd.b2_f = b2_n;
        sd.b3_f = b3_n;
      }
    }

    const int nz_mid = sd.ge2 - sd.gs2 + 1;
    const int ny_mid = sd.ge1 - sd.gs1 + 1;
    const int n_z = (sd.gs2 + (sd.gd2 - 1 - sd.ge2)) * sd.gd0 * sd.gd1;
    const int n_y = (sd.gs1 + (sd.gd1 - 1 - sd.ge1)) * sd.gd0 * nz_mid;
    const int n_x = (sd.gs0 + (sd.gd0 - 1 - sd.ge0)) * ny_mid * nz_mid;
    sd.n_shell = n_z + n_y + n_x;

    bool sub_has_soa = false;
    for (int f = 0; f < nbf; ++f) {
      const field_type ft = static_cast<field_type>(in.FieldTypes[f]);
      InterpFieldMeta fm{};
      fm.valid_ptr = (in.has_new[f] && in.has_old[f]) ? 1 : 0;
      fm.is_conservative = (sd.conservative_interp && MakeFieldConservative(ft)) ? 1 : 0;
      fm.posflag = static_cast<std::uint8_t>(in.SecondOrderBFlag[f]);

      if (ft == DebugField) {
        fm.method = kMethodDebugZero;
      } else if (FieldTypeNoInterpolate(ft) == TRUE) {
        fm.method = (ft == RaySegments) ? kMethodSkip : kMethodNGP;
      } else {
        interpolation_type lm = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro) {
          lm = (in.SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
        }
        if (lm == SecondOrderA || (lm == SecondOrderB && in.SecondOrderBFlag[f] == 2)) {
          fm.method = kMethodSecondOrderA;
          sub_has_soa = true;
        } else if (lm == SecondOrderC) {
          fm.method = kMethodCIC;
        } else {
          fm.method = kMethodNGP;
        }
      }
      tmp_metas[f] = fm;
    }
    // Deduplicate identical per-grid InterpFieldMeta slices (cuts ~1.2 MiB -> 200 B on L1!).
    if (last_meta_off >= 0 && last_meta_nbf == nbf && last_meta_sub_soa == sub_has_soa &&
        std::memcmp(&h_metas[static_cast<std::size_t>(last_meta_off)], tmp_metas,
                    static_cast<std::size_t>(nbf) * sizeof(InterpFieldMeta)) == 0) {
      sd.meta_off = last_meta_off;
    } else {
      sd.meta_off = static_cast<int>(h_metas.size());
      h_metas.insert(h_metas.end(), tmp_metas, tmp_metas + nbf);
      last_meta_off = sd.meta_off;
      last_meta_nbf = nbf;
      last_meta_sub_soa = sub_has_soa;
    }

    if (sub_has_soa) {
      any_second_order_a = true;
    }
    if (sd.conservative_interp) {
      any_conservative = true;
    }
    if (sd.conservative_interp || sd.dual_energy) {
      any_post_pass = true;
    }

    auto compute_hole_bounds = [](int cdim, int r, int off, int gs, int ge, int &h0,
                                  int &h1) noexcept {
      const int num_lo = gs + off;
      h0 = (num_lo <= 0) ? 0 : ((num_lo + r - 1) / r);
      const int num_hi = ge + off - r + 1;
      h1 = (num_hi < 0) ? -1 : (num_hi / r);
      if (h0 < 0)
        h0 = 0;
      if (h1 >= cdim)
        h1 = cdim - 1;
    };
    compute_hole_bounds(sd.cdim0, sd.r0, sd.off0, sd.gs0, sd.ge0, sd.hole_i0, sd.hole_i1);
    compute_hole_bounds(sd.cdim1, sd.r1, sd.off1, sd.gs1, sd.ge1, sd.hole_j0, sd.hole_j1);
    compute_hole_bounds(sd.cdim2, sd.r2, sd.off2, sd.gs2, sd.ge2, sd.hole_k0, sd.hole_k1);
    if (sd.hole_i0 <= sd.hole_i1 && sd.hole_j0 <= sd.hole_j1 && sd.hole_k0 <= sd.hole_k1) {
      const int nx_mid = sd.hole_i1 - sd.hole_i0 + 1;
      const int ny_mid = sd.hole_j1 - sd.hole_j0 + 1;
      const int nz_mid = sd.hole_k1 - sd.hole_k0 + 1;
      sd.n_coarse_shell = sd.ncoarse - nx_mid * ny_mid * nz_mid;
    } else {
      sd.hole_i0 = 1;
      sd.hole_i1 = 0;
      sd.n_coarse_shell = sd.ncoarse;
    }

    ptemp_offs[static_cast<std::size_t>(s)] = total_ptemp_elems;
    total_ptemp_elems += enzo::target::align_up_elements(
        static_cast<std::size_t>(nbf) * static_cast<std::size_t>(sd.ptsz), sizeof(Real));

    work_offs[static_cast<std::size_t>(s)] = total_work_elems;
    if (sub_has_soa) {
      total_work_elems += enzo::target::align_up_elements(
          static_cast<std::size_t>(nbf) * static_cast<std::size_t>(sd.ncorners), sizeof(Real));
    }

    if (sd.ptsz > max_ptsz)
      max_ptsz = sd.ptsz;
    if (sub_has_soa && nbf * sd.ncorners > max_nbf_ncorners)
      max_nbf_ncorners = nbf * sd.ncorners;
    if (nbf * sd.ncoarse > max_nbf_ncoarse)
      max_nbf_ncoarse = nbf * sd.ncoarse;
    if ((sd.conservative_interp || sd.dual_energy) && sd.n_shell > max_n_shell)
      max_n_shell = sd.n_shell;

    h_subs.push_back(sd);
  }

  const int nb = static_cast<int>(h_subs.size());
  std::int32_t h_err = 0;

  if (!any_conservative) {
    /* Fast zero-temp single-launch fused path: inline temporal blend + prolongation +
       DualEnergyFormalism restore on compacted hollow coarse ghost shell
       (1 packed H2D, 1 GPU launch, 0 temp slabs, 0 dead interior coarse threads). */
    bool all_fast_r2 = true;
    bool all_only_new = true;
    bool any_de = false;
    for (int s = 0; s < nb; ++s) {
      const InterpSubDesc &sd = h_subs[static_cast<std::size_t>(s)];
      if (sd.dual_energy) {
        any_de = true;
      }
      if (sd.coef1 != Real(0.0) || sd.coef2 != Real(1.0)) {
        all_only_new = false;
      }
      if (sd.r0 != 2 || sd.r1 != 2 || sd.r2 != 2 || sd.use_mhd_rk != 0) {
        all_fast_r2 = false;
        break;
      }
      for (int f = 0; f < sd.nbf; ++f) {
        const InterpFieldMeta &fm = h_metas[static_cast<std::size_t>(sd.meta_off + f)];
        if (fm.method == kMethodSkip) {
          continue;
        }
        if (fm.valid_ptr == 0 || (fm.method != kMethodSecondOrderA && fm.method != kMethodNGP)) {
          all_fast_r2 = false;
          break;
        }
      }
      if (!all_fast_r2) {
        break;
      }
    }

    const auto h_toffs = enzo::batch::build_tile_offsets(
        static_cast<std::size_t>(nb), [&](std::size_t s) { return h_subs[s].n_coarse_shell; },
        256);

    if (h_toffs.back() > 0) {
      // For r=2 SecondOrderA/NGP batches (including RT fields with FieldTypeNoInterpolate),
      // parallelize across (f, sh) with ONE lean compute_second_order_a_slopes_3d instantiation
      // per kernel (~64 regs vs 254 regs!) and a tiny follow-up pass for DualEnergy restore.
      const auto h_toffs_f =
          all_fast_r2
              ? enzo::batch::build_tile_offsets(
                    static_cast<std::size_t>(nb),
                    [&](std::size_t s) {
                      return static_cast<std::int64_t>(h_subs[s].nbf) *
                             static_cast<std::int64_t>(h_subs[s].n_coarse_shell);
                    },
                    128)
              : std::vector<std::int32_t>{};

      enzo::staging::StagingPack pack;
      const auto s_err = pack.reserve<std::int32_t>(1);
      const auto s_subs = pack.reserve<InterpSubDesc>(h_subs);
      const auto s_metas = pack.reserve<InterpFieldMeta>(h_metas);
      const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
      const auto s_toffs_f =
          pack.reserve<std::int32_t>(h_toffs_f.empty() ? std::size_t(1) : h_toffs_f.size());
      pack.allocate();
      pack.zero_in(s_err);
      pack.copy_in(s_subs, h_subs);
      pack.copy_in(s_metas, h_metas);
      pack.copy_in(s_toffs, h_toffs);
      if (!h_toffs_f.empty()) {
        pack.copy_in(s_toffs_f, h_toffs_f);
      } else {
        pack.zero_in(s_toffs_f);
      }
      pack.upload(0, enzo::target::FieldGroupIndex::kCount);

      auto *d_err = pack.device_ptr(s_err);
      const auto *d_subs = pack.device_ptr(s_subs);
      const auto *d_metas = pack.device_ptr(s_metas);
      const auto *d_toffs = pack.device_ptr(s_toffs);
      const auto *d_toffs_f = pack.device_ptr(s_toffs_f);
      const Real tiny_val = static_cast<Real>(tiny_number);
      const Real eps_denom = static_cast<Real>(1.0e-35);

      if (all_fast_r2 && h_toffs_f.back() > 0) {
        if (all_only_new) {
          enzo::batch::for_each_tile_offsets_batch<128>(
              d_toffs_f, static_cast<std::size_t>(nb), h_toffs_f.back(),
              [=](std::int32_t sub_idx, std::int32_t lin) {
                const InterpSubDesc sd = d_subs[sub_idx];
                const int nsh = sd.n_coarse_shell;
                if (lin >= sd.nbf * nsh) {
                  return;
                }
                const int f = lin / nsh;
                const std::uint8_t method = d_metas[sd.meta_off + f].method;
                if (method == kMethodSkip) {
                  return;
                }
                const int sh = lin - f * nsh;
                int i = 0, j = 0, k = 0;
                decode_coarse_shell_3d(sd, sh, i, j, k);
                const int ci_lo = (i << 1) - sd.off0;
                const int cj_lo = (j << 1) - sd.off1;
                const int ck_lo = (k << 1) - sd.off2;
                if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 ||
                    ck_lo + 1 < 0 || ck_lo >= sd.gd2) {
                  return;
                }

                const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
                const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
                const Real *pnew_f =
                    sd.d_pnew + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pnew_stride);
                const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
                const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
                Real *dst_f =
                    sd.d_child + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.child_stride);
                if (method == kMethodNGP) {
                  for (int k1 = 0; k1 < 2; ++k1) {
                    const int ck = ck_lo + k1;
                    if (ck < 0 || ck >= sd.gd2)
                      continue;
                    const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                    const int kp = sd.ps2 + (sd.pts_i2 + (k << 1) + k1) / 2;
                    const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
                    for (int j1 = 0; j1 < 2; ++j1) {
                      const int cj = cj_lo + j1;
                      if (cj < 0 || cj >= sd.gd1)
                        continue;
                      const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                      const int jp = sd.ps1 + (sd.pts_i1 + (j << 1) + j1) / 2;
                      const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
                      for (int i1 = 0; i1 < 2; ++i1) {
                        const int ci = ci_lo + i1;
                        if (ci < 0 || ci >= sd.gd0)
                          continue;
                        if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                          continue;
                        const int ip = sd.ps0 + (sd.pts_i0 + (i << 1) + i1) / 2;
                        dst_f[row + static_cast<std::size_t>(ci)] =
                            pnew_f[static_cast<std::size_t>(kp) * pplane_s +
                                   static_cast<std::size_t>(jp) * pd0_s +
                                   static_cast<std::size_t>(ip)];
                      }
                    }
                  }
                  return;
                }
                Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
                const InterpField3DLoader single_p{pnew_f, pd0_s, pplane_s};
                enzo::prolong::compute_second_order_a_slopes_3d(
                    single_p, sd.ps0 + sd.psc0 + i, sd.ps1 + sd.psc1 + j, sd.ps2 + sd.psc2 + k,
                    tiny_val, eps_denom, d_err, fbar, fx, fy, fz);

                const Real qx = Real(0.25) * fx;
                const Real qy = Real(0.25) * fy;
                const Real qz = Real(0.25) * fz;
                for (int k1 = 0; k1 < 2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  const Real wz = (k1 == 0) ? -qz : qz;
                  const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
                  for (int j1 = 0; j1 < 2; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const Real wy = (j1 == 0) ? -qy : qy;
                    const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < 2; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      const Real wx = (i1 == 0) ? -qx : qx;
                      dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
                    }
                  }
                }
              });
        } else {
          enzo::batch::for_each_tile_offsets_batch<128>(
              d_toffs_f, static_cast<std::size_t>(nb), h_toffs_f.back(),
              [=](std::int32_t sub_idx, std::int32_t lin) {
                const InterpSubDesc sd = d_subs[sub_idx];
                const int nsh = sd.n_coarse_shell;
                if (lin >= sd.nbf * nsh) {
                  return;
                }
                const int f = lin / nsh;
                const std::uint8_t method = d_metas[sd.meta_off + f].method;
                if (method == kMethodSkip) {
                  return;
                }
                const int sh = lin - f * nsh;
                int i = 0, j = 0, k = 0;
                decode_coarse_shell_3d(sd, sh, i, j, k);
                const int ci_lo = (i << 1) - sd.off0;
                const int cj_lo = (j << 1) - sd.off1;
                const int ck_lo = (k << 1) - sd.off2;
                if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 ||
                    ck_lo + 1 < 0 || ck_lo >= sd.gd2) {
                  return;
                }

                const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
                const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
                const Real *pold_f =
                    sd.d_pold + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pold_stride);
                const Real *pnew_f =
                    sd.d_pnew + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pnew_stride);
                const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
                const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
                Real *dst_f =
                    sd.d_child + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.child_stride);
                const InterpTemporalParentLoader load_p{
                    pold_f, pnew_f, sd.coef1, sd.coef2, pd0_s, pplane_s};
                if (method == kMethodNGP) {
                  const bool only_new = (sd.coef1 == Real(0.0) && sd.coef2 == Real(1.0));
                  const bool only_old = (sd.coef2 == Real(0.0) && sd.coef1 == Real(1.0));
                  for (int k1 = 0; k1 < 2; ++k1) {
                    const int ck = ck_lo + k1;
                    if (ck < 0 || ck >= sd.gd2)
                      continue;
                    const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                    const int kp = sd.ps2 + (sd.pts_i2 + (k << 1) + k1) / 2;
                    const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
                    for (int j1 = 0; j1 < 2; ++j1) {
                      const int cj = cj_lo + j1;
                      if (cj < 0 || cj >= sd.gd1)
                        continue;
                      const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                      const int jp = sd.ps1 + (sd.pts_i1 + (j << 1) + j1) / 2;
                      const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
                      for (int i1 = 0; i1 < 2; ++i1) {
                        const int ci = ci_lo + i1;
                        if (ci < 0 || ci >= sd.gd0)
                          continue;
                        if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                          continue;
                        const int ip = sd.ps0 + (sd.pts_i0 + (i << 1) + i1) / 2;
                        const Real val =
                            only_new ? pnew_f[static_cast<std::size_t>(kp) * pplane_s +
                                              static_cast<std::size_t>(jp) * pd0_s +
                                              static_cast<std::size_t>(ip)]
                                     : (only_old ? pold_f[static_cast<std::size_t>(kp) * pplane_s +
                                                          static_cast<std::size_t>(jp) * pd0_s +
                                                          static_cast<std::size_t>(ip)]
                                                 : load_p(ip, jp, kp));
                        dst_f[row + static_cast<std::size_t>(ci)] = val;
                      }
                    }
                  }
                  return;
                }
                Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
                enzo::prolong::compute_second_order_a_slopes_3d(
                    load_p, sd.ps0 + sd.psc0 + i, sd.ps1 + sd.psc1 + j, sd.ps2 + sd.psc2 + k,
                    tiny_val, eps_denom, d_err, fbar, fx, fy, fz);

                const Real qx = Real(0.25) * fx;
                const Real qy = Real(0.25) * fy;
                const Real qz = Real(0.25) * fz;
                for (int k1 = 0; k1 < 2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  const Real wz = (k1 == 0) ? -qz : qz;
                  const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
                  for (int j1 = 0; j1 < 2; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const Real wy = (j1 == 0) ? -qy : qy;
                    const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < 2; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      const Real wx = (i1 == 0) ? -qx : qx;
                      dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
                    }
                  }
                }
              });
        }
        if (any_de) {
          enzo::batch::for_each_tile_offsets_batch<256>(
              d_toffs, static_cast<std::size_t>(nb), h_toffs.back(),
              [=](std::int32_t sub_idx, std::int32_t sh_i32) {
                const InterpSubDesc sd = d_subs[sub_idx];
                if (!sd.dual_energy || sh_i32 >= sd.n_coarse_shell) {
                  return;
                }
                int i = 0, j = 0, k = 0;
                decode_coarse_shell_3d(sd, static_cast<int>(sh_i32), i, j, k);
                const int ci_lo = (i << 1) - sd.off0;
                const int cj_lo = (j << 1) - sd.off1;
                const int ck_lo = (k << 1) - sd.off2;
                if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 ||
                    ck_lo + 1 < 0 || ck_lo >= sd.gd2) {
                  return;
                }
                const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
                const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
                const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
                for (int k1 = 0; k1 < 2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
                  for (int j1 = 0; j1 < 2; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < 2; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      const std::size_t cidx = row + static_cast<std::size_t>(ci);
                      enzo::prolong::restore_def_total_energy_cell(
                          sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f, sd.te_f, sd.v1_f, sd.v2_f,
                          sd.v3_f, -1, -1, -1, false);
                    }
                  }
                }
              });
        }
      } else if (all_fast_r2) {
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_toffs, static_cast<std::size_t>(nb), h_toffs.back(),
            [=](std::int32_t sub_idx, std::int32_t sh_i32) {
              const InterpSubDesc sd = d_subs[sub_idx];
              const int sh = static_cast<int>(sh_i32);
              if (sh >= sd.n_coarse_shell) {
                return;
              }
              int i = 0, j = 0, k = 0;
              decode_coarse_shell_3d(sd, sh, i, j, k);

              const int ci_lo = (i << 1) - sd.off0;
              const int cj_lo = (j << 1) - sd.off1;
              const int ck_lo = (k << 1) - sd.off2;
              if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 ||
                  ck_lo + 1 < 0 || ck_lo >= sd.gd2) {
                return;
              }

              const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
              const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
              const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
              const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
              const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
              const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
              const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
              const int pi_c = sd.ps0 + sd.psc0 + i;
              const int pj_c = sd.ps1 + sd.psc1 + j;
              const int pk_c = sd.ps2 + sd.psc2 + k;

              /* Precompute valid ghost-cell mask for the 2x2x2 fine block (8 bits). */
              unsigned int valid_mask = 0u;
              for (int k1 = 0; k1 < 2; ++k1) {
                const int ck = ck_lo + k1;
                if (ck < 0 || ck >= sd.gd2)
                  continue;
                const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                for (int j1 = 0; j1 < 2; ++j1) {
                  const int cj = cj_lo + j1;
                  if (cj < 0 || cj >= sd.gd1)
                    continue;
                  const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                  for (int i1 = 0; i1 < 2; ++i1) {
                    const int ci = ci_lo + i1;
                    if (ci < 0 || ci >= sd.gd0)
                      continue;
                    if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                      continue;
                    valid_mask |= (1u << ((k1 << 2) | (j1 << 1) | i1));
                  }
                }
              }
              if (valid_mask == 0u) {
                return;
              }

              const bool only_new = (sd.coef1 == Real(0.0) && sd.coef2 == Real(1.0));
              const bool only_old = (sd.coef2 == Real(0.0) && sd.coef1 == Real(1.0));

              for (int f = 0; f < sd.nbf; ++f) {
                const InterpFieldMeta fm = d_metas[sd.meta_off + f];
                if (fm.method == kMethodSkip) {
                  continue;
                }
                Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * cstr;
                const Real *pold_f = sd.d_pold + static_cast<std::size_t>(f) * pold_s;
                const Real *pnew_f = sd.d_pnew + static_cast<std::size_t>(f) * pnew_s;

                if (fm.method == kMethodSecondOrderA) {
                  Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
                  if (only_new || only_old) {
                    const InterpField3DLoader single_p{only_new ? pnew_f : pold_f, pd0_s, pplane_s};
                    enzo::prolong::compute_second_order_a_slopes_3d(
                        single_p, pi_c, pj_c, pk_c, tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
                  } else {
                    const InterpTemporalParentLoader load_p{pold_f,   pnew_f, sd.coef1,
                                                            sd.coef2, pd0_s,  pplane_s};
                    enzo::prolong::compute_second_order_a_slopes_3d(
                        load_p, pi_c, pj_c, pk_c, tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
                  }
                  const Real qx = Real(0.25) * fx;
                  const Real qy = Real(0.25) * fy;
                  const Real qz = Real(0.25) * fz;
                  for (int k1 = 0; k1 < 2; ++k1) {
                    const Real wz = (k1 == 0) ? -qz : qz;
                    const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                    for (int j1 = 0; j1 < 2; ++j1) {
                      const Real wy = (j1 == 0) ? -qy : qy;
                      const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                      for (int i1 = 0; i1 < 2; ++i1) {
                        if ((valid_mask & (1u << ((k1 << 2) | (j1 << 1) | i1))) == 0u) {
                          continue;
                        }
                        const Real wx = (i1 == 0) ? -qx : qx;
                        dst_f[row + static_cast<std::size_t>(ci_lo + i1)] = fbar + wx + wy + wz;
                      }
                    }
                  }
                } else {
                  /* kMethodNGP (FirstOrderA) with r=2 */
                  const InterpTemporalParentLoader load_p{pold_f,   pnew_f, sd.coef1,
                                                          sd.coef2, pd0_s,  pplane_s};
                  for (int k1 = 0; k1 < 2; ++k1) {
                    const int kp = sd.ps2 + (sd.pts_i2 + (k << 1) + k1) / 2;
                    const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                    for (int j1 = 0; j1 < 2; ++j1) {
                      const int jp = sd.ps1 + (sd.pts_i1 + (j << 1) + j1) / 2;
                      const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                      for (int i1 = 0; i1 < 2; ++i1) {
                        if ((valid_mask & (1u << ((k1 << 2) | (j1 << 1) | i1))) == 0u) {
                          continue;
                        }
                        const int ip = sd.ps0 + (sd.pts_i0 + (i << 1) + i1) / 2;
                        const Real val =
                            only_new
                                ? pnew_f[static_cast<std::size_t>(kp) * pplane_s +
                                         static_cast<std::size_t>(jp) * pd0_s +
                                         static_cast<std::size_t>(ip)]
                                : (only_old ? pold_f[static_cast<std::size_t>(kp) * pplane_s +
                                                     static_cast<std::size_t>(jp) * pd0_s +
                                                     static_cast<std::size_t>(ip)]
                                            : load_p(ip, jp, kp));
                        dst_f[row + static_cast<std::size_t>(ci_lo + i1)] = val;
                      }
                    }
                  }
                }
              }

              if (sd.dual_energy) {
                for (int k1 = 0; k1 < 2; ++k1) {
                  const std::size_t k_off = static_cast<std::size_t>(ck_lo + k1) * gplane;
                  for (int j1 = 0; j1 < 2; ++j1) {
                    const std::size_t row = k_off + static_cast<std::size_t>(cj_lo + j1) * gd0_s;
                    for (int i1 = 0; i1 < 2; ++i1) {
                      if ((valid_mask & (1u << ((k1 << 2) | (j1 << 1) | i1))) == 0u) {
                        continue;
                      }
                      const std::size_t cidx = row + static_cast<std::size_t>(ci_lo + i1);
                      enzo::prolong::restore_def_total_energy_cell(
                          sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f, sd.te_f, sd.v1_f, sd.v2_f,
                          sd.v3_f, -1, -1, -1, false);
                    }
                  }
                }
              }
            });
      } else {
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_toffs, static_cast<std::size_t>(nb), h_toffs.back(),
            [=](std::int32_t sub_idx, std::int32_t sh_i32) {
              const InterpSubDesc sd = d_subs[sub_idx];
              const int sh = static_cast<int>(sh_i32);
              if (sh >= sd.n_coarse_shell) {
                return;
              }

              int i = 0, j = 0, k = 0;
              decode_coarse_shell_3d(sd, sh, i, j, k);

              const int ci_lo = i * sd.r0 - sd.off0;
              const int ci_hi = ci_lo + sd.r0 - 1;
              const int cj_lo = j * sd.r1 - sd.off1;
              const int cj_hi = cj_lo + sd.r1 - 1;
              const int ck_lo = k * sd.r2 - sd.off2;
              const int ck_hi = ck_lo + sd.r2 - 1;

              if (ci_hi < 0 || ci_lo >= sd.gd0 || cj_hi < 0 || cj_lo >= sd.gd1 || ck_hi < 0 ||
                  ck_lo >= sd.gd2) {
                return;
              }

            const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
            const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
            const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
            const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
            const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
            const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
            const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
            const int pi_c = sd.ps0 + sd.psc0 + i;
            const int pj_c = sd.ps1 + sd.psc1 + j;
            const int pk_c = sd.ps2 + sd.psc2 + k;
            const Real inv_r0 = Real(1.0) / static_cast<Real>(sd.r0);
            const Real inv_r1 = Real(1.0) / static_cast<Real>(sd.r1);
            const Real inv_r2 = Real(1.0) / static_cast<Real>(sd.r2);

            for (int f = 0; f < sd.nbf; ++f) {
              const InterpFieldMeta fm = d_metas[sd.meta_off + f];
              if (fm.method == kMethodSkip) {
                continue;
              }
              Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * cstr;

              if (fm.method == kMethodDebugZero || fm.valid_ptr == 0) {
                for (int k1 = 0; k1 < sd.r2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  for (int j1 = 0; j1 < sd.r1; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const std::size_t row = static_cast<std::size_t>(ck) * gplane +
                                            static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < sd.r0; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
                    }
                  }
                }
                continue;
              }

              const InterpTemporalParentLoader load_p{
                  sd.d_pold + static_cast<std::size_t>(f) * pold_s,
                  sd.d_pnew + static_cast<std::size_t>(f) * pnew_s,
                  sd.coef1,
                  sd.coef2,
                  pd0_s,
                  pplane_s};

              if (fm.method == kMethodSecondOrderA) {
                Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
                enzo::prolong::compute_second_order_a_slopes_3d(load_p, pi_c, pj_c, pk_c, tiny_val,
                                                                eps_denom, d_err, fbar, fx, fy, fz);

                for (int k1 = 0; k1 < sd.r2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  const Real wz =
                      (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) *
                      inv_r2 * fz;
                  for (int j1 = 0; j1 < sd.r1; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const Real wy =
                        (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) *
                        inv_r1 * fy;
                    const std::size_t row = static_cast<std::size_t>(ck) * gplane +
                                            static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < sd.r0; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      const Real wx = (static_cast<Real>(i1) + Real(0.5) -
                                       Real(0.5) * static_cast<Real>(sd.r0)) *
                                      inv_r0 * fx;
                      dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
                    }
                  }
                }
              } else if (fm.method == kMethodCIC) {
                const Real xshift = (fm.posflag == 1) ? Real(1.0) : Real(0.5);
                const Real yshift = (fm.posflag == 2) ? Real(1.0) : Real(0.5);
                const Real zshift = (fm.posflag == 3) ? Real(1.0) : Real(0.5);
                for (int k1 = 0; k1 < sd.r2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  const int kf = k * sd.r2 + k1;
                  const Real zpos =
                      (static_cast<Real>(sd.pts_i2 + 1 + kf) - zshift) * inv_r2 + Real(1.0);
                  const int kp1 = static_cast<int>(zpos - (Real(1.0) - zshift));
                  const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
                  const int kp = sd.ps2 + kp1 - 1;
                  for (int j1 = 0; j1 < sd.r1; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const int jf = j * sd.r1 + j1;
                    const Real ypos =
                        (static_cast<Real>(sd.pts_i1 + 1 + jf) - yshift) * inv_r1 + Real(1.0);
                    const int jp1 = static_cast<int>(ypos - (Real(1.0) - yshift));
                    const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
                    const int jp = sd.ps1 + jp1 - 1;
                    const std::size_t row = static_cast<std::size_t>(ck) * gplane +
                                            static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < sd.r0; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      const int if_ = i * sd.r0 + i1;
                      const Real xpos =
                          (static_cast<Real>(sd.pts_i0 + 1 + if_) - xshift) * inv_r0 + Real(1.0);
                      const int ip1 = static_cast<int>(xpos - (Real(1.0) - xshift));
                      const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
                      const int ip = sd.ps0 + ip1 - 1;
                      dst_f[row + static_cast<std::size_t>(ci)] =
                          enzo::prolong::eval_trilinear_3d(load_p, ip, jp, kp, dx, dy, dz);
                    }
                  }
                }
              } else {
                /* kMethodNGP (FirstOrderA) */
                for (int k1 = 0; k1 < sd.r2; ++k1) {
                  const int ck = ck_lo + k1;
                  if (ck < 0 || ck >= sd.gd2)
                    continue;
                  const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                  const int kp = sd.ps2 + (sd.pts_i2 + k * sd.r2 + k1) / sd.r2;
                  for (int j1 = 0; j1 < sd.r1; ++j1) {
                    const int cj = cj_lo + j1;
                    if (cj < 0 || cj >= sd.gd1)
                      continue;
                    const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                    const int jp = sd.ps1 + (sd.pts_i1 + j * sd.r1 + j1) / sd.r1;
                    const std::size_t row = static_cast<std::size_t>(ck) * gplane +
                                            static_cast<std::size_t>(cj) * gd0_s;
                    for (int i1 = 0; i1 < sd.r0; ++i1) {
                      const int ci = ci_lo + i1;
                      if (ci < 0 || ci >= sd.gd0)
                        continue;
                      if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                        continue;
                      const int ip = sd.ps0 + (sd.pts_i0 + i * sd.r0 + i1) / sd.r0;
                      dst_f[row + static_cast<std::size_t>(ci)] = load_p(ip, jp, kp);
                    }
                  }
                }
              }
            }

            if (sd.dual_energy) {
              const bool use_mhd_rk = (sd.use_mhd_rk != 0);
              for (int k1 = 0; k1 < sd.r2; ++k1) {
                const int ck = ck_lo + k1;
                if (ck < 0 || ck >= sd.gd2)
                  continue;
                const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
                for (int j1 = 0; j1 < sd.r1; ++j1) {
                  const int cj = cj_lo + j1;
                  if (cj < 0 || cj >= sd.gd1)
                    continue;
                  const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                  const std::size_t row =
                      static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                  for (int i1 = 0; i1 < sd.r0; ++i1) {
                    const int ci = ci_lo + i1;
                    if (ci < 0 || ci >= sd.gd0)
                      continue;
                    if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                      continue;
                    const std::size_t cidx = row + static_cast<std::size_t>(ci);
                    enzo::prolong::restore_def_total_energy_cell(
                        sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f, sd.te_f, sd.v1_f, sd.v2_f,
                        sd.v3_f, sd.b1_f, sd.b2_f, sd.b3_f, use_mhd_rk);
                  }
                }
              }
            }
          });
      }

      h_err = pack.download_scalar(s_err, 0, enzo::target::FieldGroupIndex::kCount);
    }
  } else {
    const std::size_t ptemp_bytes = enzo::staging::align128(total_ptemp_elems * sizeof(Real));
    const std::size_t work_bytes = enzo::staging::align128(total_work_elems * sizeof(Real));
    const std::size_t scratch_bytes = ptemp_bytes + work_bytes;

    std::uint8_t *d_scratch =
        (scratch_bytes > 0)
            ? static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(scratch_bytes))
            : nullptr;
    Real *d_ptemp_base = (ptemp_bytes > 0) ? reinterpret_cast<Real *>(d_scratch) : nullptr;
    Real *d_work_base =
        (work_bytes > 0) ? reinterpret_cast<Real *>(d_scratch + ptemp_bytes) : nullptr;

    for (int s = 0; s < nb; ++s) {
      h_subs[static_cast<std::size_t>(s)].d_ptemp =
          d_ptemp_base + ptemp_offs[static_cast<std::size_t>(s)];
      h_subs[static_cast<std::size_t>(s)].d_work =
          d_work_base + work_offs[static_cast<std::size_t>(s)];
    }

    enzo::staging::StagingPack pack;
    const auto s_err = pack.reserve<std::int32_t>(1);
    const auto s_subs = pack.reserve<InterpSubDesc>(h_subs);
    const auto s_metas = pack.reserve<InterpFieldMeta>(h_metas);
    pack.allocate();
    pack.zero_in(s_err);
    pack.copy_in(s_subs, h_subs);
    pack.copy_in(s_metas, h_metas);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    std::int32_t *d_err = pack.device_ptr(s_err);
    const InterpSubDesc *d_subs = pack.device_ptr(s_subs);
    const InterpFieldMeta *d_metas = pack.device_ptr(s_metas);

    [[maybe_unused]] const int dev = enzo::target::target_device();

    /* Launch 1: fused combine3d + conservative multiply-by-density across all subgrids & fields. */
    if (max_ptsz > 0) {
      const std::int64_t stride = static_cast<std::int64_t>(max_ptsz);
      const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas)
#endif
      for (std::int64_t w = 0; w < n_work; ++w) {
        const int s = static_cast<int>(w / stride);
        const InterpSubDesc &sd = d_subs[s];
        const int rem = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
        if (rem >= sd.ptsz) {
          continue;
        }
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(rem, sd.ptd0, sd.ptplane, i, j, k);
        const std::size_t pidx =
            enzo::geo::grid_offset_3d(i + sd.ps0, j + sd.ps1, k + sd.ps2, sd.pd0, sd.pd1);
        const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
        const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
        const std::size_t ptsz_s = static_cast<std::size_t>(sd.ptsz);
        Real rho_p = Real(1.0);
        if (sd.conservative_interp && sd.dens_f >= 0) {
          const InterpFieldMeta dfm = d_metas[sd.meta_off + sd.dens_f];
          if (dfm.valid_ptr) {
            const std::size_t df = static_cast<std::size_t>(sd.dens_f);
            rho_p =
                sd.coef1 * sd.d_pold[df * pold_s + pidx] + sd.coef2 * sd.d_pnew[df * pnew_s + pidx];
          } else {
            rho_p = Real(0.0);
          }
        }
        for (int f = 0; f < sd.nbf; ++f) {
          const InterpFieldMeta fm = d_metas[sd.meta_off + f];
          if (fm.method == kMethodSkip || fm.method == kMethodDebugZero) {
            continue;
          }
          Real val = Real(0.0);
          if (fm.valid_ptr) {
            const std::size_t ff = static_cast<std::size_t>(f);
            val =
                sd.coef1 * sd.d_pold[ff * pold_s + pidx] + sd.coef2 * sd.d_pnew[ff * pnew_s + pidx];
            if (fm.is_conservative) {
              val *= rho_p;
            }
          }
          sd.d_ptemp[static_cast<std::size_t>(f) * ptsz_s + static_cast<std::size_t>(rem)] = val;
        }
      }
    }

    /* Launch 2: SecondOrderA corner averages across all subgrids & fields (boundary corners only). */
    if (any_second_order_a && max_nbf_ncorners > 0) {
      const std::int64_t stride = static_cast<std::int64_t>(max_nbf_ncorners);
      const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas, d_err)
#endif
      for (std::int64_t w = 0; w < n_work; ++w) {
        const int s = static_cast<int>(w / stride);
        const InterpSubDesc &sd = d_subs[s];
        const int local = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
        if (local >= sd.nbf * sd.ncorners) {
          continue;
        }
        const int f = local / sd.ncorners;
        const InterpFieldMeta fm = d_metas[sd.meta_off + f];
        if (fm.method != kMethodSecondOrderA) {
          continue;
        }
        const int idx = local - f * sd.ncorners;
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(idx, sd.w0, sd.wplane, i, j, k);

        /* Skip deep-interior corners whose 8 adjacent coarse cells all lie strictly in interior. */
        if ((i - 1) * sd.r0 - sd.off0 >= sd.gs0 && i * sd.r0 + sd.r0 - 1 - sd.off0 <= sd.ge0 &&
            (j - 1) * sd.r1 - sd.off1 >= sd.gs1 && j * sd.r1 + sd.r1 - 1 - sd.off1 <= sd.ge1 &&
            (k - 1) * sd.r2 - sd.off2 >= sd.gs2 && k * sd.r2 + sd.r2 - 1 - sd.off2 <= sd.ge2) {
          continue;
        }

        const int pi = sd.psc0 + i;
        const int pj = sd.psc1 + j;
        const int pk = sd.psc2 + k;
        const InterpField3DLoader at_p{
            sd.d_ptemp + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ptsz),
            static_cast<std::size_t>(sd.ptd0), static_cast<std::size_t>(sd.ptplane)};
        const Real p_ijk = at_p(pi, pj, pk);
        if (p_ijk != p_ijk) {
          enzo::exec::latch_device_error(d_err, 1);
        }
        sd.d_work[static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ncorners) +
                  static_cast<std::size_t>(idx)] =
            Real(0.125) *
            (at_p(pi - 1, pj - 1, pk - 1) + at_p(pi - 1, pj - 1, pk) + at_p(pi - 1, pj, pk - 1) +
             at_p(pi - 1, pj, pk) + at_p(pi, pj - 1, pk - 1) + at_p(pi, pj - 1, pk) +
             at_p(pi, pj, pk - 1) + p_ijk);
      }
    }

    /* Launch 3: direct coarse-to-ghost-shell prolongation across all subgrids & fields. */
    if (max_nbf_ncoarse > 0) {
      const Real tiny_val = static_cast<Real>(tiny_number);
      const Real eps_denom = static_cast<Real>(1.0e-35);
      const std::int64_t stride = static_cast<std::int64_t>(max_nbf_ncoarse);
      const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas, d_err)
#endif
      for (std::int64_t w = 0; w < n_work; ++w) {
        const int s = static_cast<int>(w / stride);
        const InterpSubDesc &sd = d_subs[s];
        const int local = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
        if (local >= sd.nbf * sd.ncoarse) {
          continue;
        }
        const int f = local / sd.ncoarse;
        const InterpFieldMeta fm = d_metas[sd.meta_off + f];
        if (fm.method == kMethodSkip) {
          continue;
        }
        const int idx = local - f * sd.ncoarse;
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(idx, sd.cdim0, sd.cplane, i, j, k);

        const int ci_lo = i * sd.r0 - sd.off0;
        const int ci_hi = ci_lo + sd.r0 - 1;
        const int cj_lo = j * sd.r1 - sd.off1;
        const int cj_hi = cj_lo + sd.r1 - 1;
        const int ck_lo = k * sd.r2 - sd.off2;
        const int ck_hi = ck_lo + sd.r2 - 1;

        /* Skip coarse cells completely inside the active interior or outside the child grid. */
        if (ci_lo >= sd.gs0 && ci_hi <= sd.ge0 && cj_lo >= sd.gs1 && cj_hi <= sd.ge1 &&
            ck_lo >= sd.gs2 && ck_hi <= sd.ge2) {
          continue;
        }
        if (ci_hi < 0 || ci_lo >= sd.gd0 || cj_hi < 0 || cj_lo >= sd.gd1 || ck_hi < 0 ||
            ck_lo >= sd.gd2) {
          continue;
        }

        Real *dst_f =
            sd.d_child + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.child_stride);
        const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
        const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);

        if (fm.method == kMethodDebugZero) {
          for (int k1 = 0; k1 < sd.r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= sd.gd2)
              continue;
            const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
            for (int j1 = 0; j1 < sd.r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= sd.gd1)
                continue;
              const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < sd.r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= sd.gd0)
                  continue;
                if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                  continue;
                dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
              }
            }
          }
          continue;
        }

        const Real *parent =
            sd.d_ptemp + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ptsz);
        const std::size_t pplane = static_cast<std::size_t>(sd.ptplane);
        const std::size_t p0 = static_cast<std::size_t>(sd.ptd0);

        if (fm.method == kMethodSecondOrderA) {
          const Real fbar = parent[enzo::geo::grid_offset_3d(sd.psc0 + i, sd.psc1 + j, sd.psc2 + k,
                                                             sd.ptd0, sd.ptd1)];
          const InterpField3DLoader at_w{
              sd.d_work + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ncorners),
              static_cast<std::size_t>(sd.w0), static_cast<std::size_t>(sd.wplane)};
          Real fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
          enzo::prolong::compute_second_order_a_slopes_from_corners(
              fbar, at_w(i, j, k), at_w(i + 1, j, k), at_w(i, j + 1, k), at_w(i + 1, j + 1, k),
              at_w(i, j, k + 1), at_w(i + 1, j, k + 1), at_w(i, j + 1, k + 1),
              at_w(i + 1, j + 1, k + 1), tiny_val, eps_denom, d_err, fx, fy, fz);
          const Real inv_r0 = Real(1.0) / static_cast<Real>(sd.r0);
          const Real inv_r1 = Real(1.0) / static_cast<Real>(sd.r1);
          const Real inv_r2 = Real(1.0) / static_cast<Real>(sd.r2);

          for (int k1 = 0; k1 < sd.r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= sd.gd2)
              continue;
            const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
            const Real wz =
                (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) *
                inv_r2 * fz;
            for (int j1 = 0; j1 < sd.r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= sd.gd1)
                continue;
              const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
              const Real wy =
                  (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) *
                  inv_r1 * fy;
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < sd.r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= sd.gd0)
                  continue;
                if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                  continue;
                const Real wx =
                    (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r0)) *
                    inv_r0 * fx;
                dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
              }
            }
          }
        } else if (fm.method == kMethodCIC) {
          const Real xshift = (fm.posflag == 1) ? Real(1.0) : Real(0.5);
          const Real yshift = (fm.posflag == 2) ? Real(1.0) : Real(0.5);
          const Real zshift = (fm.posflag == 3) ? Real(1.0) : Real(0.5);
          const InterpField3DLoader at_p{parent, p0, pplane};
          for (int k1 = 0; k1 < sd.r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= sd.gd2)
              continue;
            const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
            const int kf = k * sd.r2 + k1;
            const Real zpos =
                (static_cast<Real>(sd.pts_i2 + 1 + kf) - zshift) / static_cast<Real>(sd.r2) +
                Real(1.0);
            const int kp1 = static_cast<int>(zpos - (Real(1.0) - zshift));
            const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
            const int kp = kp1 - 1;
            for (int j1 = 0; j1 < sd.r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= sd.gd1)
                continue;
              const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
              const int jf = j * sd.r1 + j1;
              const Real ypos =
                  (static_cast<Real>(sd.pts_i1 + 1 + jf) - yshift) / static_cast<Real>(sd.r1) +
                  Real(1.0);
              const int jp1 = static_cast<int>(ypos - (Real(1.0) - yshift));
              const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
              const int jp = jp1 - 1;
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < sd.r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= sd.gd0)
                  continue;
                if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                  continue;
                const int if_ = i * sd.r0 + i1;
                const Real xpos =
                    (static_cast<Real>(sd.pts_i0 + 1 + if_) - xshift) / static_cast<Real>(sd.r0) +
                    Real(1.0);
                const int ip1 = static_cast<int>(xpos - (Real(1.0) - xshift));
                const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
                const int ip = ip1 - 1;
                dst_f[row + static_cast<std::size_t>(ci)] =
                    enzo::prolong::eval_trilinear_3d(at_p, ip, jp, kp, dx, dy, dz);
              }
            }
          }
        } else {
          /* kMethodNGP (FirstOrderA) */
          for (int k1 = 0; k1 < sd.r2; ++k1) {
            const int ck = ck_lo + k1;
            if (ck < 0 || ck >= sd.gd2)
              continue;
            const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
            const int kp = (sd.pts_i2 + k * sd.r2 + k1) / sd.r2;
            for (int j1 = 0; j1 < sd.r1; ++j1) {
              const int cj = cj_lo + j1;
              if (cj < 0 || cj >= sd.gd1)
                continue;
              const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
              const int jp = (sd.pts_i1 + j * sd.r1 + j1) / sd.r1;
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (int i1 = 0; i1 < sd.r0; ++i1) {
                const int ci = ci_lo + i1;
                if (ci < 0 || ci >= sd.gd0)
                  continue;
                if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                  continue;
                const int ip = (sd.pts_i0 + i * sd.r0 + i1) / sd.r0;
                dst_f[row + static_cast<std::size_t>(ci)] =
                    parent[static_cast<std::size_t>(kp) * pplane +
                           static_cast<std::size_t>(jp) * p0 + static_cast<std::size_t>(ip)];
              }
            }
          }
        }
      }
    }

    /* Launch 4: fused conservative /= rho and DualEnergyFormalism restore on ghost shell only. */
    if (any_post_pass && max_n_shell > 0) {
      const std::int64_t stride = static_cast<std::int64_t>(max_n_shell);
      const std::int64_t n_work = static_cast<std::int64_t>(nb) * stride;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_subs, d_metas)
#endif
      for (std::int64_t w = 0; w < n_work; ++w) {
        const int s = static_cast<int>(w / stride);
        const InterpSubDesc &sd = d_subs[s];
        if (!sd.conservative_interp && !sd.dual_energy) {
          continue;
        }
        const int sh = static_cast<int>(w - static_cast<std::int64_t>(s) * stride);
        if (sh >= sd.n_shell) {
          continue;
        }
        const int nz_lo = sd.gs2;
        const int nz_hi = sd.gd2 - 1 - sd.ge2;
        const int nz_mid = sd.ge2 - sd.gs2 + 1;
        const int ny_lo = sd.gs1;
        const int ny_hi = sd.gd1 - 1 - sd.ge1;
        const int ny_mid = sd.ge1 - sd.gs1 + 1;
        const int nx_lo = sd.gs0;
        const int n_z = (nz_lo + nz_hi) * sd.gplane;
        const int n_y = (ny_lo + ny_hi) * sd.gd0 * nz_mid;

        int ci = 0;
        int cj = 0;
        int ck = 0;
        if (sh < n_z) {
          int kz = 0;
          enzo::geo::unflatten_3d_plane(sh, sd.gd0, sd.gplane, ci, cj, kz);
          ck = (kz < nz_lo) ? kz : (sd.ge2 + 1 + (kz - nz_lo));
        } else if (sh < n_z + n_y) {
          const int r = sh - n_z;
          const int slab_y = sd.gd0 * nz_mid;
          int jy = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(r, sd.gd0, slab_y, ci, kk, jy);
          ck = sd.gs2 + kk;
          cj = (jy < ny_lo) ? jy : (sd.ge1 + 1 + (jy - ny_lo));
        } else {
          const int r = sh - n_z - n_y;
          const int slab_x = ny_mid * nz_mid;
          int ix = 0, jj = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(r, ny_mid, slab_x, jj, kk, ix);
          ck = sd.gs2 + kk;
          cj = sd.gs1 + jj;
          ci = (ix < nx_lo) ? ix : (sd.ge0 + 1 + (ix - nx_lo));
        }

        const std::size_t cidx = enzo::geo::grid_offset_3d(ci, cj, ck, sd.gd0, sd.gd1);
        const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);

        if (sd.conservative_interp && sd.dens_f >= 0) {
          const Real rho_g = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cstr + cidx];
          for (int f = 0; f < sd.nbf; ++f) {
            if (d_metas[sd.meta_off + f].is_conservative) {
              sd.d_child[static_cast<std::size_t>(f) * cstr + cidx] /= rho_g;
            }
          }
        }
        if (sd.dual_energy) {
          enzo::prolong::restore_def_total_energy_cell(sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f,
                                                       sd.te_f, sd.v1_f, sd.v2_f, sd.v3_f, sd.b1_f,
                                                       sd.b2_f, sd.b3_f, sd.use_mhd_rk != 0);
        }
      }
    }

    h_err = pack.download_scalar(s_err, 0, enzo::target::FieldGroupIndex::kCount);

    if (d_scratch != nullptr) {
      enzo::device_pool::free_device_slab(d_scratch, scratch_bytes);
    }
  }
  for (std::size_t k = 0; k < temp_recv_allocs.size(); ++k) {
    enzo::device_pool::free_device_slab(temp_recv_allocs[k], temp_recv_bytes[k]);
  }

  if (h_err != 0) {
    ENZO_VFAIL("P{}: Device error ({}) interpolating boundary for Grid ID {}.\n", MyProcessorNumber,
               h_err, inputs[0].child->GetGridID())
  }

  for (int s = 0; s < nsub; ++s) {
    grid *child = inputs[s].child;
#ifdef TRANSFER
    grid *parent = inputs[s].parent;
    if (!enzo::amr::is_accel_target(inputs[s].target)) {
      if (parent->ReturnRTFieldsDirty() || parent->RadiationPresent() ||
          MyProcessorNumber != parent->ReturnProcessorNumber())
        child->MarkRTFieldsDirty();
      if (parent->ReturnKdissH2IDirty() || MyProcessorNumber != parent->ReturnProcessorNumber())
        child->MarkKdissH2IDirty();
    }
#endif
    child->DebugCheck("InterpolateBoundaryFromParent (after)");
  }
  return SUCCESS;
}

}  // namespace

int grid::InterpolateBoundaryFromParentBatch(HierarchyEntry *Grids[], const int *local_indices,
                                             int count, enzo::amr::BoundaryFieldTarget target) {
  if (count <= 0 || Grids == NULL || local_indices == NULL) {
    return SUCCESS;
  }
  const bool accel_mode = enzo::amr::is_accel_target(target);
  if (!enzo::target::gpu_active() || (!accel_mode && enzo::hydro::is_mhd_ct(HydroMethod))) {
    for (int idx = 0; idx < count; ++idx) {
      const int g1 = local_indices[idx];
      if (Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData,
                                                             target) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  static thread_local std::vector<InterpPrepInput> batch_inputs;
  batch_inputs.clear();
  batch_inputs.reserve(static_cast<std::size_t>(count));

  const int par_prep_nt = enzo_omp::max_threads();
  const bool use_par_prep = (count >= 64 && par_prep_nt > 1);
  if (use_par_prep) {
    static thread_local std::vector<InterpPrepInput> par_preps;
    static thread_local std::vector<std::uint8_t> par_status;
    par_preps.resize(static_cast<std::size_t>(count));
    par_status.assign(static_cast<std::size_t>(count), 0U);
    int par_err_idx = -1;
    int par_err_code = 0;

    InterpPrepInput *const preps_ptr = par_preps.data();
    std::uint8_t *const status_ptr = par_status.data();

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int idx = 0; idx < count; ++idx) {
      const int g1 = local_indices[idx];
      grid *child = Grids[g1]->GridData;
      grid *parent = Grids[g1]->ParentGrid->GridData;
      if (child->CommunicationMethodShouldExit(parent)) {
        continue;
      }
      const int nbf = child->GetBoundaryTargetNumFields(target);
      if (child->NumberOfBaryonFields <= 0 || nbf <= 0 ||
          child->ProcessorNumber != MyProcessorNumber ||
          parent->ProcessorNumber != MyProcessorNumber) {
        status_ptr[idx] = 2U;
        continue;
      }

      InterpPrepInput &prep = preps_ptr[idx];
      prep = InterpPrepInput{};
      prep.child = child;
      prep.parent = parent;
      prep.direct_recv_buf = NULL;
      prep.target = target;
      prep.nbf = nbf;
      parent->ComputeRefinementFactors(child, prep.Refinement);

      if (!accel_mode) {
        const int df = FindField(Density, child->FieldType, child->NumberOfBaryonFields);
        if (df < 0) {
#ifdef _OPENMP
#pragma omp critical(sbc_parent_prep_err)
#endif
          {
            if (par_err_code == 0) {
              par_err_code = 1;
              par_err_idx = idx;
            }
          }
          continue;
        }
        prep.densfield = df;
      }

      for (int f = 0; f < nbf; ++f) {
        prep.FieldTypes[f] = child->GetBoundaryTargetFieldType(target, f);
      }
      if (InterpolationMethod == SecondOrderB) {
        for (int f = 0; f < nbf; ++f) {
          prep.SecondOrderBFlag[f] = 2;
        }
      }
      if (HydroMethod == Zeus_Hydro) {
        for (int f = 0; f < nbf; ++f) {
          prep.SecondOrderBFlag[f] =
              enzo::amr::zeus_stagger_shift_flag(static_cast<field_type>(prep.FieldTypes[f]));
        }
      }

      if (!check_subgrid_gpu_eligible(child->GridRank, nbf, target, prep.FieldTypes,
                                      prep.SecondOrderBFlag)) {
        status_ptr[idx] = 2U;
        continue;
      }

      const bool same_time = (child->Time == parent->Time);
      for (int f = 0; f < nbf; ++f) {
        const bool hn = (parent->GetBoundaryTargetFieldHost(target, f) != NULL);
        const bool ho = same_time ? hn
                                  : ((parent->GetBoundaryTargetOldFieldHost(target, f) != NULL) ||
                                     (accel_mode && hn));
        prep.has_new[f] = hn ? 1 : 0;
        prep.has_old[f] = ho ? 1 : 0;
      }

      prep.coef1 = Real(0.0);
      prep.coef2 = Real(1.0);
      if (child->Time != parent->Time) {
        if (parent->Time <= parent->OldTime) {
#ifdef _OPENMP
#pragma omp critical(sbc_parent_prep_err)
#endif
          {
            if (par_err_code == 0) {
              par_err_code = 2;
              par_err_idx = idx;
            }
          }
          continue;
        }
        prep.coef1 =
            enzo::max((parent->Time - child->Time) / (parent->Time - parent->OldTime), 0.0);
        prep.coef2 = (Real(1.0) - prep.coef1);
      }

      int StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION], TempDim[MAX_DIMENSION];
      prep.ParentTempSize = 1;
      prep.WorkSize = 1;
      bool geom_ok = true;
      for (int dim = 0; dim < child->GridRank; ++dim) {
        StartIndex[dim] = enzo::nint((child->CellLeftEdge[dim][0] - parent->CellLeftEdge[dim][0]) /
                                     child->CellWidth[dim][0]);
        EndIndex[dim] = enzo::nint((child->CellLeftEdge[dim][child->GridDimension[dim] - 1] +
                                    child->CellWidth[dim][child->GridDimension[dim] - 1] -
                                    parent->CellLeftEdge[dim][0]) /
                                   child->CellWidth[dim][0]) -
                        1;
        prep.Offset[dim] =
            StartIndex[dim] - int(StartIndex[dim] / prep.Refinement[dim]) * prep.Refinement[dim];
        StartIndex[dim] = int(StartIndex[dim] / prep.Refinement[dim]) * prep.Refinement[dim];
        EndIndex[dim] = (int(EndIndex[dim] / prep.Refinement[dim]) + 1) * prep.Refinement[dim] - 1;
        prep.ParentStartIndex[dim] = StartIndex[dim] / prep.Refinement[dim];
        prep.ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / prep.Refinement[dim];
        prep.ParentDim[dim] = parent->GridDimension[dim];
        prep.ParentTempStartIndex[dim] = prep.Refinement[dim];
        prep.ParentTempEndIndex[dim] = prep.Refinement[dim] * (prep.ParentTempDim[dim] + 1) - 1;
        prep.ParentStartIndex[dim] -= 1;
        prep.ParentTempDim[dim] += 2;
        if (prep.ParentStartIndex[dim] < 0 ||
            prep.ParentStartIndex[dim] + prep.ParentTempDim[dim] > parent->GridDimension[dim]) {
#ifdef _OPENMP
#pragma omp critical(sbc_parent_prep_err)
#endif
          {
            if (par_err_code == 0) {
              par_err_code = 3;
              par_err_idx = idx;
            }
          }
          geom_ok = false;
          break;
        }
        TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;
        prep.ParentTempSize *= prep.ParentTempDim[dim];
        prep.WorkSize *= (TempDim[dim] / prep.Refinement[dim] + 1);
      }
      if (geom_ok) {
        status_ptr[idx] = 1U;
      }
    }

    if (par_err_code == 1) {
      ENZO_FAIL("No density field!\n");
    } else if (par_err_code == 2) {
      ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
    } else if (par_err_code == 3) {
      const int g1 = local_indices[par_err_idx];
      ENZO_VFAIL("Parent grid not big enough for interpolation! Grid ID {}\n",
                 Grids[g1]->GridData->GetGridID());
    }

    for (int idx = 0; idx < count; ++idx) {
      if (status_ptr[idx] == 1U) {
        batch_inputs.push_back(preps_ptr[idx]);
      } else if (status_ptr[idx] == 2U) {
        const int g1 = local_indices[idx];
        if (Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData,
                                                               target) == FAIL) {
          return FAIL;
        }
      }
    }
    if (!batch_inputs.empty()) {
      return run_interp_boundary_batch_gpu(batch_inputs.data(),
                                           static_cast<int>(batch_inputs.size()));
    }
    return SUCCESS;
  }

  int cached_dens_f = -1;

  for (int idx = 0; idx < count; ++idx) {
    const int g1 = local_indices[idx];
    grid *child = Grids[g1]->GridData;
    grid *parent = Grids[g1]->ParentGrid->GridData;
    if (child->CommunicationMethodShouldExit(parent)) {
      continue;
    }
    const int nbf = child->GetBoundaryTargetNumFields(target);
    if (child->NumberOfBaryonFields <= 0 || nbf <= 0 ||
        child->ProcessorNumber != MyProcessorNumber ||
        parent->ProcessorNumber != MyProcessorNumber) {
      if (child->InterpolateBoundaryFromParent(parent, target) == FAIL) {
        return FAIL;
      }
      continue;
    }

    InterpPrepInput prep{};
    prep.child = child;
    prep.parent = parent;
    prep.direct_recv_buf = NULL;
    prep.target = target;
    prep.nbf = nbf;
    parent->ComputeRefinementFactors(child, prep.Refinement);

    if (!accel_mode) {
      if (cached_dens_f >= 0 && cached_dens_f < child->NumberOfBaryonFields &&
          child->FieldType[cached_dens_f] == Density) {
        prep.densfield = cached_dens_f;
      } else {
        if ((prep.densfield = FindField(Density, child->FieldType, child->NumberOfBaryonFields)) <
            0) {
          ENZO_FAIL("No density field!\n");
        }
        cached_dens_f = prep.densfield;
      }
    }

    for (int f = 0; f < nbf; ++f) {
      prep.FieldTypes[f] = child->GetBoundaryTargetFieldType(target, f);
    }

    if (InterpolationMethod == SecondOrderB) {
      for (int f = 0; f < nbf; ++f) {
        prep.SecondOrderBFlag[f] = 2;
      }
    }
    if (HydroMethod == Zeus_Hydro) {
      for (int f = 0; f < nbf; ++f) {
        prep.SecondOrderBFlag[f] =
            enzo::amr::zeus_stagger_shift_flag(static_cast<field_type>(prep.FieldTypes[f]));
      }
    }

    if (!check_subgrid_gpu_eligible(child->GridRank, nbf, target, prep.FieldTypes,
                                    prep.SecondOrderBFlag)) {
      if (child->InterpolateBoundaryFromParent(parent, target) == FAIL) {
        return FAIL;
      }
      continue;
    }

    const bool same_time = (child->Time == parent->Time);
    for (int f = 0; f < nbf; ++f) {
      const bool hn = (parent->GetBoundaryTargetFieldHost(target, f) != NULL);
      const bool ho = same_time ? hn
                                : ((parent->GetBoundaryTargetOldFieldHost(target, f) != NULL) ||
                                   (accel_mode && hn));
      prep.has_new[f] = hn ? 1 : 0;
      prep.has_old[f] = ho ? 1 : 0;
    }

    prep.coef1 = Real(0.0);
    prep.coef2 = Real(1.0);
    if (child->Time != parent->Time) {
      if (parent->Time <= parent->OldTime) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      prep.coef1 = enzo::max((parent->Time - child->Time) / (parent->Time - parent->OldTime), 0.0);
      prep.coef2 = (Real(1.0) - prep.coef1);
    }

    int StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION], TempDim[MAX_DIMENSION];
    prep.ParentTempSize = 1;
    prep.WorkSize = 1;
    for (int dim = 0; dim < child->GridRank; ++dim) {
      StartIndex[dim] = enzo::nint((child->CellLeftEdge[dim][0] - parent->CellLeftEdge[dim][0]) /
                                   child->CellWidth[dim][0]);
      EndIndex[dim] = enzo::nint((child->CellLeftEdge[dim][child->GridDimension[dim] - 1] +
                                  child->CellWidth[dim][child->GridDimension[dim] - 1] -
                                  parent->CellLeftEdge[dim][0]) /
                                 child->CellWidth[dim][0]) -
                      1;
      prep.Offset[dim] =
          StartIndex[dim] - int(StartIndex[dim] / prep.Refinement[dim]) * prep.Refinement[dim];
      StartIndex[dim] = int(StartIndex[dim] / prep.Refinement[dim]) * prep.Refinement[dim];
      EndIndex[dim] = (int(EndIndex[dim] / prep.Refinement[dim]) + 1) * prep.Refinement[dim] - 1;
      prep.ParentStartIndex[dim] = StartIndex[dim] / prep.Refinement[dim];
      prep.ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / prep.Refinement[dim];
      prep.ParentDim[dim] = parent->GridDimension[dim];
      prep.ParentTempStartIndex[dim] = prep.Refinement[dim];
      prep.ParentTempEndIndex[dim] = prep.Refinement[dim] * (prep.ParentTempDim[dim] + 1) - 1;
      prep.ParentStartIndex[dim] -= 1;
      prep.ParentTempDim[dim] += 2;
      if (prep.ParentStartIndex[dim] < 0 ||
          prep.ParentStartIndex[dim] + prep.ParentTempDim[dim] > parent->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, prep.ParentStartIndex[dim], prep.ParentTempDim[dim], parent->GridDimension[dim])
      }
      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;
      prep.ParentTempSize *= prep.ParentTempDim[dim];
      prep.WorkSize *= (TempDim[dim] / prep.Refinement[dim] + 1);
    }
    batch_inputs.push_back(prep);
  }

  if (!batch_inputs.empty()) {
    return run_interp_boundary_batch_gpu(batch_inputs.data(),
                                         static_cast<int>(batch_inputs.size()));
  }
  return SUCCESS;
}
int grid::InterpolateBoundaryFromParent(grid *ParentGrid, enzo::amr::BoundaryFieldTarget target) {
  /* Return if this doesn't involve us. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* declarations */

  int StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  int ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  int Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  int ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  int ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  int ParentDim[MAX_DIMENSION];
  int ParentTempSize, WorkSize, TempSize, One = 1, Zero = 0;
  int i, j, k, dim, field, fieldindex, tempindex, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  const bool accel_mode = enzo::amr::is_accel_target(target);
  const bool can_direct_recv = accel_mode || !enzo::hydro::is_mhd_ct(HydroMethod);
  const int nbf = this->GetBoundaryTargetNumFields(target);

  if (NumberOfBaryonFields > 0 && nbf > 0) {
    interp_error = FALSE;

    if (accel_mode && ProcessorNumber == MyProcessorNumber && AccelerationField[0] == NULL) {
      this->AllocateAccelSlab(this->GetGridSize(), true);
    }

    int TargetFieldTypes[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    for (field = 0; field < nbf; field++) {
      TargetFieldTypes[field] = this->GetBoundaryTargetFieldType(target, field);
    }

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    int densfield = -1;

    if (!accel_mode) {
      if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
        ENZO_FAIL("No density field!\n");
      }
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];

    for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
      SecondOrderBFlag[i] = 0;
    }

    if (InterpolationMethod == SecondOrderB)
      for (field = 0; field < nbf; field++) {
        SecondOrderBFlag[field] = 2;
      }
    if (HydroMethod == Zeus_Hydro) {
      for (field = 0; field < nbf; field++) {
        SecondOrderBFlag[field] =
            enzo::amr::zeus_stagger_shift_flag(static_cast<field_type>(TargetFieldTypes[field]));
      }
    }

    /* Compute coefficient factors for linear interpolation in time.
       Note: interp = coef1*Old + coef2*New. */

    Real coef1 = 0, coef2 = 1;
    if (Time != ParentGrid->Time) {
      if (ParentGrid->Time <= ParentGrid->OldTime) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      coef1 = enzo::max((ParentGrid->Time - Time) / (ParentGrid->Time - ParentGrid->OldTime), 0.0);
      coef2 = (1.0 - coef1);
    }

    /* Compute the start and end indicies (in this grid units) of this grid
       within it's parent */
    /* StartIndex = cells from left edge of parent active region
	                      to left edge of grid total region
		  + boundary cells of parent grid (current grid units). */
    /*   EndIndex = cells from left  edge of parent active region
	                      to right edge of grid total region
		  + boundary cells of parent grid (current grid units). */
    /* Ee adjust StartIndex and EndIndex to start and end at a parental
       cell edge - this means interpolating a larger region than is
       necessary. */

    ParentTempSize = 1;
    TempSize = 1;
    WorkSize = 1;
    for (dim = 0; dim < GridRank; dim++) {
      StartIndex[dim] =
          enzo::nint((CellLeftEdge[dim][0] - ParentGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
      EndIndex[dim] =
          enzo::nint((CellLeftEdge[dim][GridDimension[dim] - 1] +
                      CellWidth[dim][GridDimension[dim] - 1] - ParentGrid->CellLeftEdge[dim][0]) /
                     CellWidth[dim][0]) -
          1;

      /* Record the offset between the real StartIndex and the one adjusted
	 to conform with the parent. */

      Offset[dim] = StartIndex[dim] - int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];

      /* Adjust Start/end index to conform with parental cell edges. */

      StartIndex[dim] = int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (int(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;

      /* Compute values for the ParentTemp fields. */

      ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
      ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
      ParentDim[dim] = ParentGrid->GridDimension[dim];

      /* Set the start and and end indicies to pass to interpolate. */

      ParentTempStartIndex[dim] = Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (ParentTempDim[dim] + 1) - 1;

      /* Add padding cells to each side of ParentTemp (2 for 5-point HP prolongation when
         in bounds, else 1 with safe clamping inside prolong_field_hp). */

      const bool use_hp_prolong =
          (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ);
      const int n_coarse_dim = ParentTempDim[dim];
      const int want_pad = use_hp_prolong ? 2 : 1;
      const int pad_d =
          (ParentStartIndex[dim] >= want_pad &&
           ParentStartIndex[dim] + n_coarse_dim + want_pad <= ParentGrid->GridDimension[dim])
              ? want_pad
              : 1;
      ParentTempStartIndex[dim] = pad_d * Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (n_coarse_dim + pad_d) - 1;
      ParentStartIndex[dim] -= pad_d;
      ParentTempDim[dim] += 2 * pad_d;
      if (ParentStartIndex[dim] < 0 ||
          ParentStartIndex[dim] + ParentTempDim[dim] > ParentGrid->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, ParentStartIndex[dim], ParentTempDim[dim], ParentGrid->GridDimension[dim])
      }

      /* Compute the dimensions of the current grid temporary field. */

      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

      /* Compute size of current grid (in floats) for the temp fields. */

      ParentTempSize *= ParentTempDim[dim];
      TempSize *= TempDim[dim];
      WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
    }

    /* Fill out the rest if dim < MAX_DIMENSION. */

    for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
      ParentTempDim[dim] = 1;
      ParentStartIndex[dim] = 0;
      ParentTempEndIndex[dim] = 0;
      ParentDim[dim] = 1;
      TempDim[dim] = 1;
      Offset[dim] = 0;
    }

    /* If posting a receive, then record details of call. */

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
        ProcessorNumber != ParentGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
      grid *self = this;
      enzo::mpi::stage_grid_receive(
          self, ParentGrid, 1, /*parallel_safe=*/true,
          /*g2_readonly=*/can_direct_recv,
          [self, ParentGrid, target](fluxes **[], int[], TopGridData *) -> int {
            return self->InterpolateBoundaryFromParent(ParentGrid, target);
          });
    }
#endif /* USE_MPI */

    /* Copy data from other processor if needed (modify ParentDim and
       ParentStartIndex to reflect the fact that we are only coping part of
       the grid. */

    Real *direct_recv_buf = NULL;
    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      int NewOrOld = (Time == ParentGrid->Time) ? NEW_ONLY : NEW_AND_OLD;
      const int send_field = accel_mode ? ACCELERATION_FIELDS : ALL_FIELDS;
#ifdef USE_MPI
      if (can_direct_recv && CommunicationDirection == COMMUNICATION_RECEIVE) {
        direct_recv_buf = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
      } else
#endif
      {
        ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, send_field, NewOrOld,
                                            ParentStartIndex, ParentTempDim);
        if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
            CommunicationDirection == COMMUNICATION_SEND)
          return SUCCESS;
      }
      for (dim = 0; dim < GridRank; dim++) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    }

    /* Return if this is not our concern. */

    if (ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    if ((ParentGrid->ProcessorNumber == MyProcessorNumber || direct_recv_buf != NULL) &&
        check_subgrid_gpu_eligible(GridRank, nbf, target, TargetFieldTypes, SecondOrderBFlag)) {
      InterpPrepInput prep{};
      prep.child = this;
      prep.parent = ParentGrid;
      prep.direct_recv_buf = direct_recv_buf;
      prep.target = target;
      for (dim = 0; dim < MAX_DIMENSION; ++dim) {
        prep.ParentStartIndex[dim] = ParentStartIndex[dim];
        prep.ParentTempStartIndex[dim] = ParentTempStartIndex[dim];
        prep.ParentTempEndIndex[dim] = ParentTempEndIndex[dim];
        prep.ParentTempDim[dim] = ParentTempDim[dim];
        prep.ParentDim[dim] = ParentDim[dim];
        prep.Refinement[dim] = Refinement[dim];
        prep.Offset[dim] = Offset[dim];
      }
      prep.ParentTempSize = ParentTempSize;
      prep.WorkSize = WorkSize;
      prep.densfield = densfield;
      prep.nbf = nbf;
      prep.coef1 = coef1;
      prep.coef2 = coef2;
      const bool same_time = (Time == ParentGrid->Time);
      for (int f = 0; f < nbf; ++f) {
        prep.FieldTypes[f] = TargetFieldTypes[f];
        prep.SecondOrderBFlag[f] = SecondOrderBFlag[f];
        const bool hn = (direct_recv_buf != NULL) ||
                        (ParentGrid->GetBoundaryTargetFieldHost(target, f) != NULL);
        const bool ho = same_time
                            ? hn
                            : ((direct_recv_buf != NULL) ||
                               (ParentGrid->GetBoundaryTargetOldFieldHost(target, f) != NULL) ||
                               (accel_mode && hn));
        prep.has_new[f] = hn ? 1 : 0;
        prep.has_old[f] = ho ? 1 : 0;
      }
      const int ret = run_interp_boundary_batch_gpu(&prep, 1);
      // direct_recv_buf is owned and freed by ExchangeContext after callback completes.
      return ret;
    }

    const bool shell_conservative = (!accel_mode && ConservativeInterpolation != FALSE);
    if (!shell_conservative && !enzo::target::gpu_active() &&
        (ParentGrid->ProcessorNumber == MyProcessorNumber || direct_recv_buf != NULL) &&
        check_subgrid_shell_eligible(GridRank, nbf, target, TargetFieldTypes, SecondOrderBFlag)) {
      const int ret = run_interp_boundary_host_shell_only(
          this, ParentGrid, direct_recv_buf, /*recv_is_preblended=*/false, target, ParentStartIndex,
          ParentTempStartIndex, ParentTempEndIndex, ParentDim, Refinement, Offset, ParentTempSize,
          nbf, TargetFieldTypes, SecondOrderBFlag, coef1, coef2, (Time == ParentGrid->Time),
          enzo_omp::inner_threads());
      if (ret == FAIL) {
        return FAIL;
      }
#ifdef TRANSFER
      if (!accel_mode) {
        if (ParentGrid->ReturnRTFieldsDirty() || ParentGrid->RadiationPresent() ||
            MyProcessorNumber != ParentGrid->ProcessorNumber) {
          this->MarkRTFieldsDirty();
        }
        if (ParentGrid->ReturnKdissH2IDirty() || MyProcessorNumber != ParentGrid->ProcessorNumber) {
          this->MarkKdissH2IDirty();
        }
      }
#endif
      this->DebugCheck("InterpolateBoundaryFromParent (after)");
      return SUCCESS;
    }

    if (enzo::target::gpu_active()) {
      if (!accel_mode) {
        if (direct_recv_buf == NULL && ParentGrid->ProcessorNumber == MyProcessorNumber) {
          const std::uint32_t pmask = (Time == ParentGrid->Time)
                                          ? enzo::target::kBaryons
                                          : (enzo::target::kBaryons | enzo::target::kOldBaryons);
          ParentGrid->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      } else {
        if (direct_recv_buf == NULL && ParentGrid->ProcessorNumber == MyProcessorNumber) {
          const bool has_old_acc = (ParentGrid->OldAccelerationField[0] != NULL);
          const std::uint32_t pmask = (Time == ParentGrid->Time || !has_old_acc)
                                          ? enzo::target::kAccel
                                          : (enzo::target::kAccel | enzo::target::kOldAccel);
          ParentGrid->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      }
    }

    /* Reusable thread-local scratch space (eliminating tens of thousands of
       per-call heap allocations and zero-fill memsets). */

    thread_local std::vector<Real> ibfp_temp_field;
    thread_local std::vector<Real> ibfp_temp_dens;
    thread_local std::vector<Real> ibfp_work;
    thread_local std::vector<Real> ibfp_parent_temp;
    const std::size_t u_temp = static_cast<std::size_t>(TempSize);
    const std::size_t u_work = static_cast<std::size_t>(WorkSize);
    const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
    const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(nbf);
    if (ibfp_temp_field.size() < u_temp)
      ibfp_temp_field.resize(u_temp);
    if (ibfp_temp_dens.size() < u_temp)
      ibfp_temp_dens.resize(u_temp);
    if (ibfp_work.size() < u_work)
      ibfp_work.resize(u_work);
    if (ibfp_parent_temp.size() < u_all_ptemp)
      ibfp_parent_temp.resize(u_all_ptemp);
    TemporaryField = ibfp_temp_field.data();
    TemporaryDensityField = ibfp_temp_dens.data();
    Work = ibfp_work.data();
    for (field = 0; field < nbf; field++)
      ParentTemp[field] = ibfp_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;

    /* Copy just the required section from the parent fields to the temp
       space, doing the linear interpolation in time as we do it. */

    const int inner_nt = enzo_omp::inner_threads();
    const bool parallel_fields = (inner_nt > 1 && nbf > 1 && TempSize >= 32768);
    thread_local std::vector<Real> ibfp_par_temp;
    thread_local std::vector<Real> ibfp_par_work;
    Real *ibfp_par_temp_ptr = nullptr;
    Real *ibfp_par_work_ptr = nullptr;
    if (parallel_fields) {
      const std::size_t u_all_temp = static_cast<std::size_t>(inner_nt) * u_temp;
      const std::size_t u_all_work = static_cast<std::size_t>(inner_nt) * u_work;
      if (ibfp_par_temp.size() < u_all_temp)
        ibfp_par_temp.resize(u_all_temp);
      if (ibfp_par_work.size() < u_all_work)
        ibfp_par_work.resize(u_all_work);
      ibfp_par_temp_ptr = ibfp_par_temp.data();
      ibfp_par_work_ptr = ibfp_par_work.data();
    }
    int failed_field = -1;
    const bool use_conservative = (!accel_mode && ConservativeInterpolation != FALSE);
    interpolation_type DensInterpolationMethod = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro && !accel_mode)
      DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
    {
      /* Step 1: combine3d for every field in parallel. */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int f = 0; f < nbf; f++) {
        int VelocityShiftFlag = 0;
        Real *ParentNew = (direct_recv_buf != NULL)
                              ? &direct_recv_buf[f * ParentTempSize]
                              : ParentGrid->GetBoundaryTargetFieldHost(target, f);
        Real *ParentOld =
            (direct_recv_buf != NULL)
                ? ((Time == ParentGrid->Time) ? ParentNew
                                              : &direct_recv_buf[(nbf + f) * ParentTempSize])
                : ((Time == ParentGrid->Time)
                       ? ParentNew
                       : ParentGrid->GetBoundaryTargetOldFieldHost(target, f));
        if (accel_mode && ParentOld == NULL) {
          ParentOld = ParentNew;
        }

        if (ParentOld != NULL && ParentNew != NULL) {
          FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentNew, &coef2, ParentTemp[f], ParentDim,
                                  ParentDim + 1, ParentDim + 2, ParentTempDim, ParentTempDim + 1,
                                  ParentTempDim + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                  ParentStartIndex + 1, ParentStartIndex + 2, &VelocityShiftFlag,
                                  Refinement);
        } else {
          std::fill_n(ParentTemp[f], u_ptemp, Real(0));
        }
      }

      /* Step 2: multiply non-density ParentTemp fields by ParentTemp[densfield] in parallel. */
      if (use_conservative) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int f = 0; f < nbf; f++) {
          if (MakeFieldConservative(static_cast<field_type>(TargetFieldTypes[f]))) {
            FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One, &One,
                                 &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                                 &Zero);
          }
        }
      }

      /* Step 3: interpolate density field on one thread (must precede div3d on other fields). */
      if (!accel_mode) {
        const bool use_hp_dens = (DensInterpolationMethod == FourthOrderPPM5 ||
                                  DensInterpolationMethod == FifthOrderWENOZ);
#ifdef _OPENMP
#pragma omp single
#endif
        {
          if (use_hp_dens) {
            int p_sub[3] = {0, 0, 0};
            for (int d = 0; d < GridRank; ++d) {
              p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
            }
            enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[densfield], ParentTempDim, p_sub,
                                           Refinement, TemporaryDensityField, TempDim,
                                           DensInterpolationMethod, /*apply_floor=*/true,
                                           DensityFloor);
          } else {
            FORTRAN_NAME(interpolate)(
                &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
                ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
                &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
          }
        }
      }

      if (!interp_error) {
        Real *LocalTempField = TemporaryField;
        Real *LocalWork = Work;
        if (parallel_fields) {
#ifdef _OPENMP
          const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
          const std::size_t tid = 0;
#endif
          LocalTempField = ibfp_par_temp_ptr + tid * u_temp;
          LocalWork = ibfp_par_work_ptr + tid * u_work;
        }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int f = 0; f < nbf; f++) {
          const field_type ft = static_cast<field_type>(TargetFieldTypes[f]);
          interpolation_type LocalInterpMethod = InterpolationMethod;
          if (HydroMethod == Zeus_Hydro)
            LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
          if (FieldTypeNoInterpolate(ft) == TRUE) {
            LocalInterpMethod = FirstOrderA;
            if (ft == RaySegments)
              continue;
          }

          int local_err = FALSE;
          if (ft == DebugField) {
            std::fill_n(LocalTempField, u_temp, Real(0));
          } else if (accel_mode || ft != Density) {
            if (LocalInterpMethod == FourthOrderPPM5 || LocalInterpMethod == FifthOrderWENOZ) {
              int p_sub[3] = {0, 0, 0};
              for (int d = 0; d < GridRank; ++d) {
                p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
              }
              const bool pos_floor = (ft == InternalEnergy || ft == TotalEnergy);
              enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[f], ParentTempDim, p_sub,
                                             Refinement, LocalTempField, TempDim, LocalInterpMethod,
                                             pos_floor, Real(tiny_number));
            } else {
              FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim,
                                        ParentTempStartIndex, ParentTempEndIndex, Refinement,
                                        LocalTempField, TempDim, ZeroVector, LocalWork,
                                        &LocalInterpMethod, &SecondOrderBFlag[f], &local_err);
            }
            if (local_err) {
#ifdef _OPENMP
#pragma omp critical(interp_boundary_err)
#endif
              {
                if (failed_field < 0 || f < failed_field)
                  failed_field = f;
              }
              continue;
            }
          }

          if (use_conservative)
            if (MakeFieldConservative(ft))
              FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                                  &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                                  &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);

          Real *LocalFieldPtr =
              (!accel_mode && ft == Density) ? TemporaryDensityField : LocalTempField;
          Real *DstField = this->GetBoundaryTargetFieldHost(target, f);
          if (DstField == NULL) {
            continue;
          }

          /* Copy needed portion of temp field to current grid. */

          /* a) j/k slices. */

          for (int kk = 0; kk < GridDimension[2]; kk++)
            for (int jj = 0; jj < GridDimension[1]; jj++) {
              int tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              int fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (int ii = 0; ii < GridStartIndex[0]; ii++)
                DstField[fidx + ii] = LocalFieldPtr[tidx + ii];
              for (int ii = GridEndIndex[0] + 1; ii < GridDimension[0]; ii++)
                DstField[fidx + ii] = LocalFieldPtr[tidx + ii];
            }

          /* b) k/i slices. */

          for (int jj = 0; jj < GridStartIndex[1]; jj++)
            for (int kk = 0; kk < GridDimension[2]; kk++) {
              int tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              int fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (int ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                DstField[fidx] = LocalFieldPtr[tidx];
            }
          for (int jj = GridEndIndex[1] + 1; jj < GridDimension[1]; jj++)
            for (int kk = 0; kk < GridDimension[2]; kk++) {
              int tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              int fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (int ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                DstField[fidx] = LocalFieldPtr[tidx];
            }

          /* c) i/j slices. */

          for (int kk = 0; kk < GridStartIndex[2]; kk++)
            for (int jj = 0; jj < GridDimension[1]; jj++) {
              int tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              int fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (int ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                DstField[fidx] = LocalFieldPtr[tidx];
            }
          for (int kk = GridEndIndex[2] + 1; kk < GridDimension[2]; kk++)
            for (int jj = 0; jj < GridDimension[1]; jj++) {
              int tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              int fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (int ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                DstField[fidx] = LocalFieldPtr[tidx];
            }
        }  // end loop over fields
      }
    }
    // direct_recv_buf is owned and freed by ExchangeContext after callback completes.

    if (interp_error) {
      enzo::print(
          "P{}: Error interpolating density.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, ParentGrid->ID, ParentGrid->GridLeftEdge[0],
          ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0],
          ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2], this->ID,
          this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("");
    }

    if (failed_field >= 0) {
      const char *flabel = (!accel_mode && DataLabel[failed_field] != NULL)
                               ? DataLabel[failed_field]
                               : "Acceleration";
      enzo::print(
          "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, failed_field, flabel, ParentGrid->ID, ParentGrid->GridLeftEdge[0],
          ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0],
          ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2], this->ID,
          this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("");
    }

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields.
       This is necessary because the interpolation introduces small
       descrepancies between the two fields which are normally kept in sync. */

    if (!accel_mode && DualEnergyFormalism)
      if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
        ENZO_FAIL("Error in grid->RestoreEnergyConsisitency.\n");
      }

    if (!accel_mode && enzo::hydro::is_mhd_ct(HydroMethod) == TRUE) {
      Real *MHDChildTemp[3] = {NULL, NULL, NULL};
      Real dummy_val = 1.0;

      int MHDParentTempDims[3][3], MHDChildTempDims[3][3], MHDParentDims[3][3];

      int MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1};

      // Compute parent cell widths without dereferencing NULL ParentGrid->CellWidth on remote ranks.
      ParentDx = (ParentGrid->CellWidth[0] != NULL)
                     ? ParentGrid->CellWidth[0][0]
                     : ((GridRank > 0 && CellWidth[0] != NULL) ? CellWidth[0][0] * Refinement[0]
                                                               : FLOAT(1.0));
      ParentDy = (ParentGrid->CellWidth[1] != NULL)
                     ? ParentGrid->CellWidth[1][0]
                     : ((GridRank > 1 && CellWidth[1] != NULL) ? CellWidth[1][0] * Refinement[1]
                                                               : FLOAT(1.0));
      ParentDz = (ParentGrid->CellWidth[2] != NULL)
                     ? ParentGrid->CellWidth[2][0]
                     : ((GridRank > 2 && CellWidth[2] != NULL) ? CellWidth[2][0] * Refinement[2]
                                                               : FLOAT(1.0));

      //
      // the field loop
      //

      if (enzo::target::gpu_active()) {
        if (ParentGrid->ProcessorNumber == MyProcessorNumber) {
          const std::uint32_t mhd_pmask = (Time == ParentGrid->Time)
                                              ? enzo::target::kMhdCt
                                              : (enzo::target::kMhdCt | enzo::target::kOldMhdCt);
          ParentGrid->RequireOnHost(mhd_pmask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
      }

      for (field = 0; field < 3; field++) {
        for (dim = 0; dim < 3; dim++) {
          //Also saved for CID
          MHDParentTempPermanent[dim] = ParentTempDim[dim];
          MHDRefinementFactors[dim] = Refinement[dim];

          //Dimension of parent.  If it's off processor, it's only the dimension of the relevant
          //region.
          MHDParentDims[field][dim] = ParentDim[dim] + MHDAdd[field][dim];

          //Dimension of relevant region.
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];

          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }

        if (MHDParentTemp[field] != NULL)
          delete[] MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = -10000000.0;

        Real *ParentOld = ParentGrid->OldMagneticField[field];

        if (Time == ParentGrid->Time)
          ParentOld = ParentGrid->MagneticField[field];

        //Linear combination in time of the parent grid.

        FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentGrid->MagneticField[field], &coef2,
                                MHDParentTemp[field], MHDParentDims[field],
                                MHDParentDims[field] + 1, MHDParentDims[field] + 2,
                                MHDParentTempDims[field], MHDParentTempDims[field] + 1,
                                MHDParentTempDims[field] + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                ParentStartIndex + 1, ParentStartIndex + 2, &Zero, &Zero);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 0 == 1)
          enzo::print(stderr, "Parent StartIndex {} {} {} \n", ParentStartIndex[0],
                      ParentStartIndex[1], ParentStartIndex[2]);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 1 == 0)
          for (k = 0; k < MHDParentTempDims[field][2]; k++)
            for (j = 0; j < MHDParentTempDims[field][1]; j++)
              for (i = 0; i < MHDParentTempDims[field][0]; i++) {
                int index = i + MHDParentTempDims[field][0] * (j + MHDParentTempDims[field][1] * k);
                enzo::print(stderr, "MHD: ({},{},{},{}) {:f}*{:f} + {:f}*{:f} = {:f}\n", field, i,
                            j, k, coef1, ParentOld[index], coef2,
                            ParentGrid->MagneticField[field][index], MHDParentTemp[field][index]);
              }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      MHD_ProlongAllocate(TempDim);
      int Step = 1;
      int mhd_interpolate_face = 0;

      //FILL
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim,
          &dummy_val, &dummy_val, &dummy_val, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy,
          DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &ParentDx, &ParentDy, &ParentDz,
          &mhd_interpolate_face, &Step, &Step);

      Step = 2;

      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim,
          &dummy_val, &dummy_val, &dummy_val, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy,
          DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &ParentDx, &ParentDy, &ParentDz,
          &mhd_interpolate_face, &Step, &Step);

      for (field = 0; field < 3; field++) {
        for (k = 0; k < MHDChildTempDims[field][2]; k++)
          for (j = 0; j < MHDChildTempDims[field][1]; j++)
            for (i = 0; i < MHDChildTempDims[field][0]; i++) {
              tempindex = ((i) + (j)*MHDChildTempDims[field][0] +
                           (k)*MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);

              //      if(  MHDChildTemp[field][tempindex] !=  MHDChildTemp[field][tempindex] ){
              //
              //	fprintf(stderr,"Error: Bad Child Temp. %" ISYM" (%" ISYM",%" ISYM",%" ISYM")\n",
              //		field,i,j,k);
              //      }

            }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      for (field = 0; field < 3; field++) {
        // i faces
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++) {
            tempindex = ((0 + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                         (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
            fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0];
            for (i = 0; i < MHDStartIndex[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }
            for (i = MHDEndIndex[field][0] + 1; i < MagneticDims[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }

          }  //i faces

        // Left j face

        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MHDStartIndex[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //left j face (i loop)

        // Right j face
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = MHDEndIndex[field][1] + 1; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //right j face (i loop)

        // Left k face

        for (k = 0; k < MHDStartIndex[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  // left k face ( i loop)

        // right k face

        for (k = MHDEndIndex[field][2] + 1; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;

              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];
              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }  // right k face ( i loop)
      }  //field

      for (field = 0; field < 3; field++) {
        delete[] MHDParentTemp[field];
        MHDParentTemp[field] = NULL;
        delete[] MHDChildTemp[field];

        if (ParentGrid->ProcessorNumber != MyProcessorNumber) {
          ParentGrid->FreeMagneticFieldSlot(field);
          ParentGrid->FreeOldMagneticFieldSlot(field);
          ParentGrid->FreeElectricFieldSlot(field);
        }  //ParentProc
      }  //field
      this->MHD_ProlongFree();
    }  //UseMHDCT
  }  // end: if (NumberOfBaryonFields > 0)

#ifdef TRANSFER
  if (!accel_mode) {
    if (ParentGrid->ReturnRTFieldsDirty() || ParentGrid->RadiationPresent() ||
        MyProcessorNumber != ParentGrid->ProcessorNumber)
      this->MarkRTFieldsDirty();
    if (ParentGrid->ReturnKdissH2IDirty() || MyProcessorNumber != ParentGrid->ProcessorNumber)
      this->MarkKdissH2IDirty();
  }
#endif

  this->DebugCheck("InterpolateBoundaryFromParent (after)");

  /* Clean up if we have transfered data into ParentGrid. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && can_direct_recv)) {
    if (accel_mode) {
      ParentGrid->ReleaseAccelSlab();
      ParentGrid->ReleaseOldAccelSlab();
    } else {
      ParentGrid->DeleteAllFields();
    }
  }

  return SUCCESS;
}

namespace enzo::amr {

bool ExchangeAndInterpolateParentBoundariesHost([[maybe_unused]] HierarchyEntry *Grids[],
                                                [[maybe_unused]] int NumberOfGrids,
                                                [[maybe_unused]] int level,
                                                [[maybe_unused]] BoundaryFieldTarget target) {
#if defined(BITWISE_IDENTICALITY) || defined(FORCE_MSG_PROGRESS)
  return false;
#else
  if (NumberOfGrids <= 0 || enzo::target::gpu_active()) {
    return false;
  }
  const bool accel_mode = is_accel_target(target);
  if (!accel_mode && (enzo::hydro::is_mhd_ct(HydroMethod) || ConservativeInterpolation != FALSE)) {
    return false;
  }

  grid *probe_g = nullptr;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] != nullptr && Grids[g1]->GridData != nullptr &&
        Grids[g1]->ParentGrid != nullptr && Grids[g1]->ParentGrid->GridData != nullptr) {
      probe_g = Grids[g1]->GridData;
      break;
    }
  }
  if (probe_g == nullptr || probe_g->GetGridRank() != 3) {
    return false;
  }
  const int probe_nbf = probe_g->GetBoundaryTargetNumFields(target);
  if (probe_g->ReturnNumberOfBaryonFields() <= 0 || probe_nbf <= 0) {
    return false;
  }
  int probe_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int probe_s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < probe_nbf; ++f) {
    probe_ft[f] = probe_g->GetBoundaryTargetFieldType(target, f);
    if (InterpolationMethod == SecondOrderB) {
      probe_s2b[f] = 2;
    } else if (HydroMethod == Zeus_Hydro) {
      probe_s2b[f] = zeus_stagger_shift_flag(static_cast<field_type>(probe_ft[f]));
    }
  }
  if (!check_subgrid_shell_eligible(3, probe_nbf, target, probe_ft, probe_s2b)) {
    return false;
  }

  struct RemoteParentItem {
    grid *child = nullptr;
    grid *parent = nullptr;
    int peer_proc = 0;
    int nbf = 0;
    int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempStartIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempEndIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempDim[MAX_DIMENSION] = {1, 1, 1};
    int ParentDim[MAX_DIMENSION] = {1, 1, 1};
    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int Offset[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempSize = 1;
    Real coef1 = Real(0.0);
    Real coef2 = Real(1.0);
    bool same_time = true;
    std::size_t buf_offset = 0;
    std::size_t total_elems = 0;
  };

  auto compute_item_geom = [&](grid *child, grid *parent, int peer_proc,
                               RemoteParentItem &item) -> bool {
    const int nbf = child->GetBoundaryTargetNumFields(target);
    if (child->ReturnNumberOfBaryonFields() <= 0 || nbf <= 0) {
      return false;
    }
    item.child = child;
    item.parent = parent;
    item.peer_proc = peer_proc;
    item.nbf = nbf;
    parent->ComputeRefinementFactors(child, item.Refinement);
    item.same_time = (child->ReturnTime() == parent->ReturnTime());
    if (!item.same_time) {
      if (parent->ReturnTime() <= parent->ReturnOldTime()) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      item.coef1 = enzo::max(
          (parent->ReturnTime() - child->ReturnTime()) /
              (parent->ReturnTime() - parent->ReturnOldTime()),
          Real(0.0));
      item.coef2 = Real(1.0) - item.coef1;
    } else {
      item.coef1 = Real(0.0);
      item.coef2 = Real(1.0);
    }

    int ptsz = 1;
    for (int dim = 0; dim < 3; ++dim) {
      int sidx = enzo::nint((child->GetCellLeftEdge(dim, 0) - parent->GetCellLeftEdge(dim, 0)) /
                            child->GetCellWidth(dim, 0));
      int eidx = enzo::nint((child->GetCellLeftEdge(dim, child->GetGridDimension(dim) - 1) +
                             child->GetCellWidth(dim, child->GetGridDimension(dim) - 1) -
                             parent->GetCellLeftEdge(dim, 0)) /
                            child->GetCellWidth(dim, 0)) -
                 1;
      const int rf = item.Refinement[dim];
      item.Offset[dim] = sidx - (sidx / rf) * rf;
      sidx = (sidx / rf) * rf;
      eidx = (eidx / rf + 1) * rf - 1;
      const int n_coarse = (eidx - sidx + 1) / rf;
      item.ParentStartIndex[dim] = sidx / rf - 1;
      item.ParentTempDim[dim] = n_coarse + 2;
      item.ParentDim[dim] = parent->GetGridDimension(dim);
      item.ParentTempStartIndex[dim] = rf;
      item.ParentTempEndIndex[dim] = rf * (n_coarse + 1) - 1;
      if (item.ParentStartIndex[dim] < 0 ||
          item.ParentStartIndex[dim] + item.ParentTempDim[dim] > parent->GetGridDimension(dim)) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, item.ParentStartIndex[dim], item.ParentTempDim[dim],
            parent->GetGridDimension(dim));
      }
      ptsz *= item.ParentTempDim[dim];
    }
    item.ParentTempSize = ptsz;
    item.total_elems = static_cast<std::size_t>(nbf) * static_cast<std::size_t>(ptsz);
    return item.total_elems > 0;
  };

  std::vector<RemoteParentItem> local_items;
  local_items.reserve(static_cast<std::size_t>(NumberOfGrids));

  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<std::vector<RemoteParentItem>> send_by_peer(static_cast<std::size_t>(nranks));
  std::vector<std::vector<RemoteParentItem>> recv_by_peer(static_cast<std::size_t>(nranks));
  std::vector<int> send_peers;
  std::vector<int> recv_peers;

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *child = Grids[g1]->GridData;
    grid *parent = Grids[g1]->ParentGrid->GridData;
    const int child_proc = child->ReturnProcessorNumber();
    const int parent_proc = parent->ReturnProcessorNumber();
    if (child_proc == MyProcessorNumber && parent_proc == MyProcessorNumber) {
      RemoteParentItem item{};
      if (compute_item_geom(child, parent, MyProcessorNumber, item)) {
        local_items.push_back(item);
      }
    } else if (parent_proc == MyProcessorNumber && child_proc != MyProcessorNumber) {
      RemoteParentItem item{};
      if (compute_item_geom(child, parent, child_proc, item)) {
        auto &vec = send_by_peer[static_cast<std::size_t>(child_proc)];
        if (vec.empty()) {
          send_peers.push_back(child_proc);
        }
        vec.push_back(item);
      }
    } else if (child_proc == MyProcessorNumber && parent_proc != MyProcessorNumber) {
      RemoteParentItem item{};
      if (compute_item_geom(child, parent, parent_proc, item)) {
        auto &vec = recv_by_peer[static_cast<std::size_t>(parent_proc)];
        if (vec.empty()) {
          recv_peers.push_back(parent_proc);
        }
        vec.push_back(item);
      }
    }
  }

  const int sbc_max_t = static_cast<int>(enzo_omp::max_threads());

#ifdef USE_MPI
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };
  std::vector<PeerSpan> send_spans;
  std::vector<RemoteParentItem> flat_sends;
  std::size_t total_send_elems = 0;
  send_spans.reserve(send_peers.size());
  for (int p : send_peers) {
    const std::size_t p_off = total_send_elems;
    for (RemoteParentItem &it : send_by_peer[static_cast<std::size_t>(p)]) {
      it.buf_offset = total_send_elems;
      total_send_elems += it.total_elems;
      flat_sends.push_back(it);
    }
    send_spans.push_back({p, p_off, total_send_elems - p_off});
  }

  std::vector<PeerSpan> recv_spans;
  std::vector<RemoteParentItem> flat_recvs;
  std::size_t total_recv_elems = 0;
  recv_spans.reserve(recv_peers.size());
  for (int p : recv_peers) {
    const std::size_t p_off = total_recv_elems;
    for (RemoteParentItem &it : recv_by_peer[static_cast<std::size_t>(p)]) {
      it.buf_offset = total_recv_elems;
      total_recv_elems += it.total_elems;
      flat_recvs.push_back(it);
    }
    recv_spans.push_back({p, p_off, total_recv_elems - p_off});
  }

  static std::vector<Real> s_parent_send_buf;
  static std::vector<Real> s_parent_recv_buf;
  if (s_parent_send_buf.size() < total_send_elems) {
    s_parent_send_buf.resize(total_send_elems);
  }
  if (s_parent_recv_buf.size() < total_recv_elems) {
    s_parent_recv_buf.resize(total_recv_elems);
  }

  std::vector<MPI_Request> reqs;
  reqs.reserve(send_spans.size() + recv_spans.size());
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  constexpr int kTag = MPI_SENDREGION_TAG;

  // 1) Post all MPI_Irecv BEFORE packing sends so incoming rendezvous matches immediately.
  for (const PeerSpan &rs : recv_spans) {
    std::size_t rem = rs.count;
    std::size_t off = rs.offset;
    while (rem > 0) {
      const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
      MPI_Request req = MPI_REQUEST_NULL;
      MPI_Irecv(s_parent_recv_buf.data() + off, enzo::mpi_count(chunk), mpi_real, rs.peer, kTag,
                MPI_COMM_WORLD, &req);
      reqs.push_back(req);
      off += chunk;
      rem -= chunk;
    }
  }

  // 2) Parallel OpenMP pack (with field-chunk splitting on small levels) + MPI_Isend.
  const int n_sends = static_cast<int>(flat_sends.size());
  if (n_sends > 0) {
    struct SendSlice {
      int idx;
      int f0;
      int f1;
    };
    const bool split_s = (sbc_max_t > 1 && n_sends < 2 * sbc_max_t);
    std::vector<SendSlice> sslices;
    sslices.reserve(static_cast<std::size_t>(n_sends) * (split_s ? 6 : 1));
    for (int idx = 0; idx < n_sends; ++idx) {
      const RemoteParentItem &it = flat_sends[static_cast<std::size_t>(idx)];
      if (split_s && it.nbf > 2 && it.ParentTempSize >= 512) {
        const int chunk = enzo::max(1, (it.nbf + sbc_max_t - 1) / sbc_max_t);
        for (int fs = 0; fs < it.nbf; fs += chunk) {
          sslices.push_back({idx, fs, enzo::min(fs + chunk, it.nbf)});
        }
      } else {
        sslices.push_back({idx, 0, it.nbf});
      }
    }
    const int nss = static_cast<int>(sslices.size());
    const SendSlice *sslices_ptr = sslices.data();
    const RemoteParentItem *sends_ptr = flat_sends.data();
    Real *const send_base = s_parent_send_buf.data();
#ifdef _OPENMP
#pragma omp parallel for if (nss > 1) schedule(dynamic, 1)
#endif
    for (int si = 0; si < nss; ++si) {
      const SendSlice sl = sslices_ptr[si];
      const RemoteParentItem &it = sends_ptr[sl.idx];
      grid *parent = it.parent;
      const int ptd0 = it.ParentTempDim[0];
      const int ptd1 = it.ParentTempDim[1];
      const int ptd2 = it.ParentTempDim[2];
      const std::size_t pd0_s = static_cast<std::size_t>(it.ParentDim[0]);
      const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(it.ParentDim[1]);
      const int ps0 = it.ParentStartIndex[0];
      const int ps1 = it.ParentStartIndex[1];
      const int ps2 = it.ParentStartIndex[2];
      const std::size_t ptsz_s = static_cast<std::size_t>(it.ParentTempSize);
      const std::size_t ptd0_s = static_cast<std::size_t>(ptd0);
      const Real c1 = it.coef1;
      const Real c2 = it.coef2;
      Real *dst_base = send_base + it.buf_offset;

      for (int f = sl.f0; f < sl.f1; ++f) {
        Real *dst_f = dst_base + static_cast<std::size_t>(f) * ptsz_s;
        const Real *pnew = parent->GetBoundaryTargetFieldHost(target, f);
        const Real *pold = it.same_time ? pnew : parent->GetBoundaryTargetOldFieldHost(target, f);
        if (accel_mode && pold == nullptr) {
          pold = pnew;
        }
        if (pnew == nullptr || pold == nullptr) {
          std::fill_n(dst_f, ptsz_s, Real(0.0));
          continue;
        }
        std::size_t out_off = 0;
        if (pold == pnew) {
          for (int k = 0; k < ptd2; ++k) {
            const std::size_t kbase = static_cast<std::size_t>(ps2 + k) * pplane_s;
            for (int j = 0; j < ptd1; ++j) {
              const std::size_t row = kbase + static_cast<std::size_t>(ps1 + j) * pd0_s +
                                      static_cast<std::size_t>(ps0);
              std::memcpy(dst_f + out_off, pnew + row, ptd0_s * sizeof(Real));
              out_off += ptd0_s;
            }
          }
        } else {
          for (int k = 0; k < ptd2; ++k) {
            const std::size_t kbase = static_cast<std::size_t>(ps2 + k) * pplane_s;
            for (int j = 0; j < ptd1; ++j) {
              const std::size_t row = kbase + static_cast<std::size_t>(ps1 + j) * pd0_s +
                                      static_cast<std::size_t>(ps0);
              const Real *__restrict__ r_old = pold + row;
              const Real *__restrict__ r_new = pnew + row;
              Real *__restrict__ r_dst = dst_f + out_off;
#ifdef _OPENMP
#pragma omp simd
#endif
              for (int i = 0; i < ptd0; ++i) {
                r_dst[i] = c1 * r_old[i] + c2 * r_new[i];
              }
              out_off += ptd0_s;
            }
          }
        }
      }
    }
  }

  for (const PeerSpan &ss : send_spans) {
    std::size_t rem = ss.count;
    std::size_t off = ss.offset;
    while (rem > 0) {
      const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
      MPI_Request req = MPI_REQUEST_NULL;
      MPI_Isend(s_parent_send_buf.data() + off, enzo::mpi_count(chunk), mpi_real, ss.peer, kTag,
                MPI_COMM_WORLD, &req);
      reqs.push_back(req);
      off += chunk;
      rem -= chunk;
    }
  }
#endif  // USE_MPI

  // Shared helper to run shell-only prolongation on a vector of items with full 8-thread
  // field-chunk saturation when `n_items < 2 * sbc_max_t`.
  auto run_prolong_items = [&](const std::vector<RemoteParentItem> &items, const Real *recv_base,
                               bool is_remote) {
    const int n_it = static_cast<int>(items.size());
    if (n_it <= 0) {
      return;
    }
    if (accel_mode) {
      for (int idx = 0; idx < n_it; ++idx) {
        grid *child = items[static_cast<std::size_t>(idx)].child;
        if (child->GetAccelerationFieldHost(0) == nullptr) {
          child->AllocateAccelSlab(child->GetGridSize(), true);
        }
      }
    }
    struct ProlongTask {
      int idx;
      int f0;
      int f1;
      bool full_grid;
      std::size_t work;
    };
    const bool split_f = (sbc_max_t > 1 && n_it < 2 * sbc_max_t);
    std::vector<ProlongTask> ptasks;
    ptasks.reserve(static_cast<std::size_t>(n_it) * (split_f ? 6 : 1));
    bool any_split = false;
    for (int idx = 0; idx < n_it; ++idx) {
      const RemoteParentItem &it = items[static_cast<std::size_t>(idx)];
      if (split_f && it.nbf > 2 && it.ParentTempSize >= 512) {
        any_split = true;
        const int target_chunks = enzo::max(2, (2 * sbc_max_t + n_it - 1) / n_it);
        const int chunk = enzo::max(1, (it.nbf + target_chunks - 1) / target_chunks);
        for (int fs = 0; fs < it.nbf; fs += chunk) {
          const int fe = enzo::min(fs + chunk, it.nbf);
          ptasks.push_back({idx, fs, fe, false,
                            static_cast<std::size_t>(it.ParentTempSize) *
                                static_cast<std::size_t>(fe - fs)});
        }
      } else {
        ptasks.push_back({idx, 0, it.nbf, true, it.total_elems});
      }
    }
    if (ptasks.size() > 1) {
      std::sort(ptasks.begin(), ptasks.end(),
                [](const ProlongTask &a, const ProlongTask &b) { return a.work > b.work; });
    }
    const int npt = static_cast<int>(ptasks.size());
    const ProlongTask *ptasks_ptr = ptasks.data();
    const RemoteParentItem *items_ptr = items.data();
    const int zero_ps[MAX_DIMENSION] = {0, 0, 0};

    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (npt > 1) schedule(dynamic, 1)
#endif
    for (int ti = 0; ti < npt; ++ti) {
      const ProlongTask pt = ptasks_ptr[ti];
      const RemoteParentItem &it = items_ptr[pt.idx];
      exc_guard.run([&]() -> int {
        int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        int s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        for (int f = pt.f0; f < pt.f1; ++f) {
          ft[f] = it.child->GetBoundaryTargetFieldType(target, f);
          if (InterpolationMethod == SecondOrderB) {
            s2b[f] = 2;
          } else if (HydroMethod == Zeus_Hydro) {
            s2b[f] = zeus_stagger_shift_flag(static_cast<field_type>(ft[f]));
          }
        }
        const int ret = run_interp_boundary_host_shell_only(
            it.child, it.parent, is_remote ? (recv_base + it.buf_offset) : nullptr,
            /*recv_is_preblended=*/is_remote, target, is_remote ? zero_ps : it.ParentStartIndex,
            it.ParentTempStartIndex, it.ParentTempEndIndex,
            is_remote ? it.ParentTempDim : it.ParentDim, it.Refinement, it.Offset,
            it.ParentTempSize, it.nbf, ft, s2b, is_remote ? Real(0.0) : it.coef1,
            is_remote ? Real(1.0) : it.coef2, is_remote ? true : it.same_time, /*inner_nt=*/1,
            pt.f0, pt.f1, /*do_restore_energy=*/pt.full_grid);
        if (ret == FAIL) {
          return FAIL;
        }
        return SUCCESS;
      });
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      ENZO_FAIL("Error in parallel InterpolateBoundaryFromParent (host batch).");
    }

    if (any_split && !accel_mode && DualEnergyFormalism) {
      enzo_omp::ParallelExceptionGuard de_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_it > 1) schedule(dynamic, 1)
#endif
      for (int idx = 0; idx < n_it; ++idx) {
        de_exc.run([&]() -> int {
          return items_ptr[idx].child->RestoreEnergyConsistency(ONLY_BOUNDARY);
        });
      }
      if (de_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in grid->RestoreEnergyConsistency (host batch).");
      }
    }
#ifdef TRANSFER
    if (!accel_mode) {
      for (int idx = 0; idx < n_it; ++idx) {
        grid *child = items_ptr[idx].child;
        if (is_remote) {
          child->MarkRTFieldsDirty();
          child->MarkKdissH2IDirty();
        } else {
          grid *parent = items_ptr[idx].parent;
          if (parent->ReturnRTFieldsDirty() || parent->RadiationPresent()) {
            child->MarkRTFieldsDirty();
          }
          if (parent->ReturnKdissH2IDirty()) {
            child->MarkKdissH2IDirty();
          }
        }
      }
    }
#endif
  };

  // 3) Overlap rank-local shell-only prolongation while MPI is in flight.
  run_prolong_items(local_items, nullptr, /*is_remote=*/false);

#ifdef USE_MPI
  // 4) Wait for all parent slices and prolong remote children with full 8-thread saturation.
  if (!reqs.empty()) {
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
  }
  run_prolong_items(flat_recvs, s_parent_recv_buf.data(), /*is_remote=*/true);
#endif  // USE_MPI

  return true;
#endif
}

bool ExchangeAndInterpolateParentBoundariesDevice([[maybe_unused]] HierarchyEntry *Grids[],
                                                  [[maybe_unused]] int NumberOfGrids,
                                                  [[maybe_unused]] int level,
                                                  [[maybe_unused]] BoundaryFieldTarget target) {
#if defined(BITWISE_IDENTICALITY) || defined(FORCE_MSG_PROGRESS)
  return false;
#else
  if (NumberOfGrids <= 0 || NumberOfProcessors <= 1 || !enzo::target::gpu_active()) {
    return false;
  }
  const bool accel_mode = is_accel_target(target);
  if (!accel_mode && enzo::hydro::is_mhd_ct(HydroMethod)) {
    return false;
  }

  grid *probe_g = nullptr;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] != nullptr && Grids[g1]->GridData != nullptr &&
        Grids[g1]->ParentGrid != nullptr && Grids[g1]->ParentGrid->GridData != nullptr) {
      probe_g = Grids[g1]->GridData;
      break;
    }
  }
  if (probe_g == nullptr || probe_g->GetGridRank() != 3) {
    return false;
  }
  const int probe_nbf = probe_g->GetBoundaryTargetNumFields(target);
  if (probe_g->ReturnNumberOfBaryonFields() <= 0 || probe_nbf <= 0) {
    return false;
  }
  int probe_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int probe_s2b[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < probe_nbf; ++f) {
    probe_ft[f] = probe_g->GetBoundaryTargetFieldType(target, f);
    if (InterpolationMethod == SecondOrderB) {
      probe_s2b[f] = 2;
    } else if (HydroMethod == Zeus_Hydro) {
      probe_s2b[f] = zeus_stagger_shift_flag(static_cast<field_type>(probe_ft[f]));
    }
  }
  if (!check_subgrid_gpu_eligible(3, probe_nbf, target, probe_ft, probe_s2b)) {
    return false;
  }

  struct RemoteParentDevItem {
    grid *child = nullptr;
    grid *parent = nullptr;
    int nbf = 0;
    int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempStartIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempEndIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempDim[MAX_DIMENSION] = {1, 1, 1};
    int ParentDim[MAX_DIMENSION] = {1, 1, 1};
    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int Offset[MAX_DIMENSION] = {0, 0, 0};
    int ParentTempSize = 1;
    int WorkSize = 1;
    Real coef1 = Real(0.0);
    Real coef2 = Real(1.0);
    bool same_time = true;
    std::size_t buf_offset = 0;
    std::size_t total_elems = 0;
  };

  auto compute_item_geom = [&](grid *child, grid *parent, RemoteParentDevItem &item) -> bool {
    const int nbf = child->GetBoundaryTargetNumFields(target);
    if (child->ReturnNumberOfBaryonFields() <= 0 || nbf <= 0) {
      return false;
    }
    item.child = child;
    item.parent = parent;
    item.nbf = nbf;
    parent->ComputeRefinementFactors(child, item.Refinement);
    item.same_time = (child->ReturnTime() == parent->ReturnTime());
    if (!item.same_time) {
      if (parent->ReturnTime() <= parent->ReturnOldTime()) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      item.coef1 = enzo::max(
          (parent->ReturnTime() - child->ReturnTime()) /
              (parent->ReturnTime() - parent->ReturnOldTime()),
          Real(0.0));
      item.coef2 = Real(1.0) - item.coef1;
    } else {
      item.coef1 = Real(0.0);
      item.coef2 = Real(1.0);
    }

    int ptsz = 1;
    int wsz = 1;
    for (int dim = 0; dim < 3; ++dim) {
      int sidx = enzo::nint((child->GetCellLeftEdge(dim, 0) - parent->GetCellLeftEdge(dim, 0)) /
                            child->GetCellWidth(dim, 0));
      int eidx = enzo::nint((child->GetCellLeftEdge(dim, child->GetGridDimension(dim) - 1) +
                             child->GetCellWidth(dim, child->GetGridDimension(dim) - 1) -
                             parent->GetCellLeftEdge(dim, 0)) /
                            child->GetCellWidth(dim, 0)) -
                 1;
      const int rf = item.Refinement[dim];
      item.Offset[dim] = sidx - (sidx / rf) * rf;
      sidx = (sidx / rf) * rf;
      eidx = (eidx / rf + 1) * rf - 1;
      const int n_coarse = (eidx - sidx + 1) / rf;
      item.ParentStartIndex[dim] = sidx / rf - 1;
      item.ParentTempDim[dim] = n_coarse + 2;
      item.ParentDim[dim] = parent->GetGridDimension(dim);
      item.ParentTempStartIndex[dim] = rf;
      item.ParentTempEndIndex[dim] = rf * (n_coarse + 1) - 1;
      if (item.ParentStartIndex[dim] < 0 ||
          item.ParentStartIndex[dim] + item.ParentTempDim[dim] > parent->GetGridDimension(dim)) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, item.ParentStartIndex[dim], item.ParentTempDim[dim],
            parent->GetGridDimension(dim));
      }
      ptsz *= item.ParentTempDim[dim];
      wsz *= (n_coarse + 1);
    }
    item.ParentTempSize = ptsz;
    item.WorkSize = wsz;
    item.total_elems = static_cast<std::size_t>(nbf) * static_cast<std::size_t>(ptsz);
    return item.total_elems > 0;
  };

  static thread_local std::vector<int> local_grids;
  local_grids.clear();
  local_grids.reserve(static_cast<std::size_t>(NumberOfGrids));

  const int nranks = std::max(1, NumberOfProcessors);
  static thread_local std::vector<std::vector<RemoteParentDevItem>> send_by_peer;
  static thread_local std::vector<std::vector<RemoteParentDevItem>> recv_by_peer;
  static thread_local std::vector<int> send_peers;
  static thread_local std::vector<int> recv_peers;
  if (static_cast<int>(send_by_peer.size()) < nranks) {
    send_by_peer.resize(static_cast<std::size_t>(nranks));
    recv_by_peer.resize(static_cast<std::size_t>(nranks));
  }
  send_peers.clear();
  recv_peers.clear();

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *child = Grids[g1]->GridData;
    grid *parent = Grids[g1]->ParentGrid->GridData;
    const int child_proc = child->ReturnProcessorNumber();
    const int parent_proc = parent->ReturnProcessorNumber();
    if (child_proc == MyProcessorNumber && parent_proc == MyProcessorNumber) {
      local_grids.push_back(g1);
    } else if (parent_proc == MyProcessorNumber && child_proc != MyProcessorNumber) {
      RemoteParentDevItem item{};
      if (compute_item_geom(child, parent, item)) {
        auto &vec = send_by_peer[static_cast<std::size_t>(child_proc)];
        if (vec.empty()) {
          send_peers.push_back(child_proc);
        }
        vec.push_back(item);
      }
    } else if (child_proc == MyProcessorNumber && parent_proc != MyProcessorNumber) {
      RemoteParentDevItem item{};
      if (compute_item_geom(child, parent, item)) {
        auto &vec = recv_by_peer[static_cast<std::size_t>(parent_proc)];
        if (vec.empty()) {
          recv_peers.push_back(parent_proc);
        }
        vec.push_back(item);
      }
    }
  }

  if (send_peers.empty() && recv_peers.empty()) {
    if (!local_grids.empty()) {
      if (grid::InterpolateBoundaryFromParentBatch(Grids, local_grids.data(),
                                                   static_cast<int>(local_grids.size()),
                                                   target) == FAIL) {
        ENZO_FAIL("Error in grid::InterpolateBoundaryFromParentBatch.");
      }
    }
    return true;
  }

#ifdef USE_MPI
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };

  std::vector<PeerSpan> send_spans;
  std::vector<RemoteParentDevItem> flat_sends;
  std::size_t total_send_elems = 0;
  send_spans.reserve(send_peers.size());
  for (int p : send_peers) {
    const std::size_t p_off = total_send_elems;
    auto &vec = send_by_peer[static_cast<std::size_t>(p)];
    for (RemoteParentDevItem &it : vec) {
      it.buf_offset = total_send_elems;
      total_send_elems += it.total_elems;
      flat_sends.push_back(it);
    }
    vec.clear();
    send_spans.push_back({p, p_off, total_send_elems - p_off});
  }

  std::vector<PeerSpan> recv_spans;
  std::vector<RemoteParentDevItem> flat_recvs;
  std::size_t total_recv_elems = 0;
  recv_spans.reserve(recv_peers.size());
  for (int p : recv_peers) {
    const std::size_t p_off = total_recv_elems;
    auto &vec = recv_by_peer[static_cast<std::size_t>(p)];
    for (RemoteParentDevItem &it : vec) {
      it.buf_offset = total_recv_elems;
      total_recv_elems += it.total_elems;
      flat_recvs.push_back(it);
    }
    vec.clear();
    recv_spans.push_back({p, p_off, total_recv_elems - p_off});
  }

  const enzo::target::FieldGroupIndex xfer_grp =
      accel_mode ? enzo::target::FieldGroupIndex::kAccel : enzo::target::FieldGroupIndex::kBaryons;
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send_elems, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv_elems, /*on_dev=*/true);

  std::vector<MPI_Request> reqs;
  reqs.reserve(send_spans.size() + recv_spans.size());
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  constexpr int kTag = MPI_SENDREGION_TAG;

  // 1) Post all MPI_Irecv immediately.
  for (const PeerSpan &rs : recv_spans) {
    std::size_t rem = rs.count;
    std::size_t off = rs.offset;
    while (rem > 0) {
      const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
      MPI_Request req = MPI_REQUEST_NULL;
      MPI_Irecv(recv_slab.mpi_ptr() + off, enzo::mpi_count(chunk), mpi_real, rs.peer, kTag,
                MPI_COMM_WORLD, &req);
      reqs.push_back(req);
      off += chunk;
      rem -= chunk;
    }
  }

  // 2) GPU-pack all cross-rank parent boxes (time-blended on GPU), 1 D2H, then MPI_Isend.
  if (!flat_sends.empty()) {
    std::vector<ParentPackDesc> h_descs;
    h_descs.reserve(flat_sends.size());
    grid *prev_parent = nullptr;
    std::uint32_t prev_pmask = 0;

    for (const RemoteParentDevItem &it : flat_sends) {
      grid *parent = it.parent;
      const Real *d_pnew = nullptr;
      const Real *d_pold = nullptr;
      int pnew_stride = 0;
      int pold_stride = 0;
      Real c1 = it.coef1;
      Real c2 = it.coef2;

      if (accel_mode) {
        const bool has_old_acc = (parent->GetOldAccelerationFieldHost(0) != nullptr);
        const std::uint32_t pmask = (it.same_time || !has_old_acc)
                                        ? enzo::target::kAccel
                                        : (enzo::target::kAccel | enzo::target::kOldAccel);
        if (parent != prev_parent || pmask != prev_pmask) {
          parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
          prev_parent = parent;
          prev_pmask = pmask;
        }
        d_pnew = parent->GetDeviceAccelSlab();
        pnew_stride = parent->GetAccelFieldStride();
        d_pold = (it.same_time || !has_old_acc) ? d_pnew : parent->GetDeviceOldAccelSlab();
        pold_stride =
            (it.same_time || !has_old_acc) ? pnew_stride : parent->GetOldAccelFieldStride();
      } else {
        const std::uint32_t pmask =
            it.same_time ? enzo::target::kBaryons
                         : (enzo::target::kBaryons | enzo::target::kOldBaryons);
        if (parent != prev_parent || pmask != prev_pmask) {
          parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
          prev_parent = parent;
          prev_pmask = pmask;
        }
        d_pnew = parent->GetDeviceBaryonSlab();
        pnew_stride = parent->GetBaryonFieldStride();
        d_pold = it.same_time ? d_pnew : parent->GetDeviceOldBaryonSlab();
        pold_stride = it.same_time ? pnew_stride : parent->GetOldBaryonFieldStride();
      }
      if (d_pold == nullptr || d_pold == d_pnew) {
        d_pold = d_pnew;
        pold_stride = pnew_stride;
        c1 = Real(0.0);
        c2 = Real(1.0);
      }

      ParentPackDesc pd{};
      pd.d_pnew = d_pnew;
      pd.d_pold = d_pold;
      pd.pnew_stride = pnew_stride;
      pd.pold_stride = pold_stride;
      pd.pd0 = it.ParentDim[0];
      pd.pd1 = it.ParentDim[1];
      pd.ps0 = it.ParentStartIndex[0];
      pd.ps1 = it.ParentStartIndex[1];
      pd.ps2 = it.ParentStartIndex[2];
      pd.ptd0 = it.ParentTempDim[0];
      pd.ptd1 = it.ParentTempDim[1];
      pd.ptd2 = it.ParentTempDim[2];
      pd.ptplane = it.ParentTempDim[0] * it.ParentTempDim[1];
      pd.ptsz = it.ParentTempSize;
      pd.nbf = it.nbf;
      pd.coef1 = c1;
      pd.coef2 = c2;
      pd.buf_offset = it.buf_offset;
      h_descs.push_back(pd);
    }

    const std::size_t n_descs = h_descs.size();
    const auto h_toffs = enzo::batch::build_tile_offsets(
        n_descs,
        [&](std::size_t idx) {
          return static_cast<std::int64_t>(h_descs[idx].nbf) *
                 static_cast<std::int64_t>(h_descs[idx].ptsz);
        },
        256);

    if (h_toffs.back() > 0) {
      enzo::staging::StagingPack pack;
      const auto s_descs = pack.reserve<ParentPackDesc>(h_descs);
      const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
      pack.allocate();
      pack.copy_in(s_descs, h_descs);
      pack.copy_in(s_toffs, h_toffs);
      pack.upload(level, enzo::target::FieldGroupIndex::kCount);

      const ParentPackDesc *d_descs = pack.device_ptr(s_descs);
      const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
      Real *d_send = send_slab.device_ptr();

      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, n_descs, h_toffs.back(), [=](std::int32_t item_idx, std::int32_t lin) {
            const ParentPackDesc pd = d_descs[item_idx];
            const int ptsz = pd.ptsz;
            if (lin >= pd.nbf * ptsz) {
              return;
            }
            const int f = lin / ptsz;
            const int cell = lin - f * ptsz;
            const int k = cell / pd.ptplane;
            const int rem = cell - k * pd.ptplane;
            const int j = rem / pd.ptd0;
            const int i = rem - j * pd.ptd0;
            Real val = Real(0.0);
            if (pd.d_pnew != nullptr) {
              const std::size_t p_idx = enzo::geo::grid_offset_3d(
                  pd.ps0 + i, pd.ps1 + j, pd.ps2 + k, pd.pd0, pd.pd1);
              const Real vnew =
                  pd.d_pnew[static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.pnew_stride) +
                            p_idx];
              if (pd.coef1 == Real(0.0)) {
                val = vnew;
              } else {
                const Real vold =
                    pd.d_pold[static_cast<std::size_t>(f) *
                                  static_cast<std::size_t>(pd.pold_stride) +
                              p_idx];
                val = pd.coef1 * vold + pd.coef2 * vnew;
              }
            }
            d_send[pd.buf_offset + static_cast<std::size_t>(lin)] = val;
          });
    }

    send_slab.sync_d2h(level, xfer_grp);

    for (const PeerSpan &ss : send_spans) {
      std::size_t rem = ss.count;
      std::size_t off = ss.offset;
      while (rem > 0) {
        const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Isend(send_slab.mpi_ptr() + off, enzo::mpi_count(chunk), mpi_real, ss.peer, kTag,
                  MPI_COMM_WORLD, &req);
        reqs.push_back(req);
        off += chunk;
        rem -= chunk;
      }
    }
  }

  // 3) Overlap rank-local GPU prolongation while MPI sends/recvs are in flight.
  if (!local_grids.empty()) {
    if (grid::InterpolateBoundaryFromParentBatch(Grids, local_grids.data(),
                                                 static_cast<int>(local_grids.size()),
                                                 target) == FAIL) {
      ENZO_FAIL("Error in grid::InterpolateBoundaryFromParentBatch (local overlap).");
    }
  }

  // 4) Wait for incoming parent boxes, single H2D, then batched GPU prolongation.
  if (!reqs.empty()) {
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
  }

  if (!flat_recvs.empty()) {
    recv_slab.sync_h2d(level, xfer_grp);

    std::vector<InterpPrepInput> remote_preps;
    remote_preps.reserve(flat_recvs.size());
    int cached_dens_f = -1;
    Real *d_recv_base = recv_slab.device_ptr();

    for (const RemoteParentDevItem &it : flat_recvs) {
      grid *child = it.child;
      InterpPrepInput prep{};
      prep.child = child;
      prep.parent = it.parent;
      prep.direct_recv_buf = nullptr;
      prep.direct_recv_device_buf = d_recv_base + it.buf_offset;
      prep.preblended_recv = true;
      prep.target = target;
      prep.nbf = it.nbf;
      prep.ParentTempSize = it.ParentTempSize;
      prep.WorkSize = it.WorkSize;
      prep.coef1 = Real(0.0);
      prep.coef2 = Real(1.0);
      for (int d = 0; d < 3; ++d) {
        prep.ParentStartIndex[d] = 0;
        prep.ParentTempStartIndex[d] = it.ParentTempStartIndex[d];
        prep.ParentTempEndIndex[d] = it.ParentTempEndIndex[d];
        prep.ParentTempDim[d] = it.ParentTempDim[d];
        prep.ParentDim[d] = it.ParentTempDim[d];
        prep.Refinement[d] = it.Refinement[d];
        prep.Offset[d] = it.Offset[d];
      }
      if (!accel_mode) {
        if (cached_dens_f >= 0 && cached_dens_f < child->ReturnNumberOfBaryonFields() &&
            child->GetBoundaryTargetFieldType(target, cached_dens_f) == Density) {
          prep.densfield = cached_dens_f;
        } else {
          int df = -1;
          for (int f = 0; f < it.nbf; ++f) {
            if (child->GetBoundaryTargetFieldType(target, f) == Density) {
              df = f;
              break;
            }
          }
          if (df < 0) {
            ENZO_FAIL("No density field in ExchangeAndInterpolateParentBoundariesDevice!\n");
          }
          prep.densfield = df;
          cached_dens_f = df;
        }
      }
      for (int f = 0; f < it.nbf; ++f) {
        prep.FieldTypes[f] = child->GetBoundaryTargetFieldType(target, f);
        if (InterpolationMethod == SecondOrderB) {
          prep.SecondOrderBFlag[f] = 2;
        } else if (HydroMethod == Zeus_Hydro) {
          prep.SecondOrderBFlag[f] =
              zeus_stagger_shift_flag(static_cast<field_type>(prep.FieldTypes[f]));
        }
        prep.has_new[f] = 1;
        prep.has_old[f] = 1;
      }
      remote_preps.push_back(prep);
    }

    if (run_interp_boundary_batch_gpu(remote_preps.data(),
                                      static_cast<int>(remote_preps.size())) == FAIL) {
      ENZO_FAIL("Error in run_interp_boundary_batch_gpu (remote parent batch).");
    }
  }
#endif  // USE_MPI

  return true;
#endif
}

}  // namespace enzo::amr
