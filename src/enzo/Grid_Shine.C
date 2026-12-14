#define DEBUG 0
#define MYPROC MyProcessorNumber == ProcessorNumber
/***********************************************************************
/
/  GRID CLASS (CREATES PHOTON PACKAGES AT RADIATION SOURCE POSITION)
/
/  written by: Tom Abel
/  date:       August, 2003
/  modified1:  December, 2026 (Direct PhotonPackageSoA emission + HealpixRayTable)
/
/  PURPOSE:  Creates PhotonPackages in SoA layout for a radiation source.
/
/  INPUTS:
/    RadiationSource - type RadiationSourceEntry defining source
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "phys_constants.h"

#define MAX_HEALPIX_LEVEL 29

RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
FLOAT FindCrossSection(Eint type, Real energy);

Eint grid::Shine(RadiationSourceEntry *RadiationSource) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  const Real EnergyThresholds[] = {13.6, 24.6, 54.4, 100.0};

  RadiationSourceEntry *RS = RadiationSource;
  const std::int32_t min_level = static_cast<std::int32_t>(RadiativeTransferInitialHEALPixLevel);
  const std::int64_t BasePackages = 12LL * (1LL << (2 * min_level));

  FLOAT min_beam_zvec = 0.0;
  if (RS->Type == Beamed)
    min_beam_zvec = std::cos(pi * RadiativeTransferSourceBeamAngle / 180.0);

  const Eint stype = RS->EnergyBins;

  if (MYPROC && DEBUG)
    enzo::print(stdout, "grid::Shine: Maximum Number of New Photon Packages {}\n",
                BasePackages * stype);

  FLOAT AllCellWidth[3];
  for (Eint dim = 0; dim < GridRank; dim++)
    AllCellWidth[dim] = (GridRightEdge[dim] - GridLeftEdge[dim]) /
                        FLOAT(GridEndIndex[dim] - GridStartIndex[dim] + 1);

  if (rand_init == 0) {
    srand(time(NULL));
    rand_init = 1;
  }

  double RampPercent = 1.0;
  if (RS->Type == Episodic) {
    const Real sigma_inv = 4.0;
    Real t = PhotonTime - RS->CreationTime + dtPhoton;
    Real frac = 2.0 * fabs(t - round(t / RS->RampTime) * RS->RampTime) / RS->RampTime;
    RampPercent = exp((frac - 1) * sigma_inv);
  } else if (PhotonTime < (RS->CreationTime + RS->RampTime)) {
    Real t = PhotonTime - RS->CreationTime + dtPhoton;
    Real frac = t / (RS->RampTime + dtPhoton);
    RampPercent = (exp(frac) - 1) / (M_E - 1);
    RampPercent = enzo::max(enzo::min(RampPercent, 1.0), 0.0);
  }

  enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
  ray_table.EnsureBuilt(RadiativeTransferRaysPerCell);

  struct EmitBin {
    Real photons_per_pkg;
    Real energy;
    double cross_section;
    std::int32_t type;
  };
  std::vector<EmitBin> active_bins;
  active_bins.reserve(static_cast<std::size_t>(stype));

  for (Eint ebin = 0; ebin < stype; ebin++) {
    if (RS->Energy[ebin] <= 0)
      continue;
    if (RS->Energy[ebin] <= 13.6 && RadiativeTransferOpticallyThinH2 == 1)
      continue;

    const Real photons_per_package =
        RampPercent * RS->Luminosity * RS->SED[ebin] * dtPhoton / Real(BasePackages);

    if (ebin == 0)
      EscapedPhotonCount[0] += photons_per_package * BasePackages;

    std::int32_t this_type = 0;
    if (RS->Energy[ebin] >= 0.01 && RS->Energy[ebin] < 11.2) {
      this_type = IR;
    } else if (RS->Energy[ebin] < 13.6) {
      this_type = LW;
    } else if (RS->Energy[ebin] < 100.0) {
      for (Eint tc = 0; tc < 3; tc++) {
        if (RS->Energy[ebin] >= EnergyThresholds[tc] &&
            RS->Energy[ebin] < EnergyThresholds[tc + 1]) {
          this_type = static_cast<std::int32_t>(tc);
          break;
        }
      }
    } else if (RS->Energy[ebin] >= 100.0) {
      this_type = XRAYS;
    } else {
      enzo::print(stderr, "Undefined energy bin found\n");
      return FAIL;
    }

    if (RadiativeTransferTraceSpectrum)
      this_type = TRACINGSPECTRUM;
    if (RadiativeTransferHydrogenOnly)
      this_type = 0;

    if (!std::isnan(photons_per_package) && photons_per_package > Real(0.0)) {
      const double xsec = (this_type < 4)
                              ? static_cast<double>(FindCrossSection(this_type, RS->Energy[ebin]))
                              : static_cast<double>(tiny_number);
      active_bins.push_back({photons_per_package, RS->Energy[ebin], xsec, this_type});
    }
  }

  if (active_bins.empty())
    return SUCCESS;

  const std::int32_t ss_id =
      (RS->SuperSource != NULL) ? static_cast<std::int32_t>(RS->SuperSource->LeafID) : -1;
  const FLOAT src_x = RS->Position[0];
  const FLOAT src_y = RS->Position[1];
  const FLOAT src_z = RS->Position[2];
  const FLOAT rad_scale_x = RadiativeTransferSourceRadius * AllCellWidth[0];
  const FLOAT rad_scale_y = RadiativeTransferSourceRadius * AllCellWidth[1];
  const FLOAT rad_scale_z = RadiativeTransferSourceRadius * AllCellWidth[2];
  const bool has_src_radius = (RadiativeTransferSourceRadius != Real(0.0));

  if (RS->Type != Beamed) {
    const std::size_t nbins = active_bins.size();
    const std::size_t total_new = nbins * static_cast<std::size_t>(BasePackages);
    const std::size_t base_off = PhotonPackages.size();
    PhotonPackages.resize_uninit(base_off + total_new);
    PhotonSoAView v = PhotonPackages.view();

    for (std::size_t bi = 0; bi < nbins; bi++) {
      const EmitBin &eb = active_bins[bi];
      const std::size_t bin_off = base_off + bi * static_cast<std::size_t>(BasePackages);
#ifdef _OPENMP
#pragma omp parallel for if (BasePackages >= 768) schedule(static)
#endif
      for (std::int64_t ray = 0; ray < BasePackages; ray++) {
        const std::size_t idx = bin_off + static_cast<std::size_t>(ray);
        FLOAT sx = src_x;
        FLOAT sy = src_y;
        FLOAT sz = src_z;
        Real sdiff = Real(0.0);
        if (has_src_radius) {
          enzo_rt::RayDirData rd;
          ray_table.GetRayDir(min_level, ray, rd);
          const FLOAT fx = rad_scale_x * rd.u[0];
          const FLOAT fy = rad_scale_y * rd.u[1];
          const FLOAT fz = rad_scale_z * rd.u[2];
          sx += fx;
          sy += fy;
          sz += fz;
          sdiff = static_cast<Real>(std::sqrt(fx * fx + fy * fy + fz * fz));
        }
        v.Photons[idx] = eb.photons_per_pkg;
        v.Radius[idx] = FLOAT(0.0);
        v.SourcePositionX[idx] = sx;
        v.SourcePositionY[idx] = sy;
        v.SourcePositionZ[idx] = sz;
        v.ipix[idx] = ray;
        v.level[idx] = min_level;
        v.Type[idx] = eb.type;
        v.Energy[idx] = eb.energy;
        v.CrossSection[idx] = eb.cross_section;
        v.ColumnDensity[idx] = Real(0.0);
        v.SourcePositionDiff[idx] = sdiff;
        v.EmissionTimeInterval[idx] = dtPhoton;
        v.EmissionTime[idx] = PhotonTime;
        v.CurrentTime[idx] = PhotonTime;
        v.SuperSourceID[idx] = ss_id;
        v.GridFlatID[idx] = -1;
      }
    }
  } else {
    // Beamed source: filter rays once and emit across active bins.
    std::vector<std::int64_t> beam_rays;
    beam_rays.reserve(static_cast<std::size_t>(BasePackages / 4 + 16));
    for (std::int64_t ray = 0; ray < BasePackages; ray++) {
      enzo_rt::RayDirData rd;
      ray_table.GetRayDir(min_level, ray, rd);
      const FLOAT dot_prod = RS->Orientation[0] * rd.dir_vec[0] +
                             RS->Orientation[1] * rd.dir_vec[1] +
                             RS->Orientation[2] * rd.dir_vec[2];
      if (std::fabs(dot_prod) >= min_beam_zvec)
        beam_rays.push_back(ray);
    }
    const std::size_t nbeam = beam_rays.size();
    const std::size_t nbins = active_bins.size();
    const std::size_t base_off = PhotonPackages.size();
    PhotonPackages.resize_uninit(base_off + nbins * nbeam);
    PhotonSoAView v = PhotonPackages.view();
    for (std::size_t bi = 0; bi < nbins; bi++) {
      const EmitBin &eb = active_bins[bi];
      const std::size_t bin_off = base_off + bi * nbeam;
      for (std::size_t ri = 0; ri < nbeam; ri++) {
        const std::int64_t ray = beam_rays[ri];
        const std::size_t idx = bin_off + ri;
        FLOAT sx = src_x;
        FLOAT sy = src_y;
        FLOAT sz = src_z;
        Real sdiff = Real(0.0);
        if (has_src_radius) {
          enzo_rt::RayDirData rd;
          ray_table.GetRayDir(min_level, ray, rd);
          const FLOAT fx = rad_scale_x * rd.u[0];
          const FLOAT fy = rad_scale_y * rd.u[1];
          const FLOAT fz = rad_scale_z * rd.u[2];
          sx += fx;
          sy += fy;
          sz += fz;
          sdiff = static_cast<Real>(std::sqrt(fx * fx + fy * fy + fz * fz));
        }
        v.Photons[idx] = eb.photons_per_pkg;
        v.Radius[idx] = FLOAT(0.0);
        v.SourcePositionX[idx] = sx;
        v.SourcePositionY[idx] = sy;
        v.SourcePositionZ[idx] = sz;
        v.ipix[idx] = ray;
        v.level[idx] = min_level;
        v.Type[idx] = eb.type;
        v.Energy[idx] = eb.energy;
        v.CrossSection[idx] = eb.cross_section;
        v.ColumnDensity[idx] = Real(0.0);
        v.SourcePositionDiff[idx] = sdiff;
        v.EmissionTimeInterval[idx] = dtPhoton;
        v.EmissionTime[idx] = PhotonTime;
        v.CurrentTime[idx] = PhotonTime;
        v.SuperSourceID[idx] = ss_id;
        v.GridFlatID[idx] = -1;
      }
    }
  }

  NumberOfPhotonPackages = static_cast<Eint>(PhotonPackages.size() + FinishedPhotonPackages.size());
  return SUCCESS;
}
