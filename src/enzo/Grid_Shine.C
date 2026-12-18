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
#include <cmath>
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

RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
FLOAT FindCrossSection(Eint type, Real energy);

Eint grid::Shine(RadiationSourceEntry *RadiationSource) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  RadiationSourceEntry *RS = RadiationSource;
  const std::int32_t min_level = static_cast<std::int32_t>(RadiativeTransferInitialHEALPixLevel);
  const std::int64_t BasePackages = enzo_rt::HealpixNpix(min_level);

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
    RampPercent = (std::exp(static_cast<double>(frac)) - 1.0) / (std::exp(1.0) - 1.0);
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
    const Real energy = RS->Energy[ebin];
    if (energy <= Real(0.0))
      continue;
    if (energy <= enzo_rt::kEnergyThresholds[iHI] && RadiativeTransferOpticallyThinH2 == 1)
      continue;
    if (RadiativeTransferNoIonisingRadiation == TRUE && energy >= enzo_rt::kEnergyThresholds[iHI])
      continue;

    const Real photons_per_package =
        RampPercent * RS->Luminosity * RS->SED[ebin] * dtPhoton / Real(BasePackages);

    if (ebin == 0)
      EscapedPhotonCount[0] += photons_per_package * BasePackages;

    std::int32_t this_type = 0;
    if (energy >= Real(0.01) && energy < enzo_rt::kEnergyThresholds[LW]) {
      this_type = IR;
    } else if (energy < enzo_rt::kEnergyThresholds[iHI]) {
      this_type = LW;
    } else if (energy < enzo_rt::kEnergyThresholds[iHeI]) {
      this_type = iHI;
    } else if (energy < enzo_rt::kEnergyThresholds[iHeII]) {
      this_type = iHeI;
    } else if (energy < enzo_rt::kEnergyThresholds[XRAYS]) {
      this_type = iHeII;
    } else if (energy >= enzo_rt::kEnergyThresholds[XRAYS]) {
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
      const double xsec = (this_type < 4) ? static_cast<double>(FindCrossSection(this_type, energy))
                                          : static_cast<double>(tiny_number);
      active_bins.push_back({photons_per_package, energy, xsec, this_type});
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

  auto emit_ray_slot = [&](const PhotonSoAView &v, std::size_t idx, std::int64_t ray,
                           const EmitBin &eb) noexcept {
    PhotonRaySlot slot;
    slot.Photons = eb.photons_per_pkg;
    slot.Radius = FLOAT(0.0);
    slot.SourcePositionX = src_x;
    slot.SourcePositionY = src_y;
    slot.SourcePositionZ = src_z;
    slot.ipix = ray;
    slot.level = min_level;
    slot.Type = eb.type;
    slot.Energy = eb.energy;
    slot.CrossSection = eb.cross_section;
    slot.ColumnDensity = Real(0.0);
    slot.SourcePositionDiff = Real(0.0);
    slot.EmissionTimeInterval = dtPhoton;
    slot.EmissionTime = PhotonTime;
    slot.CurrentTime = PhotonTime;
    slot.SuperSourceID = ss_id;
    slot.GridFlatID = -1;
    if (has_src_radius) {
      enzo_rt::RayDirData rd;
      ray_table.GetRayDir(min_level, ray, rd);
      const FLOAT fx = rad_scale_x * rd.u[0];
      const FLOAT fy = rad_scale_y * rd.u[1];
      const FLOAT fz = rad_scale_z * rd.u[2];
      slot.SourcePositionX += fx;
      slot.SourcePositionY += fy;
      slot.SourcePositionZ += fz;
      slot.SourcePositionDiff = static_cast<Real>(std::sqrt(fx * fx + fy * fy + fz * fz));
    }
    slot.store(v, idx);
  };

  const std::size_t nbins = active_bins.size();
  if (RS->Type != Beamed) {
    const std::size_t total_new = nbins * static_cast<std::size_t>(BasePackages);
    const std::size_t base_off = PhotonPackages.size();
    PhotonPackages.resize_uninit(base_off + total_new);
    const PhotonSoAView v = PhotonPackages.view();

    for (std::size_t bi = 0; bi < nbins; bi++) {
      const EmitBin &eb = active_bins[bi];
      const std::size_t bin_off = base_off + bi * static_cast<std::size_t>(BasePackages);
#ifdef _OPENMP
#pragma omp parallel for if (BasePackages >= 768) schedule(static)
#endif
      for (std::int64_t ray = 0; ray < BasePackages; ray++) {
        emit_ray_slot(v, bin_off + static_cast<std::size_t>(ray), ray, eb);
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
    const std::size_t base_off = PhotonPackages.size();
    PhotonPackages.resize_uninit(base_off + nbins * nbeam);
    const PhotonSoAView v = PhotonPackages.view();
    for (std::size_t bi = 0; bi < nbins; bi++) {
      const EmitBin &eb = active_bins[bi];
      const std::size_t bin_off = base_off + bi * nbeam;
      for (std::size_t ri = 0; ri < nbeam; ri++) {
        emit_ray_slot(v, bin_off + ri, beam_rays[ri], eb);
      }
    }
  }

  NumberOfPhotonPackages = static_cast<Eint>(PhotonPackages.size() + FinishedPhotonPackages.size());
  return SUCCESS;
}
