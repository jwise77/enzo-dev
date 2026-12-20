/***********************************************************************
/
/  FLUXES STRUCTURE
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE: Structure to hold fluxes surrounding a box.  The fluxes
/    begin at a global index (i.e. an index, demarcated by zone widths
/    at this level of refinement that spans the entire grid, starting at
/    zero at DomainLeftEdge.  The left and right refer to the two faces
/    that must be recorded.  If the length of a dimension is one, then
/    no flux information is required at either end (so no space is
/    allocated for Left/RightFluxes).  The first dimension in the indecies
/    refers to the particular flux data at either end of the box in that
/    dimension (i.e. it is the same index as the second dimension of the
/    flux data themselves: Left/RightFluxes).  The second dimension
/    represents a vector that specifies the position of the first corner
/    (StartGlobalIndex) or the end corner (EndGlobalIndex).
/
/  REQUIRES: macros_and_parameters.h
/
************************************************************************/

#ifndef FLUXES_DEFINED__
#define FLUXES_DEFINED__

#include <cstddef>
#include "EnzoTarget.h"

struct fluxes {
  std::int64_t LeftFluxStartGlobalIndex[MAX_DIMENSION][MAX_DIMENSION];
  std::int64_t LeftFluxEndGlobalIndex[MAX_DIMENSION][MAX_DIMENSION];
  std::int64_t RightFluxStartGlobalIndex[MAX_DIMENSION][MAX_DIMENSION];
  std::int64_t RightFluxEndGlobalIndex[MAX_DIMENSION][MAX_DIMENSION];
  Real *LeftFluxes[MAX_NUMBER_OF_BARYON_FIELDS][MAX_DIMENSION];
  Real *RightFluxes[MAX_NUMBER_OF_BARYON_FIELDS][MAX_DIMENSION];

  /* Contiguous pooled host/device slab backing LeftFluxes/RightFluxes. */
  Real *FluxHostSlab = nullptr;
  Real *FluxDeviceSlab = nullptr;
  std::size_t FluxSlabBytes = 0;
  std::size_t FluxTotalElems = 0;
  std::size_t FluxDimOffset[MAX_DIMENSION] = {0, 0, 0};
  int FluxFaceSize[MAX_DIMENSION] = {0, 0, 0};
  int FluxNumFields = 0;
  int FluxRank = 0;
  bool FluxHostValid = false;
  bool FluxDeviceValid = false;
};

void InitializeFluxes(fluxes *Fluxes);
void DeleteFluxes(fluxes *Fluxes);
bool ReleaseLevelFluxArena(fluxes ***SubgridFluxesEstimate);
void AllocateFluxesSlab(fluxes *Fluxes, int rank, int nfields, bool zero_init, bool prefer_device);
void RequireFluxesOnDevice(fluxes *Fluxes, int rank, int nfields, enzo::target::AccessMode mode);
void RequireFluxesOnHost(fluxes *Fluxes, enzo::target::AccessMode mode);

inline std::size_t FluxFieldOffset(const fluxes *Fluxes, int dim, int field,
                                   bool is_right) noexcept {
  const std::size_t face = static_cast<std::size_t>(Fluxes->FluxFaceSize[dim]);
  const std::size_t f_off =
      static_cast<std::size_t>(is_right ? (Fluxes->FluxNumFields + field) : field);
  return Fluxes->FluxDimOffset[dim] + f_off * face;
}
#endif
