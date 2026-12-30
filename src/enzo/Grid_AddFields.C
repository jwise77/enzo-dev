/***********************************************************************
/
/  GRID CLASS (ADD RADIATION FIELDS WHEN RESTARTING FROM NON-RT DATA)
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstring>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "EnzoChemicalRegistry.h"

// Append NumberOfFields baryon fields of types TypesToAdd[] to the grid,
// growing BaryonSlab_ if needed on the owning MPI rank. Syncs kBaryons to
// host first if device-valid, validates MAX_NUMBER_OF_BARYON_FIELDS capacity,
// initializes element/tracer densities to tiny_number and other fields to 0.0
// (deferring host memset for appended RT fields on discrete GPUs via
// ZeroBaryonFieldMask_ and ZeroBaryonFieldHostPendingMask_), and clears stale
// RT dirty flags when ray-RT fields are newly introduced.
int grid::AddFields(int TypesToAdd[], int NumberOfFields) {
  if (MyProcessorNumber == ProcessorNumber &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  int dim, i, j, n, size = 1;
  Real value;

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  const int old_num_fields = NumberOfBaryonFields;
  if (old_num_fields + NumberOfFields >= MAX_NUMBER_OF_BARYON_FIELDS) {
    int ft_combined[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int stored = 0;
    for (i = 0; i < old_num_fields && stored < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
      ft_combined[stored++] = FieldType[i];
    }
    for (i = 0; i < NumberOfFields && stored < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
      ft_combined[stored++] = TypesToAdd[i];
    }
    enzo::chem::ValidateBaryonFieldCapacity(old_num_fields + NumberOfFields, ft_combined, stored,
                                            "grid::AddFields");
  }
// Track whether ray-tracing fields pre-existed or are newly appended here.
#ifdef TRANSFER
  bool had_any_ray_rt_field = false;
  for (i = 0; i < old_num_fields; ++i) {
    const int ft = FieldType[i];
    if (ft == kphHI || ft == PhotoGamma || ft == kphHeI || ft == kphHeII || ft == kphHM ||
        ft == kdissH2II || ft == RadPressure0 || ft == RadPressure1 || ft == RadPressure2 ||
        ft == RaySegments) {
      had_any_ray_rt_field = true;
      break;
    }
  }
  bool added_kph_hi = false;
  bool added_kdiss_h2i = false;
#endif

  if (ProcessorNumber == MyProcessorNumber) {
    for (i = 0; i < NumberOfFields; i++) {
      n = old_num_fields + i;
      if (BaryonField[n] != NULL) {
        ENZO_VFAIL("BaryonField[{}] already assigned?\n", n)
      }
    }
    this->EnsureBaryonSlabCapacity(old_num_fields + NumberOfFields, size, old_num_fields,
                                   /*zero_new_fields=*/false);
  }

  const bool defer_host_zero =
      (ProcessorNumber == MyProcessorNumber) && enzo::target::gpu_active() &&
      !enzo::target::unified_memory_compiled() &&
      !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons) && BaryonSlab_ != NULL;

  for (i = 0; i < NumberOfFields; i++) {
    n = old_num_fields + i;
    FieldType[n] = TypesToAdd[i];
#ifdef TRANSFER
    if (TypesToAdd[i] == kphHI) {
      added_kph_hi = true;
    } else if (TypesToAdd[i] == kdissH2I) {
      added_kdiss_h2i = true;
    }
#endif

    if (ProcessorNumber == MyProcessorNumber) {
      // Initialize element/tracer densities to tiny_number and zero other
      // fields, deferring host memset on discrete GPUs via ZeroBaryonField*Mask_.
      value = (enzo::chem::is_element_density(TypesToAdd[i]) ||
               enzo::chem::is_channel_tracer_density(TypesToAdd[i]) ||
               enzo::chem::is_coupled_dust_density(TypesToAdd[i]))
                  ? tiny_number
                  : 0.0;
      if (value == Real(0.0)) {
        const bool is_appended_rt =
            (old_num_fields > 0) && (FieldTypeIsRadiation(TypesToAdd[i]) == TRUE);
        if (is_appended_rt && defer_host_zero && n < 64 && IsSlabOwnedBaryonPtr(BaryonField[n])) {
          const std::uint64_t bit = std::uint64_t(1) << n;
          ZeroBaryonFieldMask_ |= bit;
          ZeroBaryonFieldHostPendingMask_ |= bit;
        } else {
          std::memset(BaryonField[n], 0, static_cast<std::size_t>(size) * sizeof(Real));
          if (is_appended_rt && n < 64 && BaryonSlab_ != NULL &&
              IsSlabOwnedBaryonPtr(BaryonField[n]) &&
              !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
            ZeroBaryonFieldMask_ |= (std::uint64_t(1) << n);
          }
        }
      } else {
        for (j = 0; j < size; j++)
          BaryonField[n][j] = value;
      }
    }  // ENDIF this processor

  }  // ENDFOR i

  NumberOfBaryonFields += NumberOfFields;

#ifdef TRANSFER
  /* Freshly appended zero RT fields on existing grids do not need a redundant host-side
     memset pass in InitializeRadiativeTransferFields before first ray walk. */
  if (old_num_fields > 0 && !had_any_ray_rt_field && added_kph_hi) {
    RTFieldsDirty = FALSE;
    HasRadiation = FALSE;
  }
  if (old_num_fields > 0 && added_kdiss_h2i) {
    kdissH2IDirty = FALSE;
    kdissH2IActiveNonZero = FALSE;
    kdissH2ICacheGen = 0;
  }
#endif

  return SUCCESS;
}
