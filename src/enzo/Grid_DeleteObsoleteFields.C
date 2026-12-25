/***********************************************************************
/
/  GRID CLASS (DELETE OBSOLETE FIELDS WHEN RESTARTING)
/
/  written by: John Wise
/  date:       November, 2009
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

bool FirstTime = true;

int grid::DeleteObsoleteFields(int *ObsoleteFields, int NumberOfObsoleteFields) {
  int i, j, field, NumberOfDeletions = 0;
  bool any_match = false;
  for (field = 0; field < NumberOfObsoleteFields && !any_match; field++) {
    for (i = 0; i < NumberOfBaryonFields; i++) {
      if (FieldType[i] == ObsoleteFields[field]) {
        any_match = true;
        break;
      }
    }
  }
  if (!any_match) {
    FirstTime = false;
    return SUCCESS;
  }
  if (MyProcessorNumber == ProcessorNumber &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }

  for (field = 0; field < NumberOfObsoleteFields; field++)
    for (i = 0; i < NumberOfBaryonFields; i++)
      if (FieldType[i] == ObsoleteFields[field]) {
        if (debug && FirstTime)
          enzo::print("Deleting unused field {} (FieldType = {} = {})\n", i, ObsoleteFields[field],
                      DataLabel[i]);

        /* Delete field */

        if (MyProcessorNumber == ProcessorNumber)
          this->FreeBaryonFieldSlot(i);

        /* Shift FieldType and BaryonField back */

        for (j = i; j < MAX_NUMBER_OF_BARYON_FIELDS - 1; j++)
          FieldType[j] = FieldType[j + 1];
        FieldType[MAX_NUMBER_OF_BARYON_FIELDS - 1] = FieldUndefined;

        if (MyProcessorNumber == ProcessorNumber) {
          for (j = i; j < MAX_NUMBER_OF_BARYON_FIELDS - 1; j++)
            BaryonField[j] = BaryonField[j + 1];
          BaryonField[MAX_NUMBER_OF_BARYON_FIELDS - 1] = NULL;
          if (i < 64) {
            const std::uint64_t low_mask = (i == 0) ? std::uint64_t(0)
                                                    : ((std::uint64_t(1) << i) - std::uint64_t(1));
            ZeroBaryonFieldMask_ = (ZeroBaryonFieldMask_ & low_mask) |
                                   ((ZeroBaryonFieldMask_ >> 1) & ~low_mask);
            ZeroBaryonFieldHostPendingMask_ = (ZeroBaryonFieldHostPendingMask_ & low_mask) |
                                              ((ZeroBaryonFieldHostPendingMask_ >> 1) & ~low_mask);
          }
        }

        if (FirstTime) {
          for (j = i; j < MAX_NUMBER_OF_BARYON_FIELDS - 1; j++) {
            DataLabel[j] = DataLabel[j + 1];
            DataUnits[j] = DataUnits[j + 1];
          }
          DataLabel[MAX_NUMBER_OF_BARYON_FIELDS - 1] = NULL;
          DataUnits[MAX_NUMBER_OF_BARYON_FIELDS - 1] = NULL;
        }

        NumberOfDeletions++;
        break;

      }  // ENDIF matching field

  NumberOfBaryonFields -= NumberOfDeletions;
  if (MyProcessorNumber == ProcessorNumber && NumberOfDeletions > 0 && BaryonSlab_ != NULL) {
    bool all_on_slab = (BaryonFieldStride_ > 0);
    for (i = 0; i < NumberOfBaryonFields && all_on_slab; ++i) {
      if (BaryonField[i] != NULL && !IsSlabOwnedBaryonPtr(BaryonField[i])) {
        all_on_slab = false;
      }
    }
    if (all_on_slab && !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
      const int gsize = this->GetGridSize();
      const std::size_t copy_bytes = static_cast<std::size_t>(gsize) * sizeof(Real);
      for (i = 0; i < NumberOfBaryonFields; ++i) {
        Real *expected = BaryonSlab_ + static_cast<std::size_t>(i) *
                                           static_cast<std::size_t>(BaryonFieldStride_);
        if (BaryonField[i] != NULL && BaryonField[i] != expected) {
          const bool is_pending =
              (i < 64) && (((ZeroBaryonFieldHostPendingMask_ >> i) & std::uint64_t(1)) != 0);
          if (!is_pending) {
            std::memmove(expected, BaryonField[i], copy_bytes);
          }
          BaryonField[i] = expected;
        }
      }
    } else {
      this->RepackBaryonSlab(NumberOfBaryonFields, this->GetGridSize());
    }
  }
  FirstTime = false;

  return SUCCESS;
}
