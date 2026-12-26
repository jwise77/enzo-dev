/***********************************************************************
/
/  GRID CLASS (COLLECT PASSIVE SCALAR / COLOUR FIELDS FOR PPM & RK SOLVERS)
/
/  written by: John Wise
/  date:       July, 2009
/  modified1:  Unified extensible passive-scalar discovery across PPM,
/              Zeus, MHD-CT, and RK Hydro/MHD (separating primordial
/              renormalized NSpecies from non-renormalized NColor).
/
************************************************************************/

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "fortran.def"

int FindField(int f, int farray[], int n);

// Collects BaryonField slot indices into colnum[0..num_colours_out-1] (capacity max_col,
// typically MAX_COLOR) for all passive/advected scalars required by PPM, Zeus, and MHD-CT.
// Includes RadiationFreq0 for FLD (ImplicitProblem < 4), verifies ElectronDensity when
// MultiSpecies > 0 (non-FLD), appends is_passive_mass_scalar fields, and adds CR/shock fields.
// Host-only metadata read; aborts via ENZO_FAIL/ENZO_VFAIL on missing fields or overflow.
int grid::CollectAdvectedColourFields(int colnum[], int max_col, int &num_colours_out) const {
  num_colours_out = 0;
  if (NumberOfBaryonFields <= 0) {
    return SUCCESS;
  }

  auto push_slot = [&](int slot) {
    if (slot < 0) {
      return;
    }
    for (int k = 0; k < num_colours_out; ++k) {
      if (colnum[k] == slot) {
        return;
      }
    }
    if (num_colours_out >= max_col) {
      ENZO_VFAIL(
          "CollectAdvectedColourFields: NumberOfColours ({}) exceeds MAX_COLOR ({}). "
          "Increase MAX_COLOR in src/enzo/fortran.def.\n",
          num_colours_out + 1, max_col);
    }
    colnum[num_colours_out++] = slot;
  };

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < NumberOfBaryonFields; ++f) {
    ftypes[f] = FieldType[f];
  }

  // Include FLD radiation energy (ImplicitProblem < 4) or verify ElectronDensity consistency.
  const bool is_fld_prop = (RadiativeTransferFLD == 2);
  if (is_fld_prop && ImplicitProblem < 4) {
    const int rad_slot = FindField(RadiationFreq0, ftypes, NumberOfBaryonFields);
    if (rad_slot < 0) {
      ENZO_FAIL("CollectAdvectedColourFields: Could not find RadiationFreq0.");
    }
    push_slot(rad_slot);
  }
  if (MultiSpecies > 0 && !is_fld_prop) {
    if (FindField(ElectronDensity, ftypes, NumberOfBaryonFields) < 0) {
      ENZO_FAIL("CollectAdvectedColourFields: Could not find ElectronDensity.");
    }
  }

  const bool skip_primordial = (is_fld_prop && ImplicitProblem >= 4);
  for (int f = 0; f < NumberOfBaryonFields; ++f) {
    const field_type ft = ftypes[f];
    if (skip_primordial && enzo::chem::is_primordial_species_density(ft)) {
      continue;
    }
    if (enzo::chem::is_passive_mass_scalar(ft)) {
      push_slot(f);
    }
  }

  // Append optional cosmic-ray energy density and shock-finder Mach/pre-shock scalar fields.
  if (CRModel) {
    const int cr_slot = FindField(CRDensity, ftypes, NumberOfBaryonFields);
    if (cr_slot < 0) {
      ENZO_FAIL("CollectAdvectedColourFields: Could not find CRDensity.");
    }
    push_slot(cr_slot);
  }

  if (ShockMethod) {
    const int mach_slot = FindField(Mach, ftypes, NumberOfBaryonFields);
    if (mach_slot < 0) {
      ENZO_FAIL("CollectAdvectedColourFields: Could not find Mach.");
    }
    push_slot(mach_slot);
    if (StorePreShockFields) {
      const int pst_slot = FindField(PreShockTemperature, ftypes, NumberOfBaryonFields);
      const int psd_slot = FindField(PreShockDensity, ftypes, NumberOfBaryonFields);
      if (pst_slot < 0 || psd_slot < 0) {
        ENZO_FAIL("CollectAdvectedColourFields: Could not find PreShock fields.");
      }
      push_slot(pst_slot);
      push_slot(psd_slot);
    }
  }

  return SUCCESS;
}

// Partitions BaryonField slots for Runge-Kutta (hydro_rk) solvers into renormalized primordial
// H/He/D species (nspecies_out) followed by non-renormalized passive mass scalars (ncolor_out).
// Writes slot indices into bf_slots_out[0..nspecies_out+ncolor_out-1] when non-null (checking
// max_slots), or counts only when bf_slots_out == nullptr; excludes ElectronDensity.
// Host-only metadata read; aborts via ENZO_VFAIL on missing species or capacity overflow.
int grid::CollectRKPassiveScalarFields(int &nspecies_out, int &ncolor_out, int *bf_slots_out,
                                       int max_slots) const {
  nspecies_out = 0;
  ncolor_out = 0;
  if (NumberOfBaryonFields <= 0) {
    return SUCCESS;
  }

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < NumberOfBaryonFields; ++f) {
    ftypes[f] = FieldType[f];
  }

  auto emit_slot = [&](int slot, int &counter) {
    const int total = nspecies_out + ncolor_out;
    if (bf_slots_out != nullptr) {
      if (total >= max_slots) {
        ENZO_VFAIL(
            "CollectRKPassiveScalarFields: passive scalar count ({}) exceeds capacity "
            "({}).\n",
            total + 1, max_slots);
      }
      bf_slots_out[total] = slot;
    }
    ++counter;
  };

  // 1. Primordial H/He/D species that renormalize to total baryon density (excluding De).
  if (MultiSpecies > 0) {
    const field_type ms1[] = {HIDensity, HIIDensity, HeIDensity, HeIIDensity, HeIIIDensity};
    for (field_type ft : ms1) {
      const int sl = FindField(ft, ftypes, NumberOfBaryonFields);
      if (sl < 0) {
        ENZO_VFAIL("CollectRKPassiveScalarFields: missing MultiSpecies=1 field type {}.\n", ft);
      }
      emit_slot(sl, nspecies_out);
    }
    if (MultiSpecies > 1) {
      const field_type ms2[] = {HMDensity, H2IDensity, H2IIDensity};
      for (field_type ft : ms2) {
        const int sl = FindField(ft, ftypes, NumberOfBaryonFields);
        if (sl < 0) {
          ENZO_VFAIL("CollectRKPassiveScalarFields: missing MultiSpecies=2 field type {}.\n", ft);
        }
        emit_slot(sl, nspecies_out);
      }
    }
    if (MultiSpecies > 2) {
      const field_type ms3[] = {DIDensity, DIIDensity, HDIDensity};
      for (field_type ft : ms3) {
        const int sl = FindField(ft, ftypes, NumberOfBaryonFields);
        if (sl < 0) {
          ENZO_VFAIL("CollectRKPassiveScalarFields: missing MultiSpecies=3 field type {}.\n", ft);
        }
        emit_slot(sl, nspecies_out);
      }
    }
  }

  // 2. Non-renormalized passive mass scalars (total metals, chemical elements, channel tracers,
  //    and Glover species when MultiSpecies == 0).
  for (int f = 0; f < NumberOfBaryonFields; ++f) {
    const field_type ft = ftypes[f];
    if (MultiSpecies > 0 && enzo::chem::is_primordial_species_density(ft)) {
      continue;
    }
    if (ft == ElectronDensity) {
      continue;
    }
    if (enzo::chem::is_passive_mass_scalar(ft)) {
      emit_slot(f, ncolor_out);
    }
  }

  return SUCCESS;
}

// Lazily caches grid NSpecies (renormalized primordial H/He/D species) and NColor
// (non-renormalized passive mass scalars) via CollectRKPassiveScalarFields when unset.
// Host-only metadata setup; no-op once NColor != INT_UNDEFINED or when no baryon fields exist.
int grid::SetNumberOfColours(void) {
  if (NColor != INT_UNDEFINED) {
    return SUCCESS;
  }
  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  int nsp = 0;
  int ncol = 0;
  if (this->CollectRKPassiveScalarFields(nsp, ncol, nullptr, 0) == FAIL) {
    ENZO_FAIL("Error in grid::CollectRKPassiveScalarFields.\n");
  }

  NSpecies = nsp;
  NColor = ncol;

  if (debug) {
    enzo::print(stdout, "grid:SetNumberOfColours: NSpecies = {}, NColor = {}\n", NSpecies, NColor);
  }

  return SUCCESS;
}
