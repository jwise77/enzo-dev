/***********************************************************************
/
/  GRID CLASS (SOLVE THE HYDRO EQUATIONS, SAVING SUBGRID FLUXES)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Solve the hydro equations with the solver, saving the subgrid fluxes
//

#include <stdio.h>
#include "ErrorExceptions.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "EnzoTiming.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "ppm/PpmTypes.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "EnzoScratchPool.h"
#include "EnzoHydroStageCommon.h"
#include "phys_constants.h"

/* function prototypes */

#ifdef PPM_LR
extern "C" void FORTRAN_NAME(ppm_lr)(
    Real *d, Real *E, Real *u, Real *v, Real *w, Real *ge, int *grav, Real *gr_ax, Real *gr_ay,
    Real *gr_az, Real *gamma, Real *dt, int *cycle_number, Real dx[], Real dy[], Real dz[],
    int *rank, int *in, int *jn, int *kn, int is[], int ie[], Real gridvel[], int *flatten,
    int *ipresfree, int *diff, int *steepen, int *idual, Real *eta1, Real *eta2, int *num_subgrids,
    int leftface[], int rightface[], int istart[], int iend[], int jstart[], int jend[],
    Real *standard, int dindex[], int Eindex[], int uindex[], int vindex[], int windex[],
    int geindex[], Real *temp, int *ncolour, Real *colourpt, int *coloff, int colindex[],
    int *ifloat_size);
#endif /* PPM_LR */

// Purpose: Per-grid driver dispatching the active hydro/MHD solver
// (MHD_Li with constrained transport, PPM_DirectEuler, withdrawn
// PPM_LagrangeRemap, or Zeus_Hydro), managing subgrid flux storage, and
// refreshing maximum-density stopping diagnostics.
//
// Units & Scaling: Scales CellWidth by a(Time + 0.5 * dtFixed) into
// CellWidthTemp to put the hydro equations into comoving coordinates.
// Under BIERMANN, converts clight, mh, and e_charge into code units using
// GetUnits at grid Time.
//
// Algorithm Steps:
//   Step 1: Select GPU vs host residency, collect advected colours, set
//           GammaField (Zeus + MultiSpecies > 1), minimum pressure support,
//           subgrid flux slabs, GridGlobalStart, CellWidthTemp, GravityOn.
//   Step 2: For MHDCT, toggle conserved energy, allocate ElectricField
//           and pooled MagneticFlux, invoke SolveMHD_Li and CT electric
//           field update, run MHD_UpdateMagneticField, restore energy.
//   Step 3: Dispatch SolvePPM_DE, withdrawn PPM_LR, or ZeusSolver.
//   Step 4: Update CurrentMaximumDensity and metal-enriched max density
//           via device reduction (use_gpu_ppm) or host fallback helper.
//
// Residency & Invariants: Keeps baryon/flux slabs on device when
// use_gpu_ppm is true (PPM_DirectEuler, GPU active, PPM reconstruction,
// non-MHDCT, and legacy Fortran PPM disabled); otherwise calls
// RequireOnHost (read-write) for baryons, old baryons, accel, and MHDCT.
int grid::SolveHydroEquations(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                              int level) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber || !enzo::hydro::is_active(HydroMethod))
    return SUCCESS;

  LCAPERF_START("grid_SolveHydroEquations");
  TIMER_START("SolveHydroEquations");

  this->DebugCheck("SolveHydroEquations");

  if (NumberOfBaryonFields > 0) {
    const bool use_gpu_ppm = enzo::target::gpu_active() && (HydroMethod == PPM_DirectEuler) &&
                             !enzo::hydro::is_mhd_ct(HydroMethod) &&
                             (ReconstructionMethod == PPM) && !enzo::ppm::ForceLegacyFortranPPM();
    if (!use_gpu_ppm) {
      this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons |
                              enzo::target::kAccel | enzo::target::kMhdCt,
                          enzo::target::AccessMode::kReadWrite);
    }
    // Step 1: Collect advected colours, GammaField, and grid metadata.
    // MAX_COLOR is defined in fortran.def
    int dim, i, field, size, colnum[MAX_COLOR];
    std::int64_t GridGlobalStart[MAX_DIMENSION];
    FLOAT a = 1, dadt;

    /* Compute size (in floats) of the current grid. */

    size = this->GetGridSize();
    enzo::ScratchScope scratch;

    int NumberOfColours = 0;
    if (this->CollectAdvectedColourFields(colnum, MAX_COLOR, NumberOfColours) == FAIL) {
      ENZO_FAIL("Error in grid::CollectAdvectedColourFields.\n");
    }
    /* Determine if Gamma should be a scalar or a field. */

    int UseGammaField = FALSE;
    Real *GammaField = NULL;
    if (HydroMethod == Zeus_Hydro && MultiSpecies > 1) {
      UseGammaField = TRUE;
      GammaField = scratch.alloc<Real>(static_cast<std::size_t>(size));
      if (this->ComputeGammaField(GammaField) == FAIL) {
        ENZO_FAIL("Error in grid->ComputeGammaField.");
      }
    } else {
      GammaField = scratch.alloc<Real>(1);
      GammaField[0] = Gamma;
    }

    /* Set lowest level flag (used on Zeus hydro). */

    int LowestLevel = (level > MaximumRefinementLevel - 1) ? TRUE : FALSE;

    /* Set minimum support (used natively in zeus hydro). */

    Real MinimumSupportEnergyCoefficient = 0;
    if (UseMinimumPressureSupport == TRUE && level > MaximumRefinementLevel - 1)
      if (this->SetMinimumSupport(MinimumSupportEnergyCoefficient) == FAIL) {
        ENZO_FAIL("Error in grid->SetMinimumSupport,");
      }

    /* allocate space for fluxes */

    /* Set up our restart dump fluxes container */
    this->SubgridFluxStorage = SubgridFluxes;
    this->NumberOfSubgrids = NumberOfSubgrids;
    enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                              NumberOfBaryonFields, use_gpu_ppm);

    /* compute global start index for left edge of entire grid
       (including boundary zones) */

    for (dim = 0; dim < GridRank; dim++)
      GridGlobalStart[dim] = enzo::nint<std::int64_t>((GridLeftEdge[dim] - DomainLeftEdge[dim]) /
                                                      (*(CellWidth[dim]))) -
                             GridStartIndex[dim];

    /* fix grid quantities so they are defined to at least 3 dims */

    for (i = GridRank; i < 3; i++) {
      GridDimension[i] = 1;
      GridStartIndex[i] = 0;
      GridEndIndex[i] = 0;
      GridVelocity[i] = 0.0;
      GridGlobalStart[i] = 0;
    }

    /* If using comoving coordinates, multiply dx by a(n+1/2).
       In one fell swoop, this recasts the equations solved by solver
       in comoving form (except for the expansion terms which are taken
       care of elsewhere). */

    if (ComovingCoordinates)
      if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
      }

    /* Create a cell width array to pass (and convert to absolute coords). */

    Real *CellWidthTemp[MAX_DIMENSION];
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      CellWidthTemp[dim] = scratch.alloc<Real>(static_cast<std::size_t>(GridDimension[dim]));
      for (i = 0; i < GridDimension[dim]; i++)
        if (dim < GridRank)
          CellWidthTemp[dim][i] = Real(a * CellWidth[dim][i]);
        else
          CellWidthTemp[dim][i] = 1.0;
    }

    /* Prepare Gravity. */

    int GravityOn = 0;
    if (SelfGravity || UniformGravity || PointSourceGravity || DiskGravity || ExternalGravity)
      GravityOn = 1;
#ifdef TRANSFER
    if (RadiationPressure)
      GravityOn = 1;
#endif

    // Step 2: Set up MHDCT buffers, Biermann constants, and run MHD_Li/CT.
#ifdef BIERMANN
    Real speedoflight = 1, hydrogenmass = 1, electroncharge = 1, chi = 1;
#endif  //BIERMANN
    Real *MagneticFlux[3][2] = {{NULL, NULL}, {NULL, NULL}, {NULL, NULL}};
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      MHDCT_ConvertEnergyToConservedS();  //Energy toggle.  Probably will be removed soon.
      if (ElectricField[0] == NULL || ElectricField[1] == NULL || ElectricField[2] == NULL) {
        this->EnsureMHDSlabAdopted();
        if (MHDFieldSlab_ == NULL) {
          this->AllocateMHDSlab(true);
        }
      }
      for (field = 0; field < 3; field++) {
        for (i = 0; i < ElectricSize[field]; i++)
          ElectricField[field][i] = 0.0;
      }
      for (field = 0; field < 3; field++) {
        MagneticFlux[field][0] =
            scratch.alloc_zeroed<Real>(static_cast<std::size_t>(2 * MagneticSize[field]));
        MagneticFlux[field][1] = MagneticFlux[field][0] + MagneticSize[field];
      }
      CenterMagneticField();
#ifdef BIERMANN

      /* Compute Units. */

      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;

      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   Time) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }
      const Real BFieldUnits =
          enzo::sqrt(Real(4.0) * Real(enzo::phys::pi) * DensityUnits) * VelocityUnits;
      /* Transform speed of light, hydrogen mass and electron charge in units of ENZO */
      speedoflight = clight / VelocityUnits;
      hydrogenmass = mh / DensityUnits * enzo::pow(LengthUnits, 3);
      electroncharge = enzo::phys::e_charge * TimeUnits * BFieldUnits /
                       (speedoflight * DensityUnits * enzo::pow(LengthUnits, 3));
      chi = 1.0;
#endif  //BIERMANN
    }  //UseMHDCT

    Real *Fluxes[3] = {MagneticFlux[0][0], MagneticFlux[1][0], MagneticFlux[2][0]};
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      if (HydroMethod == MHD_Li) {
        this->SolveMHD_Li(CycleNumber, NumberOfSubgrids, SubgridFluxes, CellWidthTemp,
                          GridGlobalStart, GravityOn, NumberOfColours, colnum, Fluxes);
      }

      if (HydroMethod != NoHydro)
        switch (MHD_CT_Method) {
          case CT_BalsaraSpicer:  //1
          case CT_Athena_LF:      //2
          case CT_Athena_Switch:  //3
            ComputeElectricField(dtFixed, Fluxes);
            break;
          case CT_Biermann:  //4
#ifdef BIERMANN
            FORTRAN_NAME(create_e_biermann)(
                MagneticFlux[0][0], MagneticFlux[1][0], MagneticFlux[2][0], MagneticFlux[0][1],
                MagneticFlux[1][1], MagneticFlux[2][1], ElectricField[0], ElectricField[1],
                ElectricField[2], CellWidthTemp[0], CellWidthTemp[1], CellWidthTemp[2],
                BaryonField[DensNum], BaryonField[GENum], GridDimension, GridDimension + 1,
                GridDimension + 2, GridStartIndex, GridEndIndex, GridStartIndex + 1,
                GridEndIndex + 1, GridStartIndex + 2, GridEndIndex + 2, &dtFixed, &UseDT, &Gamma,
                &speedoflight, &hydrogenmass, &electroncharge, &chi, a);
            break;
#endif  //BIERMANN
          case CT_None:
          default:
            if (MyProcessorNumber == ROOT_PROCESSOR)
              enzo::print(stderr, "Warning: No CT method used with MHD_Li.\n");
            break;
        }
      MHD_UpdateMagneticField(level, NULL, TRUE);
      CenterMagneticField();

      MHDCT_ConvertEnergyToSpecificS();
    }  //UseMHDCT
    // Step 3: Call selected hydro solver (hard-wired to 3D indexing).
    if (HydroMethod == PPM_DirectEuler)
      this->SolvePPM_DE(CycleNumber, NumberOfSubgrids, SubgridFluxes, CellWidthTemp,
                        GridGlobalStart, GravityOn, NumberOfColours, colnum,
                        MinimumSupportEnergyCoefficient);

    /* PPM LR has been withdrawn. */

    if (HydroMethod == PPM_LagrangeRemap) {
#ifdef PPM_LR
      FORTRAN_NAME(ppm_lr)(
          density, totalenergy, velocity1, velocity2, velocity3, gasenergy, &GravityOn,
          AccelerationField[0], AccelerationField[1], AccelerationField[2], &Gamma, &dtFixed,
          &CycleNumber, CellWidthTemp[0], CellWidthTemp[1], CellWidthTemp[2], &GridRank,
          &GridDimension[0], &GridDimension[1], &GridDimension[2], GridStartIndex, GridEndIndex,
          GridVelocity, &PPMFlatteningParameter, &PressureFree, &PPMDiffusionParameter,
          &PPMSteepeningParameter, &DualEnergyFormalism, &DualEnergyFormalismEta1,
          &DualEnergyFormalismEta2, &NumberOfSubgrids, leftface, rightface, istart, iend, jstart,
          jend, standard, dindex, Eindex, uindex, vindex, windex, geindex, temp, &NumberOfColours,
          colourpt, coloff, colindex);
#else  /* PPM_LR */
      ENZO_FAIL("PPM LR is not supported.");
#endif /* PPM_LR */
    }

    if (HydroMethod == Zeus_Hydro)
      if (this->ZeusSolver(GammaField, UseGammaField, CycleNumber, CellWidthTemp[0],
                           CellWidthTemp[1], CellWidthTemp[2], GravityOn, NumberOfSubgrids,
                           GridGlobalStart, SubgridFluxes, NumberOfColours, colnum, LowestLevel,
                           MinimumSupportEnergyCoefficient) == FAIL)
        ENZO_FAIL("ZeusSolver() failed!\n");

    // Step 4: Refresh max-density (and metal-enriched) stopping metrics.
    if (use_gpu_ppm && (OutputOnDensity == 1 || StopFirstTimeAtDensity > 0. ||
                        StopFirstTimeAtMetalEnrichedDensity > 0.)) {
      int DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
      int MetalNum = -1, SNColourNum = -1;
      if (StopFirstTimeAtMetalEnrichedDensity > 0.) {
        MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields);
        SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields);
        if (MetalNum == -1 && SNColourNum == -1) {
          ENZO_FAIL("StopFirstTimeAtMetalEnrichedDensity is set, but no metal field is present.\n");
        }
      }
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *d_bslab = this->GetDeviceBaryonSlab();
      const std::size_t fstride = static_cast<std::size_t>(this->GetBaryonFieldStride());
      const Real *d_dens = d_bslab + static_cast<std::size_t>(DensNum) * fstride;
      enzo::exec::ExecPolicy pol{};
      pol.allow_gpu = true;
      // Device-side reduction avoids staging the baryon slab back to host.
      const Real max_d = enzo::exec::parallel_reduce_max<Real>(
          size, CurrentMaximumDensity, pol,
          [=](int i_cell) noexcept -> Real { return d_dens[static_cast<std::size_t>(i_cell)]; });
      CurrentMaximumDensity = enzo::max(CurrentMaximumDensity, max_d);
      // Repeat reduction masked by EnrichedMetalFraction when requested.
      if (StopFirstTimeAtMetalEnrichedDensity > 0.) {
        const Real *d_m1 =
            (MetalNum != -1) ? (d_bslab + static_cast<std::size_t>(MetalNum) * fstride) : nullptr;
        const Real *d_m2 = (SNColourNum != -1)
                               ? (d_bslab + static_cast<std::size_t>(SNColourNum) * fstride)
                               : nullptr;
        const Real thresh = EnrichedMetalFraction;
        const Real max_md = enzo::exec::parallel_reduce_max<Real>(
            size, CurrentMaximumMetalEnrichedDensity, pol, [=](int i_cell) noexcept -> Real {
              const std::size_t idx = static_cast<std::size_t>(i_cell);
              const Real d = d_dens[idx];
              const Real m = ((d_m1 != nullptr) ? d_m1[idx] : Real(0.0)) +
                             ((d_m2 != nullptr) ? d_m2[idx] : Real(0.0));
              return ((m / d) > thresh) ? d : Real(0.0);
            });
        CurrentMaximumMetalEnrichedDensity = enzo::max(CurrentMaximumMetalEnrichedDensity, max_md);
      }
    } else {
      enzo::hydro::UpdateMaxDensityDiagnostics(this, BaryonField, FieldType, NumberOfBaryonFields,
                                               size, scratch);
    }

  }  // end: if (NumberOfBaryonFields > 0)

  this->DebugCheck("SolveHydroEquations (after)");

  TIMER_STOP("SolveHydroEquations");
  LCAPERF_STOP("grid_SolveHydroEquations");
  return SUCCESS;
}

// Purpose: Populates grid metadata, scaled cell widths, colour-field
// indices, minimum pressure support, and subgrid flux slabs for
// SolvePPM_DE without duplicating SolveHydroEquations setup logic.
//
// Algorithm Steps:
//   Step 1: Look up or refresh the thread-local FieldLayoutMemo cache of
//           advected colour indices keyed on field layout and physics flags.
//   Step 2: Evaluate minimum pressure support on the finest level and
//           allocate subgrid flux slabs (preferring device slabs for GPU).
//   Step 3: Compute GridGlobalStart, pad inactive axes to 3D, scale
//           CellWidthTemp by a(Time + 0.5 * dtFixed), and set GravityOn.
//
// Residency & Invariants: Sets prefer_device_fluxes for GPU-active PPM
// (non-MHDCT, legacy Fortran PPM disabled). No-op on non-owner ranks,
// inactive hydro, or grids without baryon fields.
int grid::PreparePPM_DE_Context(int NumberOfSubgrids, fluxes *SubgridFluxes[], int level,
                                std::int64_t GridGlobalStart[MAX_DIMENSION],
                                Real *CellWidthTemp[MAX_DIMENSION], int &GravityOn,
                                int &NumberOfColours, int colnum[],
                                Real &MinimumSupportEnergyCoefficient) {
  if (ProcessorNumber != MyProcessorNumber || !enzo::hydro::is_active(HydroMethod) ||
      NumberOfBaryonFields == 0)
    return SUCCESS;

  int dim, i, j;
  FLOAT a = 1, dadt;

  // Step 1: Reuse thread-local colour-field layout memo when physics flags
  // and FieldType layout match to avoid rescanning every grid call.
  struct PpmColorMeta {
    int ms = 0;
    int rt_fld = 0;
    int imp_prob = 0;
    int multi_metals = 0;
    int test_multi_metals = 0;
    int cr_model = 0;
    int shock_method = 0;
    int store_preshock = 0;
    int ncols = 0;
    int colnum[MAX_COLOR] = {};
  };
  thread_local enzo::ctx::FieldLayoutMemo<PpmColorMeta, MAX_NUMBER_OF_BARYON_FIELDS> col_cache;
  if (col_cache.matches(NumberOfBaryonFields, FieldType) && col_cache.meta.ms == MultiSpecies &&
      col_cache.meta.rt_fld == RadiativeTransferFLD && col_cache.meta.imp_prob == ImplicitProblem &&
      col_cache.meta.multi_metals == MultiMetals &&
      col_cache.meta.test_multi_metals == TestProblemData.MultiMetals &&
      col_cache.meta.cr_model == CRModel && col_cache.meta.shock_method == ShockMethod &&
      col_cache.meta.store_preshock == StorePreShockFields) {
    NumberOfColours = col_cache.meta.ncols;
    if (NumberOfColours > 0) {
      std::memcpy(colnum, col_cache.meta.colnum,
                  static_cast<std::size_t>(NumberOfColours) * sizeof(int));
    }
  } else {
    // Cache miss: rescan active colour fields and update thread-local memo.
    if (this->CollectAdvectedColourFields(colnum, MAX_COLOR, NumberOfColours) == FAIL)
      return FAIL;

    PpmColorMeta cm{};
    cm.ms = MultiSpecies;
    cm.rt_fld = RadiativeTransferFLD;
    cm.imp_prob = ImplicitProblem;
    cm.multi_metals = MultiMetals;
    cm.test_multi_metals = TestProblemData.MultiMetals;
    cm.cr_model = CRModel;
    cm.shock_method = ShockMethod;
    cm.store_preshock = StorePreShockFields;
    cm.ncols = NumberOfColours;
    if (NumberOfColours > 0) {
      std::memcpy(cm.colnum, colnum, static_cast<std::size_t>(NumberOfColours) * sizeof(int));
    }
    col_cache.store(NumberOfBaryonFields, FieldType, cm);
  }

  // Step 2: Set finest-level pressure support and allocate subgrid fluxes.
  MinimumSupportEnergyCoefficient = 0;
  if (UseMinimumPressureSupport == TRUE && level > MaximumRefinementLevel - 1) {
    if (this->SetMinimumSupport(MinimumSupportEnergyCoefficient) == FAIL)
      return FAIL;
  }

  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;

  const bool prefer_device_fluxes =
      enzo::target::gpu_active() && !enzo::hydro::is_mhd_ct(HydroMethod) &&
      (ReconstructionMethod == PPM) && !enzo::ppm::ForceLegacyFortranPPM();
  for (i = 0; i < NumberOfSubgrids; i++) {
    for (dim = 0; dim < GridRank; dim++) {
      for (j = GridRank; j < 3; j++) {
        SubgridFluxes[i]->LeftFluxStartGlobalIndex[dim][j] = 0;
        SubgridFluxes[i]->LeftFluxEndGlobalIndex[dim][j] = 0;
        SubgridFluxes[i]->RightFluxStartGlobalIndex[dim][j] = 0;
        SubgridFluxes[i]->RightFluxEndGlobalIndex[dim][j] = 0;
      }
    }
    AllocateFluxesSlab(SubgridFluxes[i], GridRank, NumberOfBaryonFields, true,
                       prefer_device_fluxes);
  }

  // Step 3: Compute GridGlobalStart, pad inactive axes, and scale widths
  // by the midpoint expansion factor a(Time + 0.5 * dtFixed).
  for (dim = 0; dim < GridRank; dim++)
    GridGlobalStart[dim] =
        enzo::nint<std::int64_t>((GridLeftEdge[dim] - DomainLeftEdge[dim]) / (*(CellWidth[dim]))) -
        GridStartIndex[dim];
  for (i = GridRank; i < 3; i++) {
    GridDimension[i] = 1;
    GridStartIndex[i] = 0;
    GridEndIndex[i] = 0;
    GridVelocity[i] = 0.0;
    GridGlobalStart[i] = 0;
  }

  if (ComovingCoordinates) {
    const FLOAT t_half = Time + 0.5 * dtFixed;
    thread_local bool s_have_a = false;
    thread_local FLOAT s_last_t_half = FLOAT(0.0);
    thread_local FLOAT s_last_a = FLOAT(1.0);
    if (s_have_a && t_half == s_last_t_half) {
      a = s_last_a;
    } else {
      if (CosmologyComputeExpansionFactor(t_half, &a, &dadt) == FAIL)
        return FAIL;
      s_last_t_half = t_half;
      s_last_a = a;
      s_have_a = true;
    }
  }

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    for (i = 0; i < GridDimension[dim]; i++)
      CellWidthTemp[dim][i] = (dim < GridRank) ? Real(a * CellWidth[dim][i]) : Real(1.0);
  }

  // Enable gravity source flag when any gravity or radiation pressure is on.
  GravityOn = 0;
  if (SelfGravity || UniformGravity || PointSourceGravity || DiskGravity || ExternalGravity)
    GravityOn = 1;
#ifdef TRANSFER
  if (RadiationPressure)
    GravityOn = 1;
#endif

  return SUCCESS;
}
