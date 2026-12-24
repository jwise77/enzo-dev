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
    /* initialize */

    // MAX_COLOR is defined in fortran.def
    int dim, i, field, size, colnum[MAX_COLOR];
    std::int64_t GridGlobalStart[MAX_DIMENSION];
    FLOAT a = 1, dadt;

    /* Compute size (in floats) of the current grid. */

    size = this->GetGridSize();
    enzo::ScratchScope scratch;

    /* If multi-species being used, then treat them as colour variables
       (note: the solver has been modified to treat these as density vars). */

    int NumberOfColours = 0, ColourNum;

    // use different color fields for RadiativeTransferFLD problems
    //   first, the standard Enzo color field advection
    if (MultiSpecies > 0 && RadiativeTransferFLD != 2) {
      NumberOfColours = 6 + 3 * (MultiSpecies - 1);

      if ((ColourNum = FindField(ElectronDensity, FieldType, NumberOfBaryonFields)) < 0) {
        ENZO_FAIL("Could not find ElectronDensity.");
      }

      /* Generate an array of field numbers corresponding to the colour fields
	 (here assumed to start with ElectronDensity and continue in order). */

      for (i = 0; i < NumberOfColours; i++)
        colnum[i] = ColourNum + i;
    }
    // second, the color field advection if using RadiativeTransferFLD for
    // a radiation propagation problem (i.e. not using ray-tracing)
    if (RadiativeTransferFLD == 2) {
      if (ImplicitProblem < 4) {  // grey radiation problem

        // set the grey radiation field (required)
        if ((ColourNum = FindField(RadiationFreq0, FieldType, NumberOfBaryonFields)) < 0)
          ENZO_FAIL("Could not find RadiationFreq0.");
        colnum[0] = ColourNum;

        // check for other chemistry fields; add if they're present
        //   ElectronDensity
        if ((ColourNum = FindField(ElectronDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HIDensity
        if ((ColourNum = FindField(HIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HIIDensity
        if ((ColourNum = FindField(HIIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HeIDensity
        if ((ColourNum = FindField(HeIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HeIIDensity
        if ((ColourNum = FindField(HeIIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HeIIIDensity
        if ((ColourNum = FindField(HeIIIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HMDensity
        if ((ColourNum = FindField(HMDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   H2IDensity
        if ((ColourNum = FindField(H2IDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   H2IIDensity
        if ((ColourNum = FindField(H2IIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   DIDensity
        if ((ColourNum = FindField(DIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   DIIDensity
        if ((ColourNum = FindField(DIIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        //   HDIDensity
        if ((ColourNum = FindField(HDIDensity, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
        NumberOfColours++;
      }
    }

    /* Add "real" colour fields (metallicity, etc.) as colour variables. */

    int SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
        MetalIINum;

    if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                   Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
      ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

    if (MetalNum != -1) {
      colnum[NumberOfColours++] = MetalNum;
      if (MultiMetals || TestProblemData.MultiMetals) {
        colnum[NumberOfColours++] = MetalNum + 1;  //ExtraType0
        colnum[NumberOfColours++] = MetalNum + 2;  //ExtraType1
      }
    }

    if (MetalIaNum != -1)
      colnum[NumberOfColours++] = MetalIaNum;
    if (MetalIINum != -1)
      colnum[NumberOfColours++] = MetalIINum;
    if (SNColourNum != -1)
      colnum[NumberOfColours++] = SNColourNum;
    if (MBHColourNum != -1)
      colnum[NumberOfColours++] = MBHColourNum;
    if (Galaxy1ColourNum != -1)
      colnum[NumberOfColours++] = Galaxy1ColourNum;
    if (Galaxy2ColourNum != -1)
      colnum[NumberOfColours++] = Galaxy2ColourNum;

    /* Add Simon Glover's chemistry species as color fields */

    if (TestProblemData.GloverChemistryModel) {
      // Declarations for Simon Glover's cooling.
      int HINum, HIINum, HeINum, HeIINum, HeIIINum, H2INum, DINum, DIINum, HDINum;

      int CINum, CIINum, OINum, OIINum, SiINum, SiIINum, SiIIINum, CHINum, CH2INum, CH3IINum,
          C2INum, COINum, HCOIINum, OHINum, H2OINum, O2INum;

      int GCM = TestProblemData.GloverChemistryModel;  // purely for convenience

      if (IdentifyGloverSpeciesFields(HIINum, HINum, H2INum, DINum, DIINum, HDINum, HeINum, HeIINum,
                                      HeIIINum, CINum, CIINum, OINum, OIINum, SiINum, SiIINum,
                                      SiIIINum, CHINum, CH2INum, CH3IINum, C2INum, COINum, HCOIINum,
                                      OHINum, H2OINum, O2INum) == FAIL) {
        ENZO_FAIL("Error in IdentifyGloverSpeciesFields.");
      }

      colnum[NumberOfColours++] = HIINum;
      colnum[NumberOfColours++] = HINum;
      colnum[NumberOfColours++] = H2INum;

      if ((GCM == 1) || (GCM == 2) || (GCM == 3) || (GCM == 7)) {
        colnum[NumberOfColours++] = DINum;
        colnum[NumberOfColours++] = DIINum;
        colnum[NumberOfColours++] = HDINum;
        colnum[NumberOfColours++] = HeINum;
        colnum[NumberOfColours++] = HeIINum;
        colnum[NumberOfColours++] = HeIIINum;
      }

      if ((GCM == 3) || (GCM == 5) || (GCM == 7)) {
        colnum[NumberOfColours++] = COINum;
      }

      if ((GCM == 2) || (GCM == 3) || (GCM == 7)) {
        colnum[NumberOfColours++] = CINum;
        colnum[NumberOfColours++] = CIINum;
        colnum[NumberOfColours++] = OINum;
        colnum[NumberOfColours++] = OIINum;
      }

      if ((GCM == 2) || (GCM == 3)) {
        colnum[NumberOfColours++] = SiINum;
        colnum[NumberOfColours++] = SiIINum;
        colnum[NumberOfColours++] = SiIIINum;
      }

      if ((GCM == 3) || (GCM == 7)) {
        colnum[NumberOfColours++] = CHINum;
        colnum[NumberOfColours++] = CH2INum;
        colnum[NumberOfColours++] = CH3IINum;
        colnum[NumberOfColours++] = C2INum;
        colnum[NumberOfColours++] = HCOIINum;
        colnum[NumberOfColours++] = OHINum;
        colnum[NumberOfColours++] = H2OINum;
        colnum[NumberOfColours++] = O2INum;
      }

    }  // if(TestProblemData.GloverChemistryModel)

    /* Add Cosmic Ray Energy Density as a colour variable. */
    if (CRModel) {
      int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, CRNum;
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                           CRNum) == FAIL)
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
      colnum[NumberOfColours++] = CRNum;
    }  // end CR if

    /* Add shock variables as a colour variable. */

    if (ShockMethod) {
      int MachNum, PSTempNum, PSDenNum;

      if (IdentifyShockSpeciesFields(MachNum, PSTempNum, PSDenNum) == FAIL) {
        ENZO_FAIL("Error in IdentifyShockSpeciesFields.")
      }

      colnum[NumberOfColours++] = MachNum;
      if (StorePreShockFields) {
        colnum[NumberOfColours++] = PSTempNum;
        colnum[NumberOfColours++] = PSDenNum;
      }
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

    //Some setup for MHDCT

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
    /* Call Solver on this grid.
       Notice that it is hard-wired for three dimensions, but it does
       the right thing for < 3 dimensions. */
    /* note: Start/EndIndex are zero based */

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

    /* If we're supposed to be outputting on Density, we need to update
     the current maximum value of that Density. */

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
      const Real max_d = enzo::exec::parallel_reduce_max<Real>(
          size, CurrentMaximumDensity, pol,
          [=](int i_cell) noexcept -> Real { return d_dens[static_cast<std::size_t>(i_cell)]; });
      CurrentMaximumDensity = enzo::max(CurrentMaximumDensity, max_d);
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

  struct PpmColorCache {
    bool valid = false;
    int nbf = -1;
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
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
  thread_local PpmColorCache col_cache;
  if (col_cache.valid && col_cache.nbf == NumberOfBaryonFields &&
      col_cache.ms == MultiSpecies && col_cache.rt_fld == RadiativeTransferFLD &&
      col_cache.imp_prob == ImplicitProblem && col_cache.multi_metals == MultiMetals &&
      col_cache.test_multi_metals == TestProblemData.MultiMetals &&
      col_cache.cr_model == CRModel && col_cache.shock_method == ShockMethod &&
      col_cache.store_preshock == StorePreShockFields &&
      std::memcmp(col_cache.ft, FieldType,
                  static_cast<std::size_t>(NumberOfBaryonFields) * sizeof(int)) == 0) {
    NumberOfColours = col_cache.ncols;
    if (NumberOfColours > 0) {
      std::memcpy(colnum, col_cache.colnum, static_cast<std::size_t>(NumberOfColours) * sizeof(int));
    }
  } else {
    NumberOfColours = 0;
    int ColourNum;

    if (MultiSpecies > 0 && RadiativeTransferFLD != 2) {
      NumberOfColours = 6 + 3 * (MultiSpecies - 1);
      if ((ColourNum = FindField(ElectronDensity, FieldType, NumberOfBaryonFields)) < 0)
        return FAIL;
      for (i = 0; i < NumberOfColours; i++)
        colnum[i] = ColourNum + i;
    }
    if (RadiativeTransferFLD == 2 && ImplicitProblem < 4) {
      if ((ColourNum = FindField(RadiationFreq0, FieldType, NumberOfBaryonFields)) < 0)
        return FAIL;
      colnum[0] = ColourNum;
      const field_type fld_species[] = {ElectronDensity, HIDensity,    HIIDensity, HeIDensity,
                                        HeIIDensity,     HeIIIDensity, HMDensity,  H2IDensity,
                                        H2IIDensity,     DIDensity,    DIIDensity, HDIDensity};
      for (field_type ft : fld_species) {
        if ((ColourNum = FindField(ft, FieldType, NumberOfBaryonFields)) >= 0)
          colnum[++NumberOfColours] = ColourNum;
      }
      NumberOfColours++;
    }

    int SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
        MetalIINum;
    if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                   Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
      return FAIL;
    if (MetalNum != -1) {
      colnum[NumberOfColours++] = MetalNum;
      if (MultiMetals || TestProblemData.MultiMetals) {
        colnum[NumberOfColours++] = MetalNum + 1;
        colnum[NumberOfColours++] = MetalNum + 2;
      }
    }
    if (MetalIaNum != -1)
      colnum[NumberOfColours++] = MetalIaNum;
    if (MetalIINum != -1)
      colnum[NumberOfColours++] = MetalIINum;
    if (SNColourNum != -1)
      colnum[NumberOfColours++] = SNColourNum;
    if (MBHColourNum != -1)
      colnum[NumberOfColours++] = MBHColourNum;
    if (Galaxy1ColourNum != -1)
      colnum[NumberOfColours++] = Galaxy1ColourNum;
    if (Galaxy2ColourNum != -1)
      colnum[NumberOfColours++] = Galaxy2ColourNum;

    if (CRModel) {
      int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, CRNum;
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                           CRNum) == FAIL)
        return FAIL;
      colnum[NumberOfColours++] = CRNum;
    }

    if (ShockMethod) {
      int MachNum, PSTempNum, PSDenNum;
      if (IdentifyShockSpeciesFields(MachNum, PSTempNum, PSDenNum) == FAIL)
        return FAIL;
      colnum[NumberOfColours++] = MachNum;
      if (StorePreShockFields) {
        colnum[NumberOfColours++] = PSTempNum;
        colnum[NumberOfColours++] = PSDenNum;
      }
    }

    col_cache.valid = true;
    col_cache.nbf = NumberOfBaryonFields;
    std::memcpy(col_cache.ft, FieldType,
                static_cast<std::size_t>(NumberOfBaryonFields) * sizeof(int));
    col_cache.ms = MultiSpecies;
    col_cache.rt_fld = RadiativeTransferFLD;
    col_cache.imp_prob = ImplicitProblem;
    col_cache.multi_metals = MultiMetals;
    col_cache.test_multi_metals = TestProblemData.MultiMetals;
    col_cache.cr_model = CRModel;
    col_cache.shock_method = ShockMethod;
    col_cache.store_preshock = StorePreShockFields;
    col_cache.ncols = NumberOfColours;
    if (NumberOfColours > 0) {
      std::memcpy(col_cache.colnum, colnum,
                  static_cast<std::size_t>(NumberOfColours) * sizeof(int));
    }
  }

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
    thread_local bool a_cache_valid = false;
    thread_local FLOAT a_cache_t = FLOAT(0.0);
    thread_local FLOAT a_cache_val = FLOAT(1.0);
    if (a_cache_valid && t_half == a_cache_t) {
      a = a_cache_val;
    } else {
      if (CosmologyComputeExpansionFactor(t_half, &a, &dadt) == FAIL)
        return FAIL;
      a_cache_valid = true;
      a_cache_t = t_half;
      a_cache_val = a;
    }
  }

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    for (i = 0; i < GridDimension[dim]; i++)
      CellWidthTemp[dim][i] = (dim < GridRank) ? Real(a * CellWidth[dim][i]) : Real(1.0);
  }

  GravityOn = 0;
  if (SelfGravity || UniformGravity || PointSourceGravity || DiskGravity || ExternalGravity)
    GravityOn = 1;
#ifdef TRANSFER
  if (RadiationPressure)
    GravityOn = 1;
#endif

  return SUCCESS;
}
