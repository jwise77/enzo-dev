/***********************************************************************
/
/  INITIALIZE A NEW SIMULATION
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       September 2004
/  modified2:  Stephen Skory
/  date:       May, 2008
/  modified3:  Alexei Kritsuk
/  date:       May, 2008
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <string.h>
#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "EnzoChemicalRegistry.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#ifdef NEW_PROBLEM_TYPES
#include "ProblemType.h"
#endif
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CommunicationUtilities.h"
#include "star/IndividualStarParams.h"

// Function prototypes

int InitializeMovieFile(TopGridData &MetaData, HierarchyEntry &TopGrid);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *Filename = NULL);
void ConvertTotalEnergyToGasEnergy(HierarchyEntry *Grid);
int SetDefaultGlobalValues(TopGridData &MetaData);
int CommunicationPartitionGrid(HierarchyEntry *Grid, int gridnum);

// Initialization function prototypes
int LightBosonInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                         TopGridData &MetaData);  //FDM
int FDMCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData);  //FDM collapse
int ParallelFDMCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                  TopGridData &MetaData);  //FDM collapse, ParallelIO
int ParallelFDMCollapseReInitialize(HierarchyEntry *TopGrid,
                                    TopGridData &MetaData);  //FDM collapse, ParallelIo
int HydroShockTubesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData);
int CRShockTubesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData);
int CRTransportTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData);
int WavePoolInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int ShockPoolInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int DoubleMachInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         ExternalBoundary &Exterior);
int ShockInABoxInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                          ExternalBoundary &Exterior);
int ImplosionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int RotatingCylinderInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData);
int RotatingDiskInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData);
int RotatingSphereInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData);
int ConductionTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData);
int ConductionBubbleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData);
int ConductionCloudInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData);
int StratifiedMediumExplosionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                        TopGridData &MetaData);
int TestStarParticleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, Real *Initialdt);
int KHInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int NohInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int Riemann2DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int SedovBlastInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int RadiatingShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData);
int ZeldovichPancakeInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData);
int PressurelessCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData);
int AdiabaticExpansionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid);
int TestGravityInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData);
int TestOrbitInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int GalaxySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, ExternalBoundary &Exterior);
int TestGravitySphereInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData);
int SphericalInfallInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData);
int GravityEquilibriumTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                     TopGridData &MetaData);
int CollapseTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData, ExternalBoundary &Exterior);
int ClusterInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                      ExternalBoundary &Exterior);
int TestGravityMotion(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int SupernovaRestartInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, ExternalBoundary &Exterior);
int PutSinkRestartInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData, ExternalBoundary &Exterior);
int ProtostellarCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData);
int CoolingTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData);
int ChemicalEvolutionTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData);
int OneZoneFreefallTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                  TopGridData &MetaData);
int CosmologySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                  TopGridData &MetaData);
int CosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData);

int NestedCosmologySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                        TopGridData &MetaData);
int NestedCosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData);

int TurbulenceSimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData);
int TurbulenceSimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData);

int TracerParticleCreation(FILE *fptr, HierarchyEntry &TopGrid, TopGridData &MetaData);

int ShearingBoxInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData);
int ShearingBox2DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData);
int ShearingBoxStratifiedInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData);
#ifdef TRANSFER
int PhotonTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         bool Reinitialize = false);
int PhotonTestRestartInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, ExternalBoundary &Exterior);
int FSMultiSourceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData, int local);

int RadHydroConstTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RadHydroGreyMarshakWaveInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                      TopGridData &MetaData, int local);
int RadHydroPulseTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RadHydroRadShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local);
int RadHydroStreamTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                 TopGridData &MetaData, int local);
int RHIonizationTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local);
int RHIonizationClumpInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int RHIonizationSteepInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local);
int CosmoIonizationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData, int local);
int TestRadiatingStarParticleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                        TopGridData &MetaData, Real *Initialdt);
#endif /* TRANSFER */

int TurbulenceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         int SetBaryonFields);

int DrivenFlowInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         int SetBaryonFields);

int Collapse3DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int Collapse1DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int MHD1DTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int MHD1DTestWavesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData);
int MHD2DTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                        int SetBaryonFields);
int MHD3DTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int CollapseMHD3DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData, int SetBaryonFields);
int MHDTurbulenceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData, int SetBaryonFields);
int MHDDecayingRandomFieldInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                     TopGridData &MetaData, int SetBaryonFields);
int MolecularCloudInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData, int SetBaryonFields);
int GalaxyDiskInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int AGNDiskInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData);
int FreeExpansionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData);

int PoissonSolverTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData);

int MHDBlastInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                       ExternalBoundary &Exterior);
int MHDOrszagTangInit(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                      ExternalBoundary &Exterior);
int MHDLoopInit(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                ExternalBoundary &Exterior);

void PrintMemoryUsage(const char *str);

// Character strings

char outfilename[] = "amr.out";

// Purpose:
//   Top-level cold-start simulation driver invoked before time stepping.
//   Reads the parameter file, builds the root grid and ExternalBoundary,
//   dispatches the ProblemType initializer, partitions the hierarchy across
//   MPI ranks, runs second-pass ParallelRootGridIO/split-grid initializers,
//   and opens optional streaming movie outputs.
//
// Key Invariants & Conventions:
//   - Restart-style problems (ProblemType 40 and 51) construct their own
//     TopGrid, so rank checks, ghost-zone padding, and PrepareGrid are
//     skipped for those IDs. MetaData.TopGridDims is temporarily padded by
//     2 * NumberOfGhostZones (when > 1) for PrepareGrid and restored after.
//   - EnsureParticleAttributeCountForStarMethods runs after parameter
//     parsing and before problem initialization so allocated star attribute
//     slots match active star-formation/feedback methods.
//   - StopCycle without StopTime sets StopTime = huge_number.
//     MinimumMassForRefinement[i] defaults to MinimumOverDensityForRefinement
//     multiplied by the root-grid cell volume.
//   - Legacy Zeus_Hydro setups convert TotalEnergy to internal energy
//     except for listed ProblemType values that already store internal energy.
//   - Second-pass initializers (ProblemType 30, 50, 59, 60, 106, 192, 201,
//     202, 203, 210) execute after CommunicationPartitionGrid so each rank
//     populates only its local subgrids.
//
// Algorithm Steps:
//   Step 1: Open parameter/output files, apply defaults, parse parameters,
//           and finalize star attribute count and refine-region bounds.
//   Step 2: Validate and construct TopGrid (skipped for ProblemType 40/51).
//   Step 3: Dispatch the ProblemType initializer and validate stop criteria
//           and baryon-field capacity (MAX_NUMBER_OF_BARYON_FIELDS).
//   Step 4: Prepare ExternalBoundary, fill undefined dump/libyt timestamps,
//           convert Zeus energy, set MinimumMassForRefinement, create tracer
//           particles, and write amr.out.
//   Step 5: Partition initial grid(s) across MPI ranks and run second-pass
//           ParallelRootGridIO or split-grid re-initializers.
//   Step 6: Synchronize ranks, close files, broadcast root particle count,
//           clear FirstTimestepAfterRestart, and initialize movie files.
//
// MPI / OpenMP / GPU & Preconditions:
//   Host-only collective routine called by all MPI ranks. Every rank reads
//   filename, while OutputLog truncation and amr.out I/O execute strictly
//   on ROOT_PROCESSOR. CommunicationBarrier and CommunicationBroadcastValue
//   synchronize state and MetaData.NumberOfParticles before exit.
int InitializeNew(char *filename, HierarchyEntry &TopGrid, TopGridData &MetaData,
                  ExternalBoundary &Exterior, Real *Initialdt) {
  // Declarations

  FILE *fptr = NULL, *BCfptr = NULL, *Outfptr = NULL;
  int dim, i;

  // Step 1: Open parameter/output files, load defaults, parse parameters,
  // and finalize star attribute count and refine-region bounds.

  if ((fptr = fopen(filename, "r")) == NULL) {
    ENZO_FAIL("Error opening parameter file.");
  }

  // Clear OutputLog

  FILE *sptr;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    sptr = fopen("OutputLog", "w");
    fclose(sptr);
  }

  // Open output file

  if (MyProcessorNumber == ROOT_PROCESSOR)
    if ((Outfptr = fopen(outfilename, "w")) == NULL) {
      ENZO_VFAIL("Error opening parameter output file {}\n", outfilename)
    }

  // set the default MetaData values

  SetDefaultGlobalValues(MetaData);

  // Read the MetaData/global values from the Parameter file

  if (ReadParameterFile(fptr, MetaData, Initialdt) == FAIL) {
    ENZO_FAIL("Error in ReadParameterFile.");
  }

  // Set the number of particle attributes, if left unset
  enzo::star::EnsureParticleAttributeCountForStarMethods(/*set_default_when_unset=*/true);

  // Give unset parameters their default values

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    if (RefineRegionLeftEdge[dim] == FLOAT_UNDEFINED)
      RefineRegionLeftEdge[dim] = DomainLeftEdge[dim];
    if (RefineRegionRightEdge[dim] == FLOAT_UNDEFINED)
      RefineRegionRightEdge[dim] = DomainRightEdge[dim];
  }

  // Step 2: Validate and construct TopGrid (restart problems 40 and 51
  // construct their own TopGrid and skip this block).

  if (ProblemType != 40 && ProblemType != 51) {
    // Error check the rank
    //printf("This should only run if not a restart!");

    if (MetaData.TopGridRank < 0 || MetaData.TopGridRank > 3) {
      ENZO_VFAIL("TopGridRank = {} ill defined.\n", MetaData.TopGridRank)
    }

    // Error check the dimensions and at the same time add ghost zones

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      if (MetaData.TopGridDims[dim] < 1 || MetaData.TopGridDims[dim] > 8192) {
        ENZO_VFAIL("TopGridDims[{}] = {} ill defined.\n", dim, MetaData.TopGridDims[dim])
      }
      MetaData.TopGridDims[dim] =
          (MetaData.TopGridDims[dim] > 1) ? MetaData.TopGridDims[dim] + 2 * NumberOfGhostZones : 1;
    }

    // Create the top grid, prepare it, set the time and parameters

    TopGrid.GridData = new grid;

    TopGrid.GridData->PrepareGrid(MetaData.TopGridRank, MetaData.TopGridDims, DomainLeftEdge,
                                  DomainRightEdge, MetaData.NumberOfParticles);
    TopGrid.GridData->SetTime(MetaData.Time);
    TopGrid.GridData->SetHydroParameters(
        MetaData.CourantSafetyNumber, MetaData.PPMFlatteningParameter,
        MetaData.PPMDiffusionParameter, MetaData.PPMSteepeningParameter);
    TopGrid.GridData->SetGravityParameters(MetaData.GravityBoundary);

    // Repair TopGridDims (subtract ghost zones added earlier)

    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      MetaData.TopGridDims[dim] = enzo::max(MetaData.TopGridDims[dim] - 2 * NumberOfGhostZones, 1);

    // Set TopGrid Hierarchy Entry

    TopGrid.NextGridThisLevel = NULL;  // always true
    TopGrid.ParentGrid = NULL;         // always true
    TopGrid.NextGridNextLevel = NULL;  // can be reset by initializer

  }  // end: if (ProblemType != 40 && ProblemType !=51)

  // Step 3: Dispatch ProblemType initializer, then validate stop criteria
  // and baryon-field capacity before preparing ExternalBoundary.

  PrintMemoryUsage("Call problem init");

  if (ProblemType == 0) {
    ENZO_FAIL("No problem specified.");
  }

  int ret = INT_UNDEFINED;

  if (debug)
    enzo::print("InitializeNew: Starting problem initialization.\n");

  // 1) Shocktube problem

  if (ProblemType == 1)
    ret = HydroShockTubesInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 2) Wave pool

  if (ProblemType == 2)
    ret = WavePoolInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 3) Shock pool

  if (ProblemType == 3)
    ret = ShockPoolInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 4) Double Mach reflection

  if (ProblemType == 4)
    ret = DoubleMachInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

  // 5) ShockInABox

  if (ProblemType == 5)
    ret = ShockInABoxInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

  // 6) Implosion

  if (ProblemType == 6)
    ret = ImplosionInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 7) SedovBlast

  if (ProblemType == 7)
    ret = SedovBlastInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 8) KH Instability

  if (ProblemType == 8)
    ret = KHInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 9) 2D/3D Noh Problem

  if (ProblemType == 9)
    ret = NohInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 10) RotatingCylinder

  if (ProblemType == 10)
    ret = RotatingCylinderInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 11) RadiatingShock

  if (ProblemType == 11)
    ret = RadiatingShockInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 12) Free expansion blast wave
  if (ProblemType == 12)
    ret = FreeExpansionInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 13) RotatingDisk
  if (ProblemType == 13)
    ret = RotatingDiskInitialize(fptr, Outfptr, TopGrid, MetaData);

  if (ProblemType == 14)
    ret = RotatingSphereInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 15) 2D Four-Quadrant Riemann Problem

  if (ProblemType == 15)
    ret = Riemann2DInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 20) Zeldovich Pancake

  if (ProblemType == 20)
    ret = ZeldovichPancakeInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 21) 1D Pressureless collapse

  if (ProblemType == 21)
    ret = PressurelessCollapseInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 22) Adiabatic expansion

  if (ProblemType == 22)
    ret = AdiabaticExpansionInitialize(fptr, Outfptr, TopGrid);

  // 23) GravityTest

  if (ProblemType == 23)
    ret = TestGravityInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 24) Spherical Infall

  if (ProblemType == 24)
    ret = SphericalInfallInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 25) TestGravitySphere

  if (ProblemType == 25)
    ret = TestGravitySphereInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 26) GravityEquilibriumTest

  if (ProblemType == 26)
    ret = GravityEquilibriumTestInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 27) CollapseTest

  if (ProblemType == 27)
    ret = CollapseTestInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

  // 28) TestGravityMotion

  if (ProblemType == 28)
    ret = TestGravityMotion(fptr, Outfptr, TopGrid, MetaData);

  // 29) TestOrbit
  if (ProblemType == 29)
    ret = TestOrbitInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 30) Cosmology Simulation

  if (ProblemType == 30) {
    if (PartitionNestedGrids || QuantumPressure) {
      ret = NestedCosmologySimulationInitialize(fptr, Outfptr, TopGrid, MetaData);
    } else {
      ret = CosmologySimulationInitialize(fptr, Outfptr, TopGrid, MetaData);
    }
  }

  // 31) GalaxySimulation
  if (ProblemType == 31)
    ret = GalaxySimulationInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

  // 35) Shearing Box Simulation
  if (ProblemType == 35)
    ret = ShearingBoxInitialize(fptr, Outfptr, TopGrid, MetaData);
  if (ProblemType == 36)
    ret = ShearingBox2DInitialize(fptr, Outfptr, TopGrid, MetaData);
  if (ProblemType == 37)
    ret = ShearingBoxStratifiedInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 40) Supernova Explosion from restart

  if (ProblemType == 40)
    ret = SupernovaRestartInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

  // 50) Photon Test

#ifdef TRANSFER
  if (ProblemType == 50)
    ret = PhotonTestInitialize(fptr, Outfptr, TopGrid, MetaData);
#endif /* TRANSFER */

  // 51) PhotonTestRestart
#ifdef TRANSFER
  if (ProblemType == 51)
    ret = PhotonTestRestartInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);
#endif /* TRANSFER */

  // Turbulence in a box with StochasticForcing
  if (ProblemType == 59)
    ret = DrivenFlowInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 60) Turbulence Simulation.

  if (ProblemType == 60)
    ret = TurbulenceSimulationInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 61) Protostellar Collapse
  if (ProblemType == 61)
    ret = ProtostellarCollapseInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 62) Cooling test problem
  if (ProblemType == 62)
    ret = CoolingTestInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 63) 1-zone free-fall test problem
  if (ProblemType == 63)
    ret = OneZoneFreefallTestInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 70) Conduction test problem with hydro disabled
  // 71) Conduction test problem with hydro turned on
  if (ProblemType == 70 || ProblemType == 71)
    ret = ConductionTestInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 72) Conduction bubble test problem
  if (ProblemType == 72)
    ret = ConductionBubbleInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 73) Conducting cloud test problem
  if (ProblemType == 73)
    ret = ConductionCloudInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 80) Explosion in a stratified medium
  if (ProblemType == 80)
    ret = StratifiedMediumExplosionInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 90) Test a star particle explosion
  if (ProblemType == 90)
    ret = TestStarParticleInitialize(fptr, Outfptr, TopGrid, MetaData, Initialdt);

  /* 101) 3D Collapse */
  if (ProblemType == 101) {
    ret = Collapse3DInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 102) 1D Spherical Collapse */
  if (ProblemType == 102) {
    ret = Collapse1DInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 103) MHD Orszag-Tang vortex */
  if (ProblemType == 103)  //This doesn't actually need all those arguments
    ret = MHDOrszagTangInit(fptr, Outfptr, TopGrid, MetaData, Exterior);
  if (ProblemType == 104)
    ret = MHDLoopInit(fptr, Outfptr, TopGrid, MetaData, Exterior);

  /* 106) Hydro and MHD Turbulence problems/Star Formation */
  if (ProblemType == 106) {
    ret = TurbulenceInitialize(fptr, Outfptr, TopGrid, MetaData, 0);
  }

  // 107) Put Sink from restart

  if (ProblemType == 107)
    ret = PutSinkRestartInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

  // 108) Cluster cooling flow
  if (ProblemType == 108) {
    ret = ClusterInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);
  }

  // 190) FDM: Fuzzy dark matter
  if (ProblemType == 190) {
    ret = LightBosonInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  // 191) FDM collapse
  if (ProblemType == 191) {
    ret = FDMCollapseInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  // 192) FDM collapse
  if (ProblemType == 192) {
    ret = ParallelFDMCollapseInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 200) 1D MHD Test */
  if (ProblemType == 200) {
    ret = MHD1DTestInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 201) 2D MHD Test */
  if (ProblemType == 201) {
    ret = MHD2DTestInitialize(fptr, Outfptr, TopGrid, MetaData, 0);
  }

  /* 202) 3D MHD Collapse */
  if (ProblemType == 202) {
    ret = CollapseMHD3DInitialize(fptr, Outfptr, TopGrid, MetaData, 0);
  }

  /* 203) MHD Turbulence Collapse */
  if (ProblemType == 203) {
    ret = MHDTurbulenceInitialize(fptr, Outfptr, TopGrid, MetaData, 0);
  }

  /* 204) 3D MHD Test */
  if (ProblemType == 204) {
    ret = MHD3DTestInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 207) Galaxy Disk */
  if (ProblemType == 207) {
    ret = GalaxyDiskInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 208) AGN Disk */
  if (ProblemType == 208) {
    ret = AGNDiskInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 209) MHD 1D Waves */
  if (ProblemType == 209) {
    ret = MHD1DTestWavesInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* 210) MHD Decaying random magnetic fields */
  if (ProblemType == 210) {
    ret = MHDDecayingRandomFieldInitialize(fptr, Outfptr, TopGrid, MetaData, 0);
  }

  // 250 ) Cosmic Ray Shocktube Problem
  if (ProblemType == 250) {
    ret = CRShockTubesInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  // 251 ) Cosmic Ray Transport Test
  if (ProblemType == 251) {
    ret = CRTransportTestInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

  /* ???? */
  if (ProblemType == 300) {
    ret = PoissonSolverTestInitialize(fptr, Outfptr, TopGrid, MetaData);
  }

#ifdef TRANSFER
  // 400) Radiation-Hydrodynamics test 1 -- constant fields
  if ((ProblemType == 400) || (ProblemType == 416))
    ret = RadHydroConstTestInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 401) Radiation-Hydrodynamics test 2 -- stream test
  if (ProblemType == 401)
    ret = RadHydroStreamTestInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 402) Radiation-Hydrodynamics test 3 -- pulse test
  if (ProblemType == 402)
    ret = RadHydroPulseTestInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 403) Radiation-Hydrodynamics test 4 -- grey Marshak test
  if (ProblemType == 403)
    ret = RadHydroGreyMarshakWaveInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 404/405) Radiation-Hydrodynamics test 5 -- radiating shock test
  if ((ProblemType == 404) || (ProblemType == 405))
    ret = RadHydroRadShockInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 410/411) Radiation-Hydrodynamics tests 10 & 11 -- HI ionization (static)
  if ((ProblemType == 410) || (ProblemType == 411))
    ret = RHIonizationTestInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 412) Radiation-Hydrodynamics test 12 -- HI ionization of a clump
  if (ProblemType == 412)
    ret = RHIonizationClumpInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 413) Radiation-Hydrodynamics test 13 -- HI ionization of a steep region
  if (ProblemType == 413)
    ret = RHIonizationSteepInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 414/415) Radiation-Hydrodynamics tests 14 & 15 -- Cosmological HI ioniz.
  if ((ProblemType == 414) || (ProblemType == 415))
    ret = CosmoIonizationInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  // 450-452) Free-streaming radiation tests
  if ((ProblemType == 450) || (ProblemType == 451) || (ProblemType == 452))
    ret = FSMultiSourceInitialize(fptr, Outfptr, TopGrid, MetaData, 0);
#endif /* TRANSFER */

  // 500) MHD blast initializer (many variants included here)
  if (ProblemType == 500)
    ret = MHDBlastInitialize(fptr, Outfptr, TopGrid, MetaData, Exterior);

#ifdef NEW_PROBLEM_TYPES
  if (ProblemType == -978) {
    /*CurrentProblemType = get_problem_types()[ProblemTypeName];*/
    CurrentProblemType = select_problem_type(ProblemTypeName);
    ret = CurrentProblemType->InitializeSimulation(fptr, Outfptr, TopGrid, MetaData);
  }
#endif

// Insert new problem intializer here...

// 252) Test a star particle explosion
#ifdef TRANSFER
  if (ProblemType == 252)
    ret = TestRadiatingStarParticleInitialize(fptr, Outfptr, TopGrid, MetaData, Initialdt);
#endif /* TRANSFER */

  // 260) Chemical evolution and individual-star feedback test
  if (ProblemType == 260)
    ret = ChemicalEvolutionTestInitialize(fptr, Outfptr, TopGrid, MetaData);

  // 261) Turbulent rotating/magnetized molecular cloud (MakeCloud / Pasta AMR port)
  if (ProblemType == 261)
    ret = MolecularCloudInitialize(fptr, Outfptr, TopGrid, MetaData, 0);

  if (ret == INT_UNDEFINED) {
    ENZO_VFAIL("Problem Type {} undefined.\n", ProblemType)
  }

  if (ret == FAIL) {
    ENZO_FAIL("Error in problem initialization.");
  }

  /* Do some error checking */

  if (MetaData.StopTime == FLOAT_UNDEFINED && MetaData.StopCycle == INT_UNDEFINED)
    ENZO_FAIL("StopTime nor StopCycle ever set.");
  if (MetaData.StopCycle != INT_UNDEFINED && MetaData.StopTime == FLOAT_UNDEFINED)
    MetaData.StopTime = huge_number;

  int nFields = TopGrid.GridData->ReturnNumberOfBaryonFields();
  if (nFields >= MAX_NUMBER_OF_BARYON_FIELDS) {
    int ft_tmp[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    const int n_copy =
        (nFields <= MAX_NUMBER_OF_BARYON_FIELDS) ? nFields : MAX_NUMBER_OF_BARYON_FIELDS;
    if (nFields <= MAX_NUMBER_OF_BARYON_FIELDS) {
      TopGrid.GridData->ReturnFieldType(ft_tmp);
    }
    enzo::chem::ValidateBaryonFieldCapacity(nFields, ft_tmp, n_copy, "InitializeNew");
  }

  PrintMemoryUsage("1st Initialization done");

  if (debug)
    enzo::print("Initialize Exterior\n");

  // Step 4: Initialize ExternalBoundary (unless already prepared by the
  // problem initializer), timestamps, Zeus energy, refinement masses,
  // tracer particles, and amr.out.

  if (Exterior.AmIPrepared() == FALSE) {
    Exterior.Prepare(TopGrid.GridData);  // set rank and dims

    if (MetaData.BoundaryConditionName != NULL) {
      if ((BCfptr = fopen(MetaData.BoundaryConditionName, "r")) == NULL) {
        ENZO_VFAIL("Error opening BC file: {}\n", MetaData.BoundaryConditionName)
      }

      enzo::print(stderr, "Opened BC file mode r\n");

      if (Exterior.ReadExternalBoundary(BCfptr) == FAIL) {
        ENZO_FAIL("Error in ReadExternalBoundary.");
      }
      fclose(BCfptr);
    } else {
      if (debug)
        enzo::print(stderr, "InitializeExternalBoundaryFace\n");

      SimpleConstantBoundary = TRUE;

      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        if (MetaData.LeftFaceBoundaryCondition[dim] != periodic ||
            MetaData.RightFaceBoundaryCondition[dim] != periodic) {
          SimpleConstantBoundary = FALSE;
        }
      }

      if (debug) {
        if (SimpleConstantBoundary) {
          enzo::print(stderr, "SimpleConstantBoundary TRUE\n");
        } else {
          enzo::print(stderr, "SimpleConstantBoundary FALSE\n");
        }
      }

      Real Dummy[MAX_NUMBER_OF_BARYON_FIELDS];
      for (int fieldIndex = 0; fieldIndex < TopGrid.GridData->ReturnNumberOfBaryonFields();
           fieldIndex++) {
        Dummy[fieldIndex] = 0.0;
      }
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        if (Exterior.InitializeExternalBoundaryFace(dim, MetaData.LeftFaceBoundaryCondition[dim],
                                                    MetaData.RightFaceBoundaryCondition[dim], Dummy,
                                                    Dummy) == FAIL) {
          ENZO_FAIL("Error in InitializeExternalBoundaryFace.");
        }

      // Initialize particle boundary conditions

      Exterior.InitializeExternalBoundaryParticles(MetaData.ParticleBoundaryType);

    }  // end: if (MetaData.BoundaryConditionName != NULL)

  }  // end of set Exterior

  PrintMemoryUsage("Exterior set");

  if (debug) {
    enzo::print(stderr, "End of set exterior\n");
  }

  // Set values that were left undefined (above)

  if (MetaData.TimeLastDataDump == FLOAT_UNDEFINED)
    MetaData.TimeLastDataDump = MetaData.Time - MetaData.dtDataDump * 1.00001;
#ifdef USE_LIBYT
  if (TimeLastLibytCall == FLOAT_UNDEFINED) {
    TimeLastLibytCall = MetaData.Time - dtLibytCall * 1.00001;
  }
#endif

  if (MetaData.TimeLastTracerParticleDump == FLOAT_UNDEFINED)
    MetaData.TimeLastTracerParticleDump = MetaData.Time - MetaData.dtTracerParticleDump;

  if (MetaData.CycleLastDataDump == INT_UNDEFINED)
    MetaData.CycleLastDataDump = MetaData.CycleNumber - MetaData.CycleSkipDataDump;

  // Make changes required for Zeus solver, and turn the TotalEnergy
  // variable (should be renamed just Energy) into GasEnergy

  if (enzo::hydro::is_active(HydroMethod) && HydroMethod == Zeus_Hydro &&
      ProblemType != 10 &&  // BWO (Rotating cylinder)
      ProblemType != 11 &&  // BWO (radiating shock)
      ProblemType != 13 &&  // BWO (Rotating Sphere)
      ProblemType != 15 &&  // 2D Four-Quadrant Riemann Problem
      ProblemType != 20 && ProblemType != 27 && ProblemType != 30 &&
      ProblemType != 31 &&                        // BWO (isolated galaxies)
      ProblemType != 60 && ProblemType != 106 &&  //AK
      ProblemType != 108 &&                       //Yuan (Cluster)
      ProblemType != 261)
    ConvertTotalEnergyToGasEnergy(&TopGrid);

  // If using StarParticles, set the number to zero
  // (assuming it hasn't already been set)
  if (NumberOfStarParticles != 0 && ProblemType != 252 && ProblemType != 260 && ProblemType != 261)
    if (StarParticleCreation || StarParticleFeedback)
      NumberOfStarParticles = 0;

  // Convert minimum initial overdensity for refinement to mass
  // (unless MinimumMass itself was actually set)

  for (i = 0; i < MAX_FLAGGING_METHODS; i++)
    if (MinimumMassForRefinement[i] == FLOAT_UNDEFINED) {
      MinimumMassForRefinement[i] = MinimumOverDensityForRefinement[i];
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        MinimumMassForRefinement[i] *=
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
    }

  // Check for the creation of tracer particles
  // Tracer particles will not be created at this point if ||rgio in ON

  if (TracerParticleCreation(fptr, TopGrid, MetaData) == FAIL) {
    ENZO_FAIL("Error in TracerParticleCreation");
  }

  // Write the MetaData/global values to the Parameter file

  if (MyProcessorNumber == ROOT_PROCESSOR)
    if (WriteParameterFile(Outfptr, MetaData) == FAIL) {
      ENZO_FAIL("Error in WriteParameterFile.");
    }

  if (debug)
    enzo::print("InitializeNew: Initial grid hierarchy set\n");

  // Step 5: Walk and partition initial grid(s) across MPI ranks, then run
  // second-pass ParallelRootGridIO or split-grid re-initializers.

  HierarchyEntry *CurrentGrid;
  int gridcounter = 0;

  CurrentGrid = &TopGrid;

  while (CurrentGrid != NULL) {
    if (debug)
      enzo::print("InitializeNew: Partition Initial Grid {}\n", gridcounter);

    if (CurrentGrid->NextGridThisLevel == NULL)
      CommunicationPartitionGrid(CurrentGrid, gridcounter);

    gridcounter++;

    if (PartitionNestedGrids)
      CurrentGrid = CurrentGrid->NextGridNextLevel;
    else
      CurrentGrid = NULL;
  }

  // For problem 30, using ParallelGridIO,
  // read in data only after partitioning the grid

  if (debug)
    if (ParallelRootGridIO == TRUE && ProblemType == 30) {
      if (PartitionNestedGrids) {
        enzo::print("InitializeNew: Re-initialize NestedCosmologySimulation\n");
      } else {
        enzo::print("InitializeNew: Re-initialize CosmologySimulation\n");
      }
    }

  PrintMemoryUsage("Before 2nd pass");

  if (ParallelRootGridIO == TRUE && ProblemType == 30) {
    if (PartitionNestedGrids) {
      if (NestedCosmologySimulationReInitialize(&TopGrid, MetaData) == FAIL) {
        ENZO_FAIL("Error in NestedCosmologySimulationReInitialize.");
      }
    } else {
      if (CosmologySimulationReInitialize(&TopGrid, MetaData) == FAIL) {
        ENZO_FAIL("Error in CosmologySimulationReInitialize.");
      }
    }
  }

  // For PhotonTest, using ParallelGridIO, initialize data only after
  // partitioning grid.  Last argument tells it it's the 2nd pass.

#ifdef TRANSFER
  if (ParallelRootGridIO == TRUE && ProblemType == 50)
    if (PhotonTestInitialize(fptr, Outfptr, TopGrid, MetaData, true) == FAIL)
      ENZO_FAIL("Error in PhotonTestInitialize(2nd pass).");
#endif

  PrintMemoryUsage("After 2nd pass");

  if (ProblemType == 59)
    if (DrivenFlowInitialize(fptr, Outfptr, TopGrid, MetaData, 1) == FAIL)
      ENZO_FAIL("Error in DrivenFlowInitialize with SetBaryons");

  // For problem 60, using ParallelGridIO, read in data only after
  // partitioning grid.

  if (ParallelRootGridIO == TRUE && ProblemType == 60)
    if (TurbulenceSimulationReInitialize(&TopGrid, MetaData) == FAIL)
      ENZO_FAIL("Error in TurbulenceSimulationReInitialize.");

  if (ProblemType == 106) {
    if (TurbulenceInitialize(fptr, Outfptr, TopGrid, MetaData, 1) == FAIL) {
      ENZO_FAIL("Error in TurbulenceReInitialize.\n");
    }
    //  if (HydroMethod == Zeus_Hydro) ConvertTotalEnergyToGasEnergy(&TopGrid);
  }

  if (ParallelRootGridIO == TRUE && ProblemType == 192) {
    if (ParallelFDMCollapseReInitialize(&TopGrid, MetaData) == FAIL)
      ENZO_FAIL("Error in ParallelFDMCollapseReInitialize.");
  }

  if (ProblemType == 201) {
    if (MHD2DTestInitialize(fptr, Outfptr, TopGrid, MetaData, 1) == FAIL) {
      ENZO_FAIL("Error in MHD2DTestReInitialize.\n");
    }
  }

  if (ProblemType == 202) {
    CollapseMHD3DInitialize(fptr, Outfptr, TopGrid, MetaData, 1);
  }

  // For ProblemType 203 (MHD Turbulence Simulation we only initialize the data
  // once the topgrid has been split.
  if (ProblemType == 203)
    if (MHDTurbulenceInitialize(fptr, Outfptr, TopGrid, MetaData, 1) == FAIL) {
      ENZO_FAIL("Error in MHDTurbulenceReInitialize.\n");
    }

  // initialize the data once the topgrid has been split.
  if (ProblemType == 210)
    if (MHDDecayingRandomFieldInitialize(fptr, Outfptr, TopGrid, MetaData, 1) == FAIL) {
      ENZO_FAIL("Error in MHDDecayingRandomField ReInitialize.\n");
    }

  if (ProblemType == 261) {
    rewind(fptr);
    if (MolecularCloudInitialize(fptr, Outfptr, TopGrid, MetaData, 1) == FAIL) {
      ENZO_FAIL("Error in MolecularCloudInitialize (2nd pass).\n");
    }
  }

  CommunicationBarrier();

  // Step 6: Close parameter files after barrier, broadcast root particle
  // count, clear FirstTimestepAfterRestart, and initialize movie files.

  fclose(fptr);

  if (MyProcessorNumber == ROOT_PROCESSOR)
    fclose(Outfptr);

  PrintMemoryUsage("Exit X_Init");

  // 2006-12-11 Skory bug fix for star particle miscounts
  // Added the following line:

  CommunicationBroadcastValue(&MetaData.NumberOfParticles, ROOT_PROCESSOR);

  MetaData.FirstTimestepAfterRestart = FALSE;

  if (debug)
    enzo::print("InitializeNew: Finished problem initialization.\n");

  /* If requested, initialize streaming data files. */

  InitializeMovieFile(MetaData, TopGrid);

  return SUCCESS;
}

void ConvertTotalEnergyToGasEnergy(HierarchyEntry *Grid) {
  if (Grid != NULL) {
    Grid->GridData->ConvertTotalEnergyToGasEnergy();
    ConvertTotalEnergyToGasEnergy(Grid->NextGridThisLevel);
    ConvertTotalEnergyToGasEnergy(Grid->NextGridNextLevel);
  }
}
