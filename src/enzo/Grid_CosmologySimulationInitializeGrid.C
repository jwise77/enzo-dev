/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A COSMOLOGY SIMULATION)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/  date:       September 2004
/  modified2:  Unified CosmologySimulationInitializeGrid and
/              NestedCosmologySimulationInitializeGrid with shared HDF5
/              Ring/BitMask/Serial particle helpers.
/
/  PURPOSE:
/    Initializes baryon fields and particles for both standard and
/    partitioned nested cosmology simulations.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <assert.h>
#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "fortran.def"
#include "flowdefs.h"
#include "error.h"
#include "CommunicationUtilities.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoChemicalRegistry.h"
#include "EnzoTableBroadcast.h"
#include "InitsReadFile.h"

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

#define DEFAULT_MU 0.6
#define DENSITY_FLOOR 0.01

int Enzo_Dims_create(int nnodes, int ndims, int *dims);

namespace {

// Read one component slab [component, 0..num_particles-1] from a 2D pre-sorted Ring HDF5
// dataset shaped [n_components, num_particles] into caller-allocated out_buf (length >=
// num_particles). Inputs fname, component, n_components, and num_particles are in dataset
// element units; when num_particles == 0, a 1-element dummy dataspace keeps HDF5 hyperslab
// calls valid while skipping H5Dread. Host-only serial HDF5 read per owning rank; logs when
// io_log != 0.
template <typename FileBufT>
void ReadRingParticleSlab(const char *fname, int component, int n_components, int num_particles,
                          FileBufT *out_buf, FILE *log_fptr, int io_log, bool log_open_stderr) {
  const herr_t h5_error = -1;
  const hsize_t count = (num_particles > 0) ? (hsize_t)num_particles : 1;

  hsize_t Slab_Dims[2] = {(hsize_t)n_components, count};
  hsize_t mem_stride = 1, mem_count = count, mem_offset = 0;
  hsize_t slab_stride[2] = {1, 1};
  hsize_t slab_count[2] = {1, count};
  hsize_t slab_offset[2] = {(hsize_t)component, 0};

  hid_t mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Screate mem_dsp_id: {}\n", mem_dsp_id);
  if (mem_dsp_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  herr_t h5_status =
      H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Sselect mem slab: {}\n", h5_status);
  if (h5_status == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  // Map the target 2D file row [component, 0..count-1] onto a contiguous 1D memory buffer.
  hid_t file_dsp_id = H5Screate_simple((std::int32_t)2, Slab_Dims, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
  if (file_dsp_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  h5_status =
      H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride, slab_count, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
  if (h5_status == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  // Open the rank-local Ring file read-only, read the slab if non-empty, and release handles.
  hid_t file_id = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (log_open_stderr)
    enzo::print(stderr, "H5Fopen {} on proc {} status {}\n", fname, MyProcessorNumber, file_id);
  if (io_log)
    enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
  if (file_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  hid_t dset_id = H5Dopen(file_id, fname);
  if (io_log)
    enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
  if (dset_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  if (num_particles > 0) {
    h5_status = H5Dread(dset_id, enzo::hdf5_mem_type<FileBufT>(), mem_dsp_id, file_dsp_id,
                        H5P_DEFAULT, (void *)out_buf);
    if (io_log)
      enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }
  }

  if (H5Dclose(dset_id) == h5_error || H5Sclose(mem_dsp_id) == h5_error ||
      H5Sclose(file_dsp_id) == h5_error || H5Fclose(file_id) == h5_error) {
    ENZO_FAIL("IO Problem");
  }
}

// Read a contiguous slice [offset, offset + count) of component `part` from an unsorted 1D
// Inits HDF5 particle dataset shaped [Component_Rank, Dimensions[0]] into out_buf. Reads Rank,
// Dimensions, Component_Rank, and Component_Size metadata on each call. Host-only read-only
// HDF5 access called independently per owning rank; logs to log_fptr when io_log != 0.
template <typename FileBufT>
void ReadUnsortedParticleSlice(const char *fname, int part, int offset, int count,
                               FileBufT *out_buf, FILE *log_fptr, int io_log) {
  const herr_t h5_error = -1;

  if (io_log)
    enzo::print(log_fptr, "H5Fopen with Name = {}\n", fname);
  hid_t file_id = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  if (io_log)
    enzo::print(log_fptr, "H5Dopen with Name = {}\n", fname);
  hid_t dset_id = H5Dopen(file_id, fname);
  if (dset_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  int component_rank_attr = 0;
  int component_size_attr = 0;
  int field_rank_attr = 0;
  int field_dims_attr[3] = {0, 0, 0};

  ReadAttribute(dset_id, &component_rank_attr, "Component_Rank", log_fptr, io_log);
  ReadAttribute(dset_id, &component_size_attr, "Component_Size", log_fptr, io_log);
  ReadAttribute(dset_id, &field_rank_attr, "Rank", log_fptr, io_log);
  ReadAttribute(dset_id, field_dims_attr, "Dimensions", log_fptr, io_log);

  // Select 1D memory buffer and 2D file slice [part, offset..offset+count-1] for read.
  hsize_t xfer_size = (hsize_t)count;
  hsize_t Slab_Dims[2] = {(hsize_t)component_rank_attr, (hsize_t)field_dims_attr[0]};
  hsize_t slab_offset[2] = {(hsize_t)part, (hsize_t)offset};
  hsize_t slab_stride[2] = {1, 1};
  hsize_t slab_count[2] = {1, xfer_size};
  hsize_t slab_block[2] = {1, 1};

  hsize_t mem_stride = 1, mem_count = xfer_size, mem_offset = 0, mem_block = 1;

  hid_t mem_dsp_id = H5Screate_simple((std::int32_t)1, &xfer_size, NULL);
  if (mem_dsp_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }
  if (H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count,
                          &mem_block) == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  hid_t file_dsp_id = H5Screate_simple((std::int32_t)(field_rank_attr + 1), Slab_Dims, NULL);
  if (file_dsp_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }
  if (H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride, slab_count,
                          slab_block) == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  // Transfer slice using FileBufT's HDF5 memory type and close all HDF5 identifiers.
  if (H5Dread(dset_id, enzo::hdf5_mem_type<FileBufT>(), mem_dsp_id, file_dsp_id, H5P_DEFAULT,
              (void *)out_buf) == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  if (H5Sclose(mem_dsp_id) == h5_error || H5Sclose(file_dsp_id) == h5_error ||
      H5Dclose(dset_id) == h5_error || H5Fclose(file_id) == h5_error) {
    ENZO_FAIL("IO Problem");
  }
}

}  // namespace

// Purpose:
//   Unified initializer for standard and partitioned nested cosmology grids
//   (CosmologySimulationInitializeGrid and NestedCosmologySimulationInitializeGrid). Registers
//   baryon field schemas, optionally reads Inits HDF5 baryon fields and initial conditions on
//   the owning MPI rank, initializes multi-species chemistry, metals, MHD fields, and energy,
//   and loads or generates dark-matter/baryon initial-condition particles.
//
// Physics, Units, & Conventions:
//   Baryon densities, velocities, energies, and B-fields use Enzo code units evaluated at
//   InitialTimeInCodeUnits, with temperatures in K converted via GetUnits(). Read baryon
//   density is floored at DENSITY_FLOOR (0.01 code units). Initial HII/H2I species follow
//   legacy freeze-out scalings in sqrt(OmegaMatterNow) / (OmegaBaryonNow * HubbleConstantNow)
//   (plus OmegaMatterNow^1.5 and 301^5.1 normalization for H2I, and HDI factor 1.0 nested vs
//   0.75 standard); HeII/HeIII carry the factor of 4 atomic-mass convention, and electron
//   density enforces charge neutrality. StringKick is in km/s (scaled by 1e5 / VelocityUnits).
//   Without a total-energy file, thermal energy uses DEFAULT_MU = 0.6 and Gamma, adding
//   0.5*v^2 and MHD 0.5*B^2/rho for non-Zeus solvers; when total energy is given without gas
//   energy under DualEnergyFormalism, those terms are subtracted to recover internal energy.
//   Uniform particle mass defaults to OmegaCDMNow / OmegaMatterNow, scaled by 8 or 1/8 on
//   non-nested grids at 1:8 or 8:1 particle-to-cell ratios unless manually overridden.
//
// Algorithm Steps:
//   Step 1: Decide ReadData deferral, warn on serial >64-rank I/O, and compute grid Offset
//           (nested grids broadcast TopGrid/Dimensions metadata from MPI root).
//   Step 2: Build and apply standard or nested baryon field schema and bind slot indices.
//   Step 3: On the owning rank, allocate grids, read baryon fields, and set radiation,
//           chemistry, metals, tracers, string kick, MHD, energy, and shock-history fields.
//   Step 4: Load or initialize particles via Ring I/O (4a), unsorted BitMask chunk filtering
//           (4b), 3D/calculated-position helpers (4c), or serial/even-slice 1D reads (4d).
//   Step 5: Validate velocities and finalize uniform masses, attributes, types, and IDs.
//   Step 6: Broadcast NumberOfParticles on non-nested serial runs and synchronize OldTime.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Host-only routine (no OpenMP regions or GPU offloads). Field and particle reads run only
//   when ProcessorNumber == MyProcessorNumber and ReadData == TRUE; nested metadata attributes
//   are read solely on ROOT_PROCESSOR and broadcast via enzo::bcast_array. Ring layout
//   reverses Enzo_Dims_create axes to match Enzo [x,y,z] indexing. CurrentParticleNumber is
//   updated in place to keep ParticleNumber IDs unique across grids for each I/O mode.
int grid::CosmologySimulationInitializeGridImpl(
    bool is_nested, int InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
    Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
    char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
    char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
    char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
    char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
    char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
    char *CosmologySimulationParticleVelocityNames[],
    char *CosmologySimulationParticleDisplacementNames[], int CosmologySimulationSubgridsAreStatic,
    int TotalRefinement, Real CosmologySimulationInitialFractionHII,
    Real CosmologySimulationInitialFractionHeII, Real CosmologySimulationInitialFractionHeIII,
    Real CosmologySimulationInitialFractionHM, Real CosmologySimulationInitialFractionH2I,
    Real CosmologySimulationInitialFractionH2II, Real CosmologySimulationInitialFractionMetal,
    Real CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
    Real RadHydroRadiation,
#endif
    int UseMetallicityField, PINT &CurrentParticleNumber,
    int CosmologySimulationManuallySetParticleMassRatio,
    Real CosmologySimulationManualParticleMassRatio, int CosmologySimulationCalculatePositions,
    FLOAT SubDomainLeftEdge[], FLOAT SubDomainRightEdge[],
    Real CosmologySimulationInitialUniformBField[]) {
  int idim, dim, i, j, vel = 0, OneComponentPerFile = TRUE, ndim, level;
  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0, MetalNum = 0, MetalIaNum = 0;
#ifdef TRANSFER
  int EgNum = 0;
#endif
#ifdef EMISSIVITY
  int EtaNum = 0;
#endif
  int MachNum = 0, PSTempNum = 0, PSDenNum = 0;
  int ExtraField[2] = {0, 0};
  int ForbidNum = 0, iTE = 0, iGE = 0, iCRD = 0;
  [[maybe_unused]] int iden = 0, iBx = 0, iBy = 0, iBz = 0, iPhi = 0;
  int RePsiNum = 0, ImPsiNum = 0, FDMDensNum = 0;

  // Scratch pointers, HDF5 error sentinel, Inits segment metadata, and IO_LOG handle.
  Real *tempbuffer = NULL;
  int *int_tempbuffer = NULL;

  const herr_t h5_error = -1;
  int NSeg = 0, LSeg = 0;

  FILE *log_fptr = NULL;

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  if (NumberOfProcessors > 64) {
    const bool warn_serial =
        is_nested ? ((ParallelRootGridIO != TRUE) && (ParallelParticleIO != TRUE))
                  : ((ParallelRootGridIO != TRUE) ||
                     (ParallelParticleIO != TRUE && !CosmologySimulationCalculatePositions));
    if (warn_serial && MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr,
                  "WARNING: ParallelRootGridIO and ParallelParticleIO are recommended for > 64 "
                  "cpus to shrink data read-in time.");
    }
  }

  char pid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  if (io_log) {
    char logname[MAX_NAME_LENGTH];
    enzo::format_to_buf(logname, "CSlog.{}", pid);
    log_fptr = fopen(logname, "a");
    enzo::print(log_fptr, "\n");
    enzo::print(log_fptr, "CSIG ParallelRootGridIO = {}\n", ParallelRootGridIO);
    enzo::print(log_fptr, "Processor {}, Target processor {}\n", MyProcessorNumber,
                ProcessorNumber);
    enzo::print(log_fptr, "TotalRefinement = {}\n", TotalRefinement);
  }

  // Step 1: Decide ReadData deferral, warn on serial >64-rank I/O, and compute grid Offset.

  int ReadData = TRUE;
  int Offset[MAX_DIMENSION] = {0, 0, 0};

  if (is_nested) {
    if (ParallelRootGridIO == TRUE && TotalRefinement > 0)
      ReadData = FALSE;
  } else {
    if (ParallelRootGridIO == TRUE && TotalRefinement == 1)
      ReadData = FALSE;
  }

  if (io_log)
    enzo::print(log_fptr, "ReadData = {}\n", ReadData);

  int fallback_level = 0;
  for (int tr = TotalRefinement; tr > 1 && RefineBy > 1; tr /= RefineBy) {
    ++fallback_level;
  }

  if (!is_nested) {
    if (ParallelRootGridIO == TRUE && TotalRefinement == -1) {
      for (dim = 0; dim < GridRank; dim++)
        Offset[dim] = enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
    }
  } else if (ParallelRootGridIO == TRUE && TotalRefinement < 0) {
    const char *meta_fname = NULL;
    if (CosmologySimulationDensityName != NULL) {
      meta_fname = CosmologySimulationDensityName;
    } else if (CosmologySimulationParticleVelocityName != NULL) {
      meta_fname = CosmologySimulationParticleVelocityName;
    } else if (CosmologySimulationParticleVelocityNames[0] != NULL) {
      meta_fname = CosmologySimulationParticleVelocityNames[0];
    } else {
      ENZO_FAIL(
          "Cannot find initial density or particle velocity datafile"
          " for nested cosmology run.");
    }

    int field_dims_attr[3] = {0, 0, 0};
    int TopGridStart[3] = {0, 0, 0};
    int TopGridEnd[3] = {0, 0, 0};
    int TopGridDims[3] = {0, 0, 0};

    // Read nested metadata attributes once on MPI root, then broadcast to all ranks.
    int meta_attrs[12] = {0};
    if (enzo::is_mpi_root()) {
      hid_t file_id = H5Fopen(meta_fname, H5F_ACC_RDONLY, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
      if (file_id == h5_error) {
        ENZO_FAIL("IO Problem");
      }

      hid_t dset_id = H5Dopen(file_id, meta_fname);
      if (io_log)
        enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
      if (dset_id == h5_error) {
        ENZO_FAIL("IO Problem");
      }

      int field_rank_attr = 0;
      ReadAttribute(dset_id, &field_rank_attr, "Rank", log_fptr, io_log);
      ReadAttribute(dset_id, field_dims_attr, "Dimensions", log_fptr, io_log);
      ReadAttribute(dset_id, TopGridStart, "TopGridStart", log_fptr, io_log);
      ReadAttribute(dset_id, TopGridEnd, "TopGridEnd", log_fptr, io_log);
      ReadAttribute(dset_id, TopGridDims, "TopGridDims", log_fptr, io_log);

      if (H5Dclose(dset_id) == h5_error || H5Fclose(file_id) == h5_error) {
        ENZO_FAIL("IO Problem");
      }

      for (dim = 0; dim < 3; dim++) {
        meta_attrs[dim] = field_dims_attr[dim];
        meta_attrs[3 + dim] = TopGridStart[dim];
        meta_attrs[6 + dim] = TopGridEnd[dim];
        meta_attrs[9 + dim] = TopGridDims[dim];
      }
    }
    enzo::bcast_array(meta_attrs, 12);
    for (dim = 0; dim < 3; dim++) {
      field_dims_attr[dim] = meta_attrs[dim];
      TopGridStart[dim] = meta_attrs[3 + dim];
      TopGridEnd[dim] = meta_attrs[6 + dim];
      TopGridDims[dim] = meta_attrs[9 + dim];
    }

    // Normalize undefined TopGrid bounds (shrink upper index when computing positions).
    for (dim = 0; dim < GridRank; dim++) {
      if (TopGridStart[dim] == INT_UNDEFINED)
        TopGridStart[dim] = 0;
      if (TopGridEnd[dim] == INT_UNDEFINED)
        TopGridEnd[dim] = TopGridDims[dim] - 1;
      if (CosmologySimulationCalculatePositions)
        TopGridEnd[dim] -= 1;
    }

    Real SubCellWidth[MAX_DIMENSION] = {0.0, 0.0, 0.0};
    for (dim = 0; dim < GridRank; dim++) {
      SubCellWidth[dim] =
          (SubDomainRightEdge[dim] - SubDomainLeftEdge[dim]) / ((Real)field_dims_attr[dim]);
      Offset[dim] = enzo::nint((GridLeftEdge[dim] - SubDomainLeftEdge[dim]) / SubCellWidth[dim]);
    }
    if (TopGridDims[0] > 0 && CellWidth[0] != NULL && CellWidth[0][0] > FLOAT(0)) {
      int tr =
          enzo::nint(static_cast<double>(DomainRightEdge[0] - DomainLeftEdge[0]) /
                     (static_cast<double>(TopGridDims[0]) * static_cast<double>(CellWidth[0][0])));
      fallback_level = 0;
      for (; tr > 1 && RefineBy > 1; tr /= RefineBy) {
        ++fallback_level;
      }
    }
    if (io_log)
      enzo::print(log_fptr, "CSIG Offsets {} {} {}\n", Offset[0], Offset[1], Offset[2]);
  }

  if (InitialGridNumber > 0) {
    level = (StaticRefineRegionLevel[InitialGridNumber - 1] != INT_UNDEFINED)
                ? StaticRefineRegionLevel[InitialGridNumber - 1] + 1
                : fallback_level;
  } else {
    level = 0;
  }

  // Step 2: Build and apply standard or nested baryon field schema and bind slot indices.

  NumberOfBaryonFields = 0;
  if (CosmologySimulationDensityName != NULL && STARMAKE_METHOD(COLORED_POP3_STAR)) {
    enzo::print(stderr, "Initializing Forbidden Refinement color field\n");
  }

  if (is_nested) {
    const enzo::init::FieldSchema schema = enzo::init::BuildNestedCosmologySimulationFieldSchema(
        GridRank, CosmologySimulationDensityName != NULL, UseMetallicityField != 0);
    this->ApplyFieldSchema(schema);
    iden = schema.find_or_zero(Density);
    iBx = schema.find_or_zero(Bfield1);
    iBy = schema.find_or_zero(Bfield2);
    iBz = schema.find_or_zero(Bfield3);
    iPhi = schema.find_or_zero(PhiField);
    if (CosmologySimulationDensityName != NULL) {
      vel = schema.find_or_zero(Velocity1);
      iTE = schema.find_or_zero(TotalEnergy);
      iGE = schema.find_or_zero(InternalEnergy);
      DeNum = schema.find_or_zero(ElectronDensity);
      HINum = schema.find_or_zero(HIDensity);
      HIINum = schema.find_or_zero(HIIDensity);
      HeINum = schema.find_or_zero(HeIDensity);
      HeIINum = schema.find_or_zero(HeIIDensity);
      HeIIINum = schema.find_or_zero(HeIIIDensity);
      HMNum = schema.find_or_zero(HMDensity);
      H2INum = schema.find_or_zero(H2IDensity);
      H2IINum = schema.find_or_zero(H2IIDensity);
      DINum = schema.find_or_zero(DIDensity);
      DIINum = schema.find_or_zero(DIIDensity);
      HDINum = schema.find_or_zero(HDIDensity);
      MetalNum = schema.find_or_zero(Metallicity);
      MetalIaNum = schema.find_or_zero(MetalSNIaDensity);
      // Bind tracer, color-refinement, and shock slots; FDM fields follow outside density.
      ExtraField[0] = schema.find_or_zero(ExtraType0);
      ExtraField[1] = schema.find_or_zero(ExtraType1);
      ForbidNum = schema.find_or_zero(ForbiddenRefinement);
      MachNum = schema.find_or_zero(Mach);
      PSTempNum = schema.find_or_zero(PreShockTemperature);
      PSDenNum = schema.find_or_zero(PreShockDensity);
    }
    if (QuantumPressure == 1) {
      RePsiNum = schema.find_or_zero(RePsi);
      ImPsiNum = schema.find_or_zero(ImPsi);
      FDMDensNum = schema.find_or_zero(FDMDensity);
    }
    // Standard (non-nested) field schema, including CR and optional FLD/emissivity slots.
  } else if (CosmologySimulationDensityName != NULL) {
    const enzo::init::FieldSchema schema =
        enzo::init::BuildCosmologySimulationFieldSchema(UseMetallicityField != 0);
    this->ApplyFieldSchema(schema);
    iden = schema.find_or_zero(Density);
    iBx = schema.find_or_zero(Bfield1);
    iBy = schema.find_or_zero(Bfield2);
    iBz = schema.find_or_zero(Bfield3);
    iPhi = schema.find_or_zero(PhiField);
    vel = schema.find_or_zero(Velocity1);
    iTE = schema.find_or_zero(TotalEnergy);
    iGE = schema.find_or_zero(InternalEnergy);
    iCRD = schema.find_or_zero(CRDensity);
#ifdef TRANSFER
    EgNum = schema.find_or_zero(RadiationFreq0);
#endif
    // Bind multi-species chemistry, metallicity, tracer, emissivity, and shock-tracking slots.
    DeNum = schema.find_or_zero(ElectronDensity);
    HINum = schema.find_or_zero(HIDensity);
    HIINum = schema.find_or_zero(HIIDensity);
    HeINum = schema.find_or_zero(HeIDensity);
    HeIINum = schema.find_or_zero(HeIIDensity);
    HeIIINum = schema.find_or_zero(HeIIIDensity);
    HMNum = schema.find_or_zero(HMDensity);
    H2INum = schema.find_or_zero(H2IDensity);
    H2IINum = schema.find_or_zero(H2IIDensity);
    DINum = schema.find_or_zero(DIDensity);
    DIINum = schema.find_or_zero(DIIDensity);
    HDINum = schema.find_or_zero(HDIDensity);
    MetalNum = schema.find_or_zero(Metallicity);
    MetalIaNum = schema.find_or_zero(MetalSNIaDensity);
    ExtraField[0] = schema.find_or_zero(ExtraType0);
    ExtraField[1] = schema.find_or_zero(ExtraType1);
    ForbidNum = schema.find_or_zero(ForbiddenRefinement);
#ifdef EMISSIVITY
    EtaNum = schema.find_or_zero(Emissivity0);
#endif
    MachNum = schema.find_or_zero(Mach);
    PSTempNum = schema.find_or_zero(PreShockTemperature);
    PSDenNum = schema.find_or_zero(PreShockDensity);
  }

  SubgridsAreStatic = CosmologySimulationSubgridsAreStatic;

  // Step 3: On the owning rank, allocate grids, read baryon fields, and set derived physics.

  if (ProcessorNumber == MyProcessorNumber) {
    if (NumberOfBaryonFields > 0) {
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   InitialTimeInCodeUnits) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }

      int size = 1;
      for (dim = 0; dim < GridRank; dim++)
        size *= GridDimension[dim];

      if (ReadData == TRUE) {
        if (io_log) {
          enzo::print(log_fptr, "Allocate {} fields, {} floats per field\n", NumberOfBaryonFields,
                      size);
          for (dim = 0; dim < GridRank; dim++)
            enzo::print(log_fptr, "  Field dim {} size {}\n", dim, GridDimension[dim]);
        }
        if (debug)
          enzo::print("Allocating {} baryon fields of size {}\n", NumberOfBaryonFields, size);
        this->AllocateGrids();
      }

      // Read density (floored at DENSITY_FLOOR code units) and optional nested FDM fields.
      if (CosmologySimulationDensityName != NULL && ReadData) {
        if (ReadFile(CosmologySimulationDensityName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[0], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading density field.");
        }
        for (i = 0; i < size; i++)
          BaryonField[0][i] = enzo::max(BaryonField[0][i], DENSITY_FLOOR);
      }

      if (is_nested && QuantumPressure == 1 && ReadData) {
        if (ReadFile("GridRePsi", GridRank, GridDimension, GridStartIndex, GridEndIndex, Offset,
                     BaryonField[RePsiNum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading real part of wave function.\n");
        }
        if (ReadFile("GridImPsi", GridRank, GridDimension, GridStartIndex, GridEndIndex, Offset,
                     BaryonField[ImPsiNum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading imaginary part of wave function.\n");
        }
        if (ReadFile("GridFDMDensity", GridRank, GridDimension, GridStartIndex, GridEndIndex,
                     Offset, BaryonField[FDMDensNum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading FDM density.\n");
        }
        enzo::print(stderr, "Successfully Read Wave Function.\n");
      }

      // Read optional total energy, uniform cosmic-ray energy, and DualEnergy gas energy.
      if (CosmologySimulationTotalEnergyName != NULL && ReadData) {
        if (ReadFile(CosmologySimulationTotalEnergyName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[iTE], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading total energy field.");
        }
      }

      if (!is_nested && CRModel && ReadData) {
        for (i = 0; i < size; i++)
          BaryonField[iCRD][i] = CosmologySimulationUniformCR;
      }

      if (CosmologySimulationGasEnergyName != NULL && DualEnergyFormalism && ReadData) {
        if (ReadFile(CosmologySimulationGasEnergyName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[iGE], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading gas energy field.");
        }
      }

      // Read velocity components (1 component/file vs. shared 3-component file via strstr).
      if (CosmologySimulationVelocityNames[0] != NULL && ReadData) {
        if (GridRank > 1) {
          OneComponentPerFile = (strstr(CosmologySimulationVelocityNames[0],
                                        CosmologySimulationVelocityNames[1]) == NULL)
                                    ? TRUE
                                    : FALSE;
        }
        for (dim = 0; dim < GridRank; dim++) {
          ndim = OneComponentPerFile ? 1 : 3;
          idim = OneComponentPerFile ? 0 : dim;
          if (ReadFile(CosmologySimulationVelocityNames[dim], GridRank, GridDimension,
                       GridStartIndex, GridEndIndex, Offset, BaryonField[vel + dim], &tempbuffer,
                       idim, ndim) == FAIL) {
            ENZO_VFAIL("Error reading velocity field {}.\n", dim)
          }
        }
      }

#ifdef TRANSFER
      if (!is_nested && (RadiativeTransferFLD > 1) && ReadData) {
        Real RadScaled = RadHydroRadiation / DensityUnits / VelocityUnits / VelocityUnits;
        for (i = 0; i < size; i++)
          BaryonField[EgNum][i] = RadScaled;
      }
#endif

      // Initialize chemistry species with cosmology freeze-out scalings in code units.
      if (MultiSpecies && ReadData) {
        const Real hdi_factor = is_nested ? Real(1.0) : Real(0.75);
        for (i = 0; i < size; i++) {
          BaryonField[HIINum][i] = CosmologySimulationInitialFractionHII *
                                   CoolData.HydrogenFractionByMass * BaryonField[0][i] *
                                   sqrt(OmegaMatterNow) /
                                   (CosmologySimulationOmegaBaryonNow * HubbleConstantNow);

          BaryonField[HeIINum][i] = CosmologySimulationInitialFractionHeII * BaryonField[0][i] *
                                    4.0 * (1.0 - CoolData.HydrogenFractionByMass);
          BaryonField[HeIIINum][i] = CosmologySimulationInitialFractionHeIII * BaryonField[0][i] *
                                     4.0 * (1.0 - CoolData.HydrogenFractionByMass);
          BaryonField[HeINum][i] = (1.0 - CoolData.HydrogenFractionByMass) * BaryonField[0][i] -
                                   BaryonField[HeIINum][i] - BaryonField[HeIIINum][i];

          if (MultiSpecies > 1) {
            BaryonField[HMNum][i] = CosmologySimulationInitialFractionHM * BaryonField[HIINum][i] *
                                    enzo::pow(CosmologySimulationInitialTemperature, Real(0.88));
            BaryonField[H2IINum][i] = CosmologySimulationInitialFractionH2II * 2.0 *
                                      BaryonField[HIINum][i] *
                                      enzo::pow(CosmologySimulationInitialTemperature, Real(1.8));
            BaryonField[H2INum][i] = CosmologySimulationInitialFractionH2I * BaryonField[0][i] *
                                     CoolData.HydrogenFractionByMass * enzo::pow(301.0, 5.1) *
                                     enzo::pow(OmegaMatterNow, Real(1.5)) /
                                     CosmologySimulationOmegaBaryonNow / HubbleConstantNow * 2.0;
          }

          // Close neutral HI by mass balance, De by charge neutrality, and D/HD species.
          BaryonField[HINum][i] =
              CoolData.HydrogenFractionByMass * BaryonField[0][i] - BaryonField[HIINum][i];
          if (MultiSpecies > 1)
            BaryonField[HINum][i] -=
                BaryonField[HMNum][i] + BaryonField[H2IINum][i] + BaryonField[H2INum][i];

          BaryonField[DeNum][i] = BaryonField[HIINum][i] + 0.25 * BaryonField[HeIINum][i] +
                                  0.5 * BaryonField[HeIIINum][i];
          if (MultiSpecies > 1)
            BaryonField[DeNum][i] += 0.5 * BaryonField[H2IINum][i] - BaryonField[HMNum][i];

          if (MultiSpecies > 2) {
            BaryonField[DINum][i] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HINum][i];
            BaryonField[DIINum][i] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HIINum][i];
            BaryonField[HDINum][i] =
                hdi_factor * CoolData.DeuteriumToHydrogenRatio * BaryonField[H2INum][i];
          }
        }
      }

      // Initialize metals, SN Ia metals, MultiMetals extras, Pop III flag, and tracers.
      if (UseMetallicityField && ReadData) {
        for (i = 0; i < size; i++)
          BaryonField[MetalNum][i] = CosmologySimulationInitialFractionMetal * BaryonField[0][i];

        if (StarMakerTypeIaSNe)
          for (i = 0; i < size; i++)
            BaryonField[MetalIaNum][i] =
                CosmologySimulationInitialFractionMetalIa * BaryonField[0][i];

        if (MultiMetals == 1 && ExtraField[0] > 0 && ExtraField[1] > 0) {
          for (i = 0; i < size; i++) {
            BaryonField[ExtraField[0]][i] =
                CosmologySimulationInitialFractionMetal * BaryonField[0][i];
            BaryonField[ExtraField[1]][i] =
                CosmologySimulationInitialFractionMetal * BaryonField[0][i];
          }
        }

        if (STARMAKE_METHOD(COLORED_POP3_STAR)) {
          for (i = 0; i < size; i++)
            BaryonField[ForbidNum][i] = 0.0;
        }
      }
      if (ReadData) {
        enzo::chem::InitializeGridChemicalTracerFields(*this);
      }

#ifdef EMISSIVITY
      if (!is_nested && (StarMakerEmissivityField > 0) && ReadData) {
        for (i = 0; i < size; i++)
          BaryonField[EtaNum][i] = 0.0;
      }
#endif

      if (CosmologySimulationDensityName != NULL && ReadData) {
        // StringKick is in km/s; 1e5 converts km/s to cm/s before code-unit scaling.
        if (StringKick > 0.) {
          enzo::print("adding string kick {:f} {:f}\n", StringKick,
                      StringKick / VelocityUnits * 1e5);
          int dim0 = vel + StringKickDimension;
          int dim1 = vel + (StringKickDimension + 1) % GridRank;
          int dim2 = vel + (StringKickDimension + 2) % GridRank;
          for (i = 0; i < size; i++) {
            BaryonField[0][i] = CosmologySimulationOmegaBaryonNow / OmegaMatterNow;
            BaryonField[dim0][i] = StringKick / VelocityUnits * 1e5;
            BaryonField[dim1][i] = 0.;
            BaryonField[dim2][i] = 0.;
          }
        }

        // Initialize uniform cell-centered B (MHD_RK zeros Phi) and face-centered MHDCT.
        const bool init_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0);
        if (init_mhd) {
          for (i = 0; i < size; i++) {
            BaryonField[iBx][i] = CosmologySimulationInitialUniformBField[0];
            BaryonField[iBy][i] = CosmologySimulationInitialUniformBField[1];
            BaryonField[iBz][i] = CosmologySimulationInitialUniformBField[2];
            if (HydroMethod == MHD_RK) {
              BaryonField[iPhi][i] = 0.0;
            }
          }
        }

        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          for (int field = 0; field < 3; field++)
            for (int k = 0; k < MagneticDims[field][2]; k++)
              for (int jj = 0; jj < MagneticDims[field][1]; jj++)
                for (int ii = 0; ii < MagneticDims[field][0]; ii++) {
                  int index = ii + MagneticDims[field][0] * (jj + MagneticDims[field][1] * k);
                  MagneticField[field][index] = CosmologySimulationInitialUniformBField[field];
                }
        }

        // Thermal energy uses DEFAULT_MU = 0.6; non-Zeus solvers add KE and B^2/(2*rho).
        if (CosmologySimulationTotalEnergyName == NULL) {
          for (i = 0; i < size; i++) {
            BaryonField[iTE][i] = CosmologySimulationInitialTemperature / TemperatureUnits /
                                  DEFAULT_MU / (Gamma - 1.0);
          }

          if (CosmologySimulationGasEnergyName == NULL && DualEnergyFormalism) {
            for (i = 0; i < size; i++)
              BaryonField[iGE][i] = BaryonField[iTE][i];
          }

          if (HydroMethod != Zeus_Hydro) {
            for (i = 0; i < size; i++) {
              for (dim = 0; dim < GridRank; dim++) {
                BaryonField[iTE][i] += 0.5 * BaryonField[vel + dim][i] * BaryonField[vel + dim][i];
              }
              if (init_mhd) {
                BaryonField[iTE][i] += 0.5 *
                                       (BaryonField[iBx][i] * BaryonField[iBx][i] +
                                        BaryonField[iBy][i] * BaryonField[iBy][i] +
                                        BaryonField[iBz][i] * BaryonField[iBz][i]) /
                                       BaryonField[iden][i];
              }
            }
          }
          // With total energy given, subtract KE and MHD magnetic energy to recover gas energy.
        } else if (CosmologySimulationGasEnergyName == NULL && DualEnergyFormalism) {
          if (HydroMethod == Zeus_Hydro) {
            for (i = 0; i < size; i++) {
              BaryonField[iGE][i] = BaryonField[iTE][i];
            }
          } else {
            for (i = 0; i < size; i++) {
              Real ge = BaryonField[iTE][i];
              for (dim = 0; dim < GridRank; dim++) {
                ge -= 0.5 * BaryonField[vel + dim][i] * BaryonField[vel + dim][i];
              }
              if (init_mhd) {
                ge -= 0.5 *
                      (BaryonField[iBx][i] * BaryonField[iBx][i] +
                       BaryonField[iBy][i] * BaryonField[iBy][i] +
                       BaryonField[iBz][i] * BaryonField[iBz][i]) /
                      BaryonField[iden][i];
              }
              BaryonField[iGE][i] = ge;
            }
          }
        }
      }

      if (ShockMethod && ReadData && (is_nested || MultiSpecies)) {
        for (i = 0; i < size; i++) {
          BaryonField[MachNum][i] = tiny_number;
          if (StorePreShockFields) {
            BaryonField[PSTempNum][i] = tiny_number;
            BaryonField[PSDenNum][i] = tiny_number;
          }
        }
      }
    }  // end: if (NumberOfBaryonFields > 0)

    // Step 4: Load or initialize particles via Ring, BitMask, 3D/displacement, or 1D readers.

    const bool has_3d_pos_files = !is_nested && CosmologySimulationParticlePositionNames != NULL &&
                                  CosmologySimulationParticlePositionNames[0] != NULL;

    if ((CosmologySimulationParticlePositionName != NULL || has_3d_pos_files ||
         CosmologySimulationCalculatePositions) &&
        ReadData) {
      int TempInt = 0, Dim[1], Start[1] = {0}, End[1], Zero[1] = {0};
      int TempIntArray[MAX_DIMENSION] = {0, 0, 0}, TotalParticleCount = 0;

      if (!CosmologySimulationCalculatePositions && !has_3d_pos_files) {
        ReadAttr(CosmologySimulationParticlePositionName, &TempInt, TempIntArray, &NSeg, &LSeg,
                 log_fptr);
        if (TempInt != 1) {
          ENZO_VFAIL("Rank ({}) is not one in file {}.\n", TempInt,
                     CosmologySimulationParticlePositionName)
        }
        TotalParticleCount = TempIntArray[0];
      }

      const bool use_ring_io = (ParallelRootGridIO == TRUE) && (ParallelParticleIO != 0) &&
                               !CosmologySimulationCalculatePositions && !has_3d_pos_files &&
                               (is_nested || TotalRefinement == -1);

      const bool use_unsorted_bitmask_io =
          !is_nested && (ParallelRootGridIO == TRUE) && (TotalRefinement == -1) &&
          !ParallelParticleIO && !CosmologySimulationCalculatePositions && !has_3d_pos_files;

      if (use_ring_io) {
        // Step 4a: Pre-sorted Ring particle I/O (standard and nested cosmology runs).
        int mpi_size = 1;
#ifdef USE_MPI
        MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
#endif
        int mpi_layout[3] = {0, 0, 0};
        Enzo_Dims_create(mpi_size, 3, mpi_layout);

        int enzo_layout[3];
        for (idim = 0; idim < GridRank; idim++)
          enzo_layout[idim] = mpi_layout[GridRank - 1 - idim];

        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "ENZO_layout {} x {} x {}\n", enzo_layout[0], enzo_layout[1],
                      enzo_layout[2]);
        }

        const int A = enzo_layout[0];
        const int B = enzo_layout[1];
        const int C = enzo_layout[2];
        int II, JJ, KK;
        // Map grid left edge to Ring tile indices (II, JJ, KK) and flattened file index MM.
        if (is_nested) {
          II = enzo::nint((GridLeftEdge[0] - SubDomainLeftEdge[0]) /
                          ((SubDomainRightEdge[0] - SubDomainLeftEdge[0]) / ((Real)A)));
          JJ = enzo::nint((GridLeftEdge[1] - SubDomainLeftEdge[1]) /
                          ((SubDomainRightEdge[1] - SubDomainLeftEdge[1]) / ((Real)B)));
          KK = enzo::nint((GridLeftEdge[2] - SubDomainLeftEdge[2]) /
                          ((SubDomainRightEdge[2] - SubDomainLeftEdge[2]) / ((Real)C)));
        } else {
          II = enzo::nint(GridLeftEdge[0] / ((DomainRightEdge[0] - DomainLeftEdge[0]) / ((Real)A)));
          JJ = enzo::nint(GridLeftEdge[1] / ((DomainRightEdge[1] - DomainLeftEdge[1]) / ((Real)B)));
          KK = enzo::nint(GridLeftEdge[2] / ((DomainRightEdge[2] - DomainLeftEdge[2]) / ((Real)C)));
        }
        const int MM = ((KK * B * A) + JJ * A) + II;

        if (io_log)
          enzo::print(log_fptr, "ABC {} {} {};  IJK {} {} {};  M = {}\n", A, B, C, II, JJ, KK, MM);

        enzo::format_to_buf(pid, "{:04d}", MM);
        enzo::print("PreSortedParticles - ParallelRootGridIO\n");

        const char *ext = strchr(CosmologySimulationParticlePositionName, '.');
        const char *ext_str = (ext != NULL) ? ext : "";

        char PPos[MAX_NAME_LENGTH], PVel[MAX_NAME_LENGTH], PMass[MAX_NAME_LENGTH],
            PType[MAX_NAME_LENGTH];
        enzo::format_to_buf(PPos, "PPos{}{}", pid, ext_str);
        enzo::format_to_buf(PVel, "PVel{}{}", pid, ext_str);
        enzo::format_to_buf(PMass, "PMass{}{}", pid, ext_str);
        enzo::format_to_buf(PType, "PType{}{}", pid, ext_str);

        if (io_log) {
          enzo::print(log_fptr, "Proc {} reads particle grid {}\n", MyProcessorNumber, PPos);
          enzo::print(log_fptr, "Proc {} reads particle grid {}\n", MyProcessorNumber, PVel);
        }

        // Open rank-tile PPos file to read local particle count and check total count.
        int NumSortedParticles = 0;
        int TotParticleCount = 0;

        hid_t file_id = H5Fopen(PPos, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (is_nested)
          enzo::print(stderr, "H5Fopen {} on proc {} status {}\n", PPos, MyProcessorNumber,
                      file_id);
        if (file_id == h5_error) {
          ENZO_FAIL("IO Problem");
        }
        hid_t dset_id = H5Dopen(file_id, PPos);
        if (dset_id == h5_error) {
          ENZO_FAIL("IO Problem");
        }
        ReadAttribute(dset_id, &NumSortedParticles, "NumberOfParticles", log_fptr, io_log);
        ReadAttribute(dset_id, &TotParticleCount, "TotalParticleCount", log_fptr, io_log);
        if (H5Dclose(dset_id) == h5_error || H5Fclose(file_id) == h5_error) {
          ENZO_FAIL("IO Problem");
        }

        if (TotParticleCount != TotalParticleCount) {
          ENZO_FAIL("DISASTER! Inconsistent particle count\n");
        }

        NumberOfParticles = NumSortedParticles;
        enzo::print("Calling AllocateNewParticles with {}\n", NumberOfParticles);
        this->AllocateNewParticles(NumberOfParticles);

        if (debug)
          enzo::print("Allocating {} (NumberOfParticles)\n", NumberOfParticles);

        // Stream Ring slabs into temporary buffers (nested runs log HDF5 opens to stderr).
        Real *RingTemp = new Real[NumberOfParticles];
        int *IntRingTemp = new int[NumberOfParticles];

        if (CosmologySimulationParticlePositionName != NULL) {
          for (dim = 0; dim < GridRank; dim++) {
            ReadRingParticleSlab(PPos, dim, 3, NumSortedParticles, RingTemp, log_fptr, io_log,
                                 is_nested);
            for (j = 0; j < NumberOfParticles; j++)
              ParticlePosition[dim][j] = RingTemp[j];
          }
        }

        if (CosmologySimulationParticleVelocityName != NULL) {
          for (dim = 0; dim < GridRank; dim++) {
            ReadRingParticleSlab(PVel, dim, 3, NumSortedParticles, RingTemp, log_fptr, io_log,
                                 is_nested);
            for (j = 0; j < NumberOfParticles; j++)
              ParticleVelocity[dim][j] = RingTemp[j];
          }
        }

        if (CosmologySimulationParticleMassName != NULL) {
          ReadRingParticleSlab(PMass, 0, 1, NumSortedParticles, RingTemp, log_fptr, io_log, false);
          for (j = 0; j < NumberOfParticles; j++)
            ParticleMass[j] = RingTemp[j];
        }

        if (CosmologySimulationParticleTypeName != NULL) {
          ReadRingParticleSlab(PType, 0, 1, NumSortedParticles, IntRingTemp, log_fptr, io_log,
                               false);
          for (j = 0; j < NumberOfParticles; j++)
            ParticleType[j] = IntRingTemp[j];
        }

        enzo::print("De-allocate (TotalParticleCount)\n");
        delete[] RingTemp;
        delete[] IntRingTemp;

      } else if (use_unsorted_bitmask_io) {
        // Step 4b: Unsorted ParallelRootGridIO with BitMask filter in 1024-particle chunks.
        enzo::print("UnsortedParticles - ParallelRootGridIO\n");

        const unsigned int BitsPerInt = 8 * sizeof(unsigned int);
        const unsigned int BitMaskSize = (TotalParticleCount / BitsPerInt) + 1;

        unsigned int *BitMask = new unsigned int[BitMaskSize];
        unsigned int *BitArray = new unsigned int[BitsPerInt];

        BitArray[BitsPerInt - 1] = 1;
        unsigned int BitMaskTrue = 1;
        for (i = BitsPerInt - 1; i > 0; i--) {
          BitArray[i - 1] = 2 * BitArray[i];
          BitMaskTrue |= BitArray[i - 1];
        }
        for (unsigned int ibm = 0; ibm < BitMaskSize; ibm++)
          BitMask[ibm] = BitMaskTrue;

        const int ppbuffsize = enzo::min(int(1024), TotalParticleCount);
        Real *TempField = new Real[ppbuffsize];
        int *IntTempField = new int[ppbuffsize];

        auto is_masked_in = [&](int idx) -> bool {
          const unsigned int WordAddr = (unsigned int)idx / BitsPerInt;
          const unsigned int BitAddr = (unsigned int)idx % BitsPerInt;
          return (BitMask[WordAddr] & BitArray[BitAddr]) != 0;
        };

        // Pass 1: clear MSB-first BitMask entries outside [GridLeftEdge, GridRightEdge].
        int n = 0;
        for (dim = 0; dim < GridRank; dim++) {
          n = 0;
          for (int pp1 = 0; pp1 < TotalParticleCount; pp1 += ppbuffsize) {
            const int pp2 = enzo::min(pp1 + ppbuffsize - 1, TotalParticleCount - 1);
            const int ppcount = pp2 - pp1 + 1;
            ReadUnsortedParticleSlice(CosmologySimulationParticlePositionName, dim, pp1, ppcount,
                                      TempField, log_fptr, io_log);
            for (i = pp1, j = 0; i < pp1 + ppcount; i++, j++) {
              const unsigned int WordAddr = (unsigned int)i / BitsPerInt;
              const unsigned int BitAddr = (unsigned int)i % BitsPerInt;
              if (TempField[j] < GridLeftEdge[dim] || TempField[j] > GridRightEdge[dim]) {
                if ((BitMask[WordAddr] & BitArray[BitAddr]) != 0)
                  BitMask[WordAddr] ^= BitArray[BitAddr];
              }
              if ((BitMask[WordAddr] & BitArray[BitAddr]) != 0)
                n++;
            }
          }
        }

        NumberOfParticles = n;
        this->AllocateNewParticles(NumberOfParticles);

        // Pass 2: gather masked positions, velocities, optional mass, and optional types.
        for (dim = 0; dim < GridRank; dim++) {
          n = 0;
          for (int pp1 = 0; pp1 < TotalParticleCount; pp1 += ppbuffsize) {
            const int pp2 = enzo::min(pp1 + ppbuffsize - 1, TotalParticleCount - 1);
            const int ppcount = pp2 - pp1 + 1;
            ReadUnsortedParticleSlice(CosmologySimulationParticlePositionName, dim, pp1, ppcount,
                                      TempField, log_fptr, io_log);
            for (i = pp1, j = 0; i < pp1 + ppcount; i++, j++) {
              if (is_masked_in(i))
                ParticlePosition[dim][n++] = FLOAT(TempField[j]);
            }
          }
        }

        if (CosmologySimulationParticleVelocityName != NULL) {
          for (dim = 0; dim < GridRank; dim++) {
            n = 0;
            for (int pp1 = 0; pp1 < TotalParticleCount; pp1 += ppbuffsize) {
              const int pp2 = enzo::min(pp1 + ppbuffsize - 1, TotalParticleCount - 1);
              const int ppcount = pp2 - pp1 + 1;
              ReadUnsortedParticleSlice(CosmologySimulationParticleVelocityName, dim, pp1, ppcount,
                                        TempField, log_fptr, io_log);
              for (i = pp1, j = 0; i < pp1 + ppcount; i++, j++) {
                if (is_masked_in(i))
                  ParticleVelocity[dim][n++] = Real(TempField[j]);
              }
            }
          }
        }

        // Gather optional particle masses and integer types using the same chunked BitMask.
        if (CosmologySimulationParticleMassName != NULL) {
          n = 0;
          for (int pp1 = 0; pp1 < TotalParticleCount; pp1 += ppbuffsize) {
            const int pp2 = enzo::min(pp1 + ppbuffsize - 1, TotalParticleCount - 1);
            const int ppcount = pp2 - pp1 + 1;
            ReadUnsortedParticleSlice(CosmologySimulationParticleMassName, 0, pp1, ppcount,
                                      TempField, log_fptr, io_log);
            for (i = pp1, j = 0; i < pp1 + ppcount; i++, j++) {
              if (is_masked_in(i))
                ParticleMass[n++] = Real(TempField[j]);
            }
          }
        }

        if (CosmologySimulationParticleTypeName != NULL) {
          n = 0;
          for (int pp1 = 0; pp1 < TotalParticleCount; pp1 += ppbuffsize) {
            const int pp2 = enzo::min(pp1 + ppbuffsize - 1, TotalParticleCount - 1);
            const int ppcount = pp2 - pp1 + 1;
            ReadUnsortedParticleSlice(CosmologySimulationParticleTypeName, 0, pp1, ppcount,
                                      IntTempField, log_fptr, io_log);
            for (i = pp1, j = 0; i < pp1 + ppcount; i++, j++) {
              if (is_masked_in(i))
                ParticleType[n++] = IntTempField[j];
            }
          }
        }

        delete[] TempField;
        delete[] IntTempField;
        delete[] BitMask;
        delete[] BitArray;

        // Step 4c: Delegate 3D position-file or displacement-based particle initialization.
      } else if (has_3d_pos_files && CosmologySimulationParticleVelocityNames[0] != NULL) {
        if (CosmologyReadParticles3D(
                CosmologySimulationParticleVelocityName, CosmologySimulationParticleMassName,
                CosmologySimulationParticleTypeName, CosmologySimulationParticlePositionNames,
                CosmologySimulationParticleVelocityNames, CosmologySimulationOmegaBaryonNow, Offset,
                level) == FAIL) {
          ENZO_FAIL("Error in grid::CosmologyReadParticles3D.");
        }
      } else if (CosmologySimulationCalculatePositions) {
        if (CosmologyInitializeParticles(
                CosmologySimulationParticleVelocityName,
                CosmologySimulationParticleDisplacementName, CosmologySimulationParticleMassName,
                CosmologySimulationParticleTypeName, CosmologySimulationParticleVelocityNames,
                CosmologySimulationParticleDisplacementNames, CosmologySimulationOmegaBaryonNow,
                Offset, level) == FAIL) {
          ENZO_FAIL("Error in grid::CosmologyInitializePositions.");
        }
      } else {
        // Step 4d: Standard serial 1D particle I/O, or nested processor-even 1D slice.
        int PartOffset[MAX_DIMENSION] = {0, 0, 0};
        if (is_nested) {
          enzo::print("Standard Parallel or Serial I/O\n");
          if (ParallelRootGridIO == TRUE) {
            Start[0] = enzo::nint(double(MyProcessorNumber) * double(TotalParticleCount) /
                                  double(NumberOfProcessors));
            End[0] = enzo::nint(double(MyProcessorNumber + 1) * double(TotalParticleCount) /
                                double(NumberOfProcessors)) -
                     1;
            enzo::print("P({}): ParticleCount = {}\n", MyProcessorNumber, TotalParticleCount);
            enzo::print("P({}): reading particles {} to {}\n", MyProcessorNumber, Start[0], End[0]);
            if (MyProcessorNumber + 1 == NumberOfProcessors)
              assert(End[0] + 1 == TotalParticleCount);
          } else {
            End[0] = TotalParticleCount - 1;
          }
          Dim[0] = End[0] - Start[0] + 1;
          NumberOfParticles = Dim[0];
          PartOffset[0] = Start[0];
          Offset[0] = Start[0];
          Start[0] = 0;
          End[0] = Dim[0] - 1;
        } else {
          enzo::print("Standard Serial I/O\n");
          NumberOfParticles = TempIntArray[0];
          End[0] = NumberOfParticles - 1;
          Dim[0] = NumberOfParticles;
          PartOffset[0] = Zero[0];
        }

        this->AllocateNewParticles(NumberOfParticles);

        // Read 1D position (cast via tempbuffer to FLOAT), velocity, mass, and type arrays.
        for (dim = 0; dim < GridRank; dim++) {
          if (ReadFile(CosmologySimulationParticlePositionName, 1, Dim, Start, End, PartOffset,
                       NULL, &tempbuffer, dim, 3) == FAIL) {
            ENZO_VFAIL("Error reading particle position {}.\n", dim)
          }
          for (i = Start[0]; i <= End[0]; i++)
            ParticlePosition[dim][i] = FLOAT(tempbuffer[i]);
          delete[] tempbuffer;
          tempbuffer = NULL;
        }

        // Read optional particle velocity, mass, and type datasets for this IC grid slice.
        if (CosmologySimulationParticleVelocityName != NULL) {
          for (dim = 0; dim < GridRank; dim++) {
            if (ReadFile(CosmologySimulationParticleVelocityName, 1, Dim, Start, End, PartOffset,
                         ParticleVelocity[dim], &tempbuffer, dim, 3) == FAIL) {
              ENZO_VFAIL("Error reading particle velocity {}.\n", dim)
            }
          }
        }

        if (CosmologySimulationParticleMassName != NULL) {
          if (ReadFile(CosmologySimulationParticleMassName, 1, Dim, Start, End, PartOffset,
                       ParticleMass, &tempbuffer, 0, 1) == FAIL) {
            ENZO_FAIL("Error reading particle masses.");
          }
        }

        if (CosmologySimulationParticleTypeName != NULL) {
          if (ReadIntFile(CosmologySimulationParticleTypeName, 1, Dim, Start, End, PartOffset,
                          ParticleType, &int_tempbuffer, 0, 1) == FAIL) {
            ENZO_FAIL("Error reading particle types.");
          }
        }

        // Compact out coarse nested-IC particles overlapped by same-level StaticRefineRegion boxes.
        if (is_nested && MustRefineParticlesMaskNestedRegions && NumberOfParticles > 0) {
          int kept = 0;
          for (i = 0; i < NumberOfParticles; i++) {
            bool masked = false;
            for (int region = 0; region < MAX_STATIC_REGIONS; region++) {
              if (StaticRefineRegionLevel[region] == INT_UNDEFINED ||
                  StaticRefineRegionLevel[region] != level) {
                continue;
              }
              bool inside = true;
              for (dim = 0; dim < GridRank; dim++) {
                if (ParticlePosition[dim][i] < StaticRefineRegionLeftEdge[region][dim] ||
                    ParticlePosition[dim][i] >= StaticRefineRegionRightEdge[region][dim]) {
                  inside = false;
                  break;
                }
              }
              if (inside) {
                masked = true;
                break;
              }
            }
            // Keep unmasked particles in place by compacting positions, velocities, mass, type, ID.
            if (!masked) {
              if (kept != i) {
                for (dim = 0; dim < GridRank; dim++) {
                  ParticlePosition[dim][kept] = ParticlePosition[dim][i];
                  ParticleVelocity[dim][kept] = ParticleVelocity[dim][i];
                }
                ParticleMass[kept] = ParticleMass[i];
                if (ParticleType != NULL) {
                  ParticleType[kept] = ParticleType[i];
                }
                ParticleNumber[kept] = ParticleNumber[i];
              }
              kept++;
            }
          }
          if (MyProcessorNumber == ROOT_PROCESSOR) {
            enzo::print(
                "MustRefineParticlesMaskNestedRegions: grid {} level {} masked {} of {} "
                "particles\n",
                InitialGridNumber, level, NumberOfParticles - kept, NumberOfParticles);
          }
          NumberOfParticles = kept;
        }
      }

      // Step 5: Validate velocities and finalize uniform mass, attributes, types, and IDs.

      if (NumberOfParticles > 0 && (CosmologySimulationParticleVelocityName == NULL &&
                                    CosmologySimulationParticleVelocityNames[0] == NULL)) {
        ENZO_FAIL("Error -- no velocity field specified.");
      }

      if (NumberOfParticles > 0 && CosmologySimulationParticleMassName == NULL) {
        Real UniformParticleMass = CosmologySimulationOmegaCDMNow / OmegaMatterNow;

        if (CosmologySimulationManuallySetParticleMassRatio == FALSE) {
          if (!is_nested) {
            int NumberOfActiveCells = (GridEndIndex[0] - GridStartIndex[0] + 1) *
                                      (GridEndIndex[1] - GridStartIndex[1] + 1) *
                                      (GridEndIndex[2] - GridStartIndex[2] + 1);
            if (NumberOfParticles * 8 == NumberOfActiveCells)
              UniformParticleMass *= 8;
            if (NumberOfParticles == NumberOfActiveCells * 8)
              UniformParticleMass /= 8;
          }

          if (((ParallelParticleIO == TRUE) || (ParallelRootGridIO == TRUE)) &&
              MyProcessorNumber == ROOT_PROCESSOR) {
            enzo::print(stderr, "\n\n\n*********************************************\n");
            enzo::print(stderr, "{}CosmologySimulationInitializeGrid: WARNING!\n",
                        is_nested ? "Nested" : "");
            enzo::print(stderr, "ParallelParticleIO or ParallelRootGridIO are ON and\n");
            enzo::print(stderr, "you are not manually setting particle mass.  You want\n");
            enzo::print(stderr, "to double-check that particle masses are being \n");
            enzo::print(stderr, "calculated correctly!\n");
            enzo::print(stderr, "Your particle mass is being calculated as:  {:g}\n",
                        UniformParticleMass);
            enzo::print(stderr, "\n*********************************************\n\n\n");
          }
          // Apply manual mass-ratio override to OmegaCDMNow / OmegaMatterNow.
        } else {
          UniformParticleMass *= CosmologySimulationManualParticleMassRatio;
          if (!is_nested || debug) {
            enzo::print("Particle mass ratio is: {:g} so particle mass is {:g}\n",
                        CosmologySimulationManualParticleMassRatio, UniformParticleMass);
            fflush(stdout);
          }
        }

        if (debug)
          enzo::print("{}CosmologySimulationInitializeGrid: particle mass = {:g}\n",
                      is_nested ? "Nested" : "", UniformParticleMass);

        for (i = 0; i < NumberOfParticles; i++)
          ParticleMass[i] = UniformParticleMass;
      }

      // Reset particle attributes, default unspecified types to dark matter, and assign IDs.
      for (j = 0; j < NumberOfParticleAttributes; j++)
        for (i = 0; i < NumberOfParticles; i++)
          ParticleAttribute[j][i] = FLOAT_UNDEFINED;

      if (CosmologySimulationParticleTypeName == NULL) {
        for (i = 0; i < NumberOfParticles; i++)
          ParticleType[i] = PARTICLE_TYPE_DARK_MATTER;
      }

      if (MustRefineParticlesNumMassBins > 0 &&
          NumberOfParticleAttributes > DM_BIRTH_GRID_LEVEL_ATTR_INDEX) {
        for (i = 0; i < NumberOfParticles; i++) {
          if (ParticleType[i] == PARTICLE_TYPE_DARK_MATTER ||
              ParticleType[i] == PARTICLE_TYPE_MUST_REFINE) {
            ParticleAttribute[DM_BIRTH_GRID_LEVEL_ATTR_INDEX][i] = Real(InitialGridNumber);
          }
        }
      }

      if (is_nested) {
        if (ParallelRootGridIO == TRUE) {
          if (ParallelParticleIO || CosmologySimulationCalculatePositions) {
            for (i = 0; i < NumberOfParticles; i++)
              ParticleNumber[i] = i;
            CurrentParticleNumber += NumberOfParticles;
          } else {
            for (i = 0; i < NumberOfParticles; i++)
              ParticleNumber[i] = CurrentParticleNumber + i + Offset[0];
            enzo::print("P({}): CurrentParticleNumber = {}  Offset = {}\n", MyProcessorNumber,
                        CurrentParticleNumber, Offset[0]);
            CurrentParticleNumber += TotalParticleCount;
          }
        } else {
          for (i = 0; i < NumberOfParticles; i++)
            ParticleNumber[i] = CurrentParticleNumber + i;
          CurrentParticleNumber += NumberOfParticles;
        }
      } else {
        if (ParallelRootGridIO == TRUE)
          CurrentParticleNumber = 0;
        for (i = 0; i < NumberOfParticles; i++)
          ParticleNumber[i] = CurrentParticleNumber + i;
        CurrentParticleNumber += NumberOfParticles;
      }
    }  // end: if particle file specified
  }  // end: if (ProcessorNumber == MyProcessorNumber)

  // Step 6: Broadcast particle count for non-nested serial runs and synchronize OldTime.
  if (!is_nested && ParallelRootGridIO != TRUE && ReadData == TRUE) {
    CommunicationBroadcastValue(&NumberOfParticles, ProcessorNumber);
  }

  OldTime = Time;

  if (io_log)
    fclose(log_fptr);

  return SUCCESS;
}

// Standard (non-nested) cosmology grid initializer wrapper forwarding to
// CosmologySimulationInitializeGridImpl with is_nested = false and NULL subdomain edges.
// Accepts Inits field/particle filenames, cosmology parameters, initial species fractions,
// particle mass-ratio settings, and uniform B-field (code units; temperature in K;
// CurrentParticleNumber updated in place). Host-only; reads occur on the owning MPI rank.
int grid::CosmologySimulationInitializeGrid(
    int InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
    Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
    char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
    char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
    char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
    char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
    char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticlePositionNames[],
    char *CosmologySimulationParticleVelocityNames[],
    char *CosmologySimulationParticleDisplacementNames[], int CosmologySimulationSubgridsAreStatic,
    int TotalRefinement, Real CosmologySimulationInitialFractionHII,
    Real CosmologySimulationInitialFractionHeII, Real CosmologySimulationInitialFractionHeIII,
    Real CosmologySimulationInitialFractionHM, Real CosmologySimulationInitialFractionH2I,
    Real CosmologySimulationInitialFractionH2II, Real CosmologySimulationInitialFractionMetal,
    Real CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
    Real RadHydroRadiation,
#endif
    int UseMetallicityField, PINT &CurrentParticleNumber,
    int CosmologySimulationManuallySetParticleMassRatio,
    Real CosmologySimulationManualParticleMassRatio, int CosmologySimulationCalculatePositions,
    Real CosmologySimulationInitialUniformBField[]) {
  // Forward standard cosmology parameters with NULL nested subdomain bounds.
  return this->CosmologySimulationInitializeGridImpl(
      false, InitialGridNumber, CosmologySimulationOmegaBaryonNow, CosmologySimulationOmegaCDMNow,
      CosmologySimulationInitialTemperature, CosmologySimulationDensityName,
      CosmologySimulationTotalEnergyName, CosmologySimulationGasEnergyName,
      CosmologySimulationVelocityNames, CosmologySimulationParticlePositionName,
      CosmologySimulationParticleVelocityName, CosmologySimulationParticleDisplacementName,
      CosmologySimulationParticleMassName, CosmologySimulationParticleTypeName,
      CosmologySimulationParticlePositionNames, CosmologySimulationParticleVelocityNames,
      CosmologySimulationParticleDisplacementNames, CosmologySimulationSubgridsAreStatic,
      TotalRefinement, CosmologySimulationInitialFractionHII,
      CosmologySimulationInitialFractionHeII, CosmologySimulationInitialFractionHeIII,
      CosmologySimulationInitialFractionHM, CosmologySimulationInitialFractionH2I,
      CosmologySimulationInitialFractionH2II, CosmologySimulationInitialFractionMetal,
      CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
      RadHydroRadiation,
#endif
      UseMetallicityField, CurrentParticleNumber, CosmologySimulationManuallySetParticleMassRatio,
      CosmologySimulationManualParticleMassRatio, CosmologySimulationCalculatePositions, NULL, NULL,
      CosmologySimulationInitialUniformBField);
}
