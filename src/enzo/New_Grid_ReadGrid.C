/***********************************************************************
/
/  GRID CLASS (READ GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2002
/  modified2:  Alexei Kritsuk, Jan 2004   a trick for RandomForcing //AK
/  modified3:  Robert Harkness, Jan 2007 for HDF5 memory buffering
/  modified4:  Robert Harkness, April 2008
/  modified5:  Matthew Turk, September 2009 for refactoring and removing IO_TYPE
/  modified6:  Michael Kuhlen, October 2010, HDF5 hierarchy
/  modified7:  Nathan Goldbaum, November 2011, Active Particle Support
/
/  PURPOSE:
/
************************************************************************/

//  Input a grid from file pointer fpt

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
#include <assert.h>
#include <cstring>
#include <string>
#include <utility>
#include <vector>
#include "h5utilities.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RepartitionRootGrids.h"
#include "particles/RankParticleStore.h"
#include "ActiveParticle.h"

void my_exit(int status);

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

// HDF5 function prototypes

// function prototypes

int ReadListOfFloats(FILE *fptr, int N, FLOAT floats[]);
int ReadListOfInts(FILE *fptr, int N, int nums[]);

void MHDCTSetupFieldLabels(void);

#ifdef NEW_GRID_IO
namespace enzo::io {

namespace {
struct ReadH5FileCache {
  static constexpr std::size_t kMaxOpen = 8;
  bool active = false;
  std::vector<std::pair<std::string, hid_t>> entries;

  hid_t open_or_get(const char *path) {
    if (!active) {
      return H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    }
    for (std::size_t i = 0; i < entries.size(); ++i) {
      if (entries[i].first == path) {
        return entries[i].second;
      }
    }
    if (entries.size() >= kMaxOpen) {
      H5Fclose(entries.front().second);
      entries.erase(entries.begin());
    }
    const hid_t fid = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid >= 0) {
      entries.emplace_back(path, fid);
    }
    return fid;
  }

  void close_if_uncached(hid_t fid) {
    if (!active && fid >= 0) {
      if (H5Fclose(fid) < 0) {
        ENZO_FAIL("Error in IO");
      }
    }
  }

  void close_all() {
    for (auto &kv : entries) {
      if (kv.second >= 0) {
        H5Fclose(kv.second);
      }
    }
    entries.clear();
  }
};

ReadH5FileCache &read_h5_cache() noexcept {
  static ReadH5FileCache cache;
  return cache;
}
}  // namespace

void BeginGroupReadH5Cache() noexcept {
  read_h5_cache().active = true;
}

void EndGroupReadH5Cache() noexcept {
  ReadH5FileCache &c = read_h5_cache();
  c.close_all();
  c.active = false;
}

}  // namespace enzo::io

int grid::Group_ReadGrid(FILE *fptr, int GridID, hid_t file_id, char DataFilename[], int ReadText,
                         int ReadData, bool ReadParticlesOnly, int ReadEverything) {
  int i, j, field, size, active_size;
  char name[MAX_LINE_LENGTH];
  char unused_string[MAX_LINE_LENGTH];
  char procfilename[MAX_LINE_LENGTH];

  int ActiveDim[MAX_DIMENSION];

  hid_t group_id = -1, dset_id = -1, old_fields = -1, attr_id = -1;

  hsize_t OutDims[MAX_DIMENSION];
  hsize_t FullOutDims[MAX_DIMENSION];
  hsize_t TempIntArray[MAX_DIMENSION];

  herr_t h5_status = 0;
  herr_t h5_error = -1;

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif

  int ReadOnlyActive = TRUE;
  if ((ReadEverything == TRUE) || (ReadGhostZones == TRUE)) {
    ReadOnlyActive = FALSE;
  }

  if (ReadText && HierarchyFileInputFormat == 1) {
    /* Read general grid class data */

    if (enzo::fscan_param_line(fptr, "GridRank", GridRank) != 1) {
      ENZO_FAIL("Error reading GridRank.");
    }

    /* make sure quantities defined at least for 3d */

    for (int dim = GridRank; dim < 3; dim++) {
      GridDimension[dim] = 1;
      GridStartIndex[dim] = 0;
      GridEndIndex[dim] = 0;
    }

    if (fscanf(fptr, "GridDimension = ") != 0) {
      ENZO_FAIL("Error reading GridDimension(0).");
    }

    if (ReadListOfInts(fptr, GridRank, GridDimension) == FAIL) {
      ENZO_FAIL("Error reading GridDimension(1).");
    }

    fscanf(fptr, "GridStartIndex = ");

    if (ReadListOfInts(fptr, GridRank, GridStartIndex) == FAIL) {
      ENZO_FAIL("Error reading GridStartIndex.");
    }

    fscanf(fptr, "GridEndIndex = ");

    if (ReadListOfInts(fptr, GridRank, GridEndIndex) == FAIL) {
      ENZO_FAIL("Error reading GridEndIndex.");
    }

    fscanf(fptr, "GridLeftEdge = ");

    if (ReadListOfFloats(fptr, GridRank, GridLeftEdge) == FAIL) {
      ENZO_FAIL("Error reading GridLeftEdge.");
    }

    fscanf(fptr, "GridRightEdge = ");

    if (ReadListOfFloats(fptr, GridRank, GridRightEdge) == FAIL) {
      ENZO_FAIL("Error reading GridRightEdge.");
    }

    if (enzo::fscan_param_line(fptr, "Time", Time) != 1) {
      ENZO_FAIL("Error reading Time.");
    }
    if (ReadEverything == TRUE && (enzo::fscan_param_line(fptr, "OldTime", OldTime) != 1)) {
      ENZO_FAIL("Error reading OldTime.");
    }

    if (enzo::fscan_param_line(fptr, "SubgridsAreStatic", SubgridsAreStatic) != 1) {
      ENZO_FAIL("Error reading SubgridsAreStatic.");
    }

    /* Read baryon field quantities. */

    if (enzo::fscan_param_line(fptr, "NumberOfBaryonFields", NumberOfBaryonFields) != 1) {
      ENZO_FAIL("Error reading NumberOfBaryonFields.");
    }
    if (NumberOfBaryonFields > 0) {
      fscanf(fptr, "FieldType = ");

      if (ReadListOfInts(fptr, NumberOfBaryonFields, FieldType) == FAIL) {
        ENZO_FAIL("Error reading FieldType.");
      }

      fgetpos(fptr, &BaryonFileNamePosition);  //AK

      if (enzo::fscan_param_str(fptr, "BaryonFileName", procfilename, MAX_LINE_LENGTH) != 1) {
        ENZO_FAIL("Error reading BaryonFileName.");
      }

      // Read in hydro parameters but set to NULL since these should
      // come from the simulation parameter file.
      enzo::fscan_param_str(fptr, "CourantSafetyNumber", unused_string, MAX_LINE_LENGTH);
      enzo::fscan_param_str(fptr, "PPMFlatteningParameter", unused_string, MAX_LINE_LENGTH);
      enzo::fscan_param_str(fptr, "PPMDiffusionParameter", unused_string, MAX_LINE_LENGTH);
      enzo::fscan_param_str(fptr, "PPMSteepeningParameter", unused_string, MAX_LINE_LENGTH);
    }

    /* 3) Read particle info */

    if (enzo::fscan_param_line(fptr, "NumberOfParticles", NumberOfParticles) != 1) {
      ENZO_FAIL("error reading NumberOfParticles.");
    }

    /* Read in the number of active particles from the next line.  If fscanf returns 1, we have a dataset
       from after the active particles were added and thus we have a couple of extra lines of text that 
       need to be read (but which are not currently used).  If fscanf does not return 1 this particular line 
       doesn't have any active particle information in it, and thus we have to manually set NumberOfActiveParticles
       to zero. */
    if (enzo::fscan_param_line(fptr, "NumberOfActiveParticles", NumberOfActiveParticles) == 1) {
      // read but unused
      fgets(unused_string, MAX_LINE_LENGTH, fptr);
      fgets(unused_string, MAX_LINE_LENGTH, fptr);
    } else {
      // manually set number of active particles to zero (for simulations from the pre-AP era)
      NumberOfActiveParticles = 0;
    }

    if ((NumberOfParticles > 0) || (NumberOfActiveParticles > 0)) {
      /* Read particle file name. */

      if (enzo::fscan_param_str(fptr, "ParticleFileName", procfilename, MAX_LINE_LENGTH) != 1) {
        ENZO_FAIL("Error reading ParticleFileName.");
      }
    }

    /* 4) Read gravity info */

    if (SelfGravity) {
      // Don't fail if not there because self-gravity may be turned on during restart. In that
      // case, we set the gravity boundary in Group_ReadDataHierarchy().
      enzo::fscan_param_line(fptr, "GravityBoundaryType", GravityBoundaryType);
    }

    // If HierarchyFile has different Ghostzones (which should be a parameter not a macro ...)
    // (useful in a restart with different hydro/mhd solvers)
    int ghosts = NumberOfGhostZones;
    if (GridStartIndex[0] != ghosts) {
      if (GridID < 2)
        enzo::print(stderr,
                    "Grid_Group_ReadGrid: Adjusting Ghostzones which in the hierarchy file did not "
                    "match the selected HydroMethod.\n");
      for (int dim = 0; dim < GridRank; dim++) {
        GridDimension[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1 + 2 * ghosts;
        GridStartIndex[dim] = ghosts;
        GridEndIndex[dim] = GridStartIndex[dim] + GridDimension[dim] - 1 - 2 * ghosts;
        if (GridID < 2)
          enzo::print(stderr, "dim: GridStart,GridEnd,GridDim:  {}: {} {} {}\n", dim,
                      GridStartIndex[dim], GridEndIndex[dim], GridDimension[dim]);
      }
    }

  }  // (if (ReadText && HierarchyFileInputFormat == 1) )

  // if HDF5 Hierarchy file, then copy DataFilename (read in
  // Grid::ReadHierarchyInformationHDF5.C) to procfilename
  if (HierarchyFileInputFormat % 2 == 0) {
    enzo::copy_str(procfilename, DataFilename);
  }
  if (!ReadData && procfilename[0] != '\0') {
    enzo::io::SetPendingRootGridFilename(procfilename);
  }

  enzo::format_to_buf(name, MAX_LINE_LENGTH - 1, "/Grid{:08d}", GridID);

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    //
    // Set up metadata for MHD.
    //
    MHDCTSetupFieldLabels();
    this->MHD_SetupDims();
  }

  if (NumberOfBaryonFields > 0 && ReadData && !ReadParticlesOnly &&
      (MyProcessorNumber == ProcessorNumber)) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
    file_id = enzo::io::read_h5_cache().open_or_get(procfilename);
    if (file_id == h5_error)
      ENZO_VFAIL("Error opening {}", procfilename)
#endif

    group_id = H5Gopen(file_id, name);
    if (group_id == h5_error)
      ENZO_VFAIL("Error opening group {}", name)

    /* fill in ActiveDim for dims up to 3d */

    for (int dim = 0; dim < 3; dim++)
      ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;

    /* check dimensions of HDF file against this grid
       (note: we don't bother to check the coordinate arrays)  */

    size = 1;
    active_size = 1;

    for (int dim = 0; dim < GridRank; dim++) {
      size *= GridDimension[dim];
      active_size *= ActiveDim[dim];
    }

    //  CAUTION - are the coordinates reversed?

    for (int dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
      FullOutDims[GridRank - dim - 1] = GridDimension[dim];
    }

    /* reuse temporary active-zone read buffer across grids */

    thread_local std::vector<Real> active_read_buf;
    if (static_cast<std::size_t>(active_size) > active_read_buf.size()) {
      active_read_buf.resize(static_cast<std::size_t>(active_size));
    }
    Real *temp = active_read_buf.data();

    if (ReadEverything == TRUE) {
      old_fields = H5Gopen(group_id, "OldFields");
      if (old_fields == h5_error)
        ENZO_FAIL("Error opening OldFields group");
      FLOAT dtFixedCopy;
      readAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "Time", &this->Time, TRUE);
      readAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "OldTime", &this->OldTime, TRUE);
      readAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "dtFixed", &dtFixedCopy, TRUE);
      this->dtFixed = dtFixedCopy;
    }

    /* Read observed cost */

    H5E_BEGIN_TRY {
      attr_id = H5Aopen_name(group_id, "ObservedCost");
    }
    H5E_END_TRY
    if (attr_id != h5_error) {
      H5Aclose(attr_id);
      readAttribute(group_id, enzo::hdf5_mem_type<Real>(), "ObservedCost", this->ObservedCost,
                    TRUE);
    } else {
      for (i = 0; i < MAX_COMPUTE_TIMERS; i++)
        this->ObservedCost[i] = FLOAT_UNDEFINED;
    }

    /* loop over fields, reading each one; pre-reserve capacity for pending
       restart RT/feedback fields so RadiativeTransferInitialize avoids
       reallocating and copying every grid's baryon slab. */
    const int extra_rt_fields =
        enzo::rt::ComputePendingRestartFields(FieldType, NumberOfBaryonFields);
    int cap_fields = NumberOfBaryonFields + extra_rt_fields;
    if (cap_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
      cap_fields = MAX_NUMBER_OF_BARYON_FIELDS;
    }
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true, cap_fields);
    if (ReadOnlyActive == FALSE) {
      this->AllocateOldBaryonSlab(NumberOfBaryonFields, size, true);
    }

    const bool check_obsolete_rt =
        (ReadOnlyActive == TRUE) &&
        (RadiativeTransfer || RadiativeTransferFLD || StarParticleFeedback);
    auto is_obsolete_rt_field = [&]([[maybe_unused]] int ft) noexcept -> bool {
      if (!check_obsolete_rt) {
        return false;
      }
#ifdef TRANSFER
      if (ft == gammaHeI || ft == gammaHeII) {
        return true;
      }
      if (RadiativeTransferHydrogenOnly == TRUE && (ft == kphHeI || ft == kphHeII)) {
        return true;
      }
      if (RadiativeTransferOutputRaySegments == FALSE && ft == RaySegments) {
        return true;
      }
      if (!enzo::rt::NeedsHMRadiationField() && ft == kphHM) {
        return true;
      }
      if (!enzo::rt::NeedsH2IIRadiationField() && ft == kdissH2II) {
        return true;
      }
#endif
      return false;
    };

    const int nx_act = GridEndIndex[0] - GridStartIndex[0] + 1;
    const std::size_t row_bytes = static_cast<std::size_t>(nx_act) * sizeof(Real);
    const std::size_t dst_stride_y = static_cast<std::size_t>(GridDimension[0]);
    const std::size_t dst_stride_z = dst_stride_y * static_cast<std::size_t>(GridDimension[1]);
    const std::size_t src_stride_y = static_cast<std::size_t>(ActiveDim[0]);
    const std::size_t src_stride_z = src_stride_y * static_cast<std::size_t>(ActiveDim[1]);
    const std::size_t active_bytes = static_cast<std::size_t>(active_size) * sizeof(Real);

    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (ReadOnlyActive == TRUE) {
        if (is_obsolete_rt_field(FieldType[field])) {
          if (field < 64 && BaryonSlab_ != NULL && IsSlabOwnedBaryonPtr(BaryonField[field])) {
            ZeroBaryonFieldMask_ |= (std::uint64_t(1) << field);
          }
          continue;
        }
        this->read_dataset(GridRank, OutDims, DataLabel[field], group_id,
                           enzo::hdf5_mem_type<Real>(), (void *)temp, FALSE, NULL, NULL);
        /* Fast bit-exact all-zero scan on L1-hot temp buffer: skips copying zeros into
           already-zeroed BaryonField[field] and records field in ZeroBaryonFieldMask_ so
           first GPU RequireOnDevice uses cuMemsetD8 instead of PCIe H2D. */
        const auto *raw = reinterpret_cast<const std::uint8_t *>(temp);
        const std::size_t n_u64 = active_bytes / sizeof(std::uint64_t);
        std::uint64_t or_bits = 0;
        const auto *u64p = reinterpret_cast<const std::uint64_t *>(raw);
        for (std::size_t u = 0; u < n_u64; ++u) {
          or_bits |= u64p[u];
          if (or_bits != 0) {
            break;
          }
        }
        if (or_bits == 0) {
          for (std::size_t b = n_u64 * sizeof(std::uint64_t); b < active_bytes; ++b) {
            or_bits |= raw[b];
          }
        }
        if (or_bits == 0) {
          if (field < 64 && BaryonSlab_ != NULL && IsSlabOwnedBaryonPtr(BaryonField[field])) {
            ZeroBaryonFieldMask_ |= (std::uint64_t(1) << field);
          }
          continue;
        }
        Real *dst_base = BaryonField[field];
        for (int kk = GridStartIndex[2]; kk <= GridEndIndex[2]; kk++) {
          const std::size_t dst_z = static_cast<std::size_t>(kk) * dst_stride_z +
                                    static_cast<std::size_t>(GridStartIndex[0]);
          const std::size_t src_z =
              static_cast<std::size_t>(kk - GridStartIndex[2]) * src_stride_z;
          for (int jj = GridStartIndex[1]; jj <= GridEndIndex[1]; jj++) {
            const std::size_t dst_off = dst_z + static_cast<std::size_t>(jj) * dst_stride_y;
            const std::size_t src_off =
                src_z + static_cast<std::size_t>(jj - GridStartIndex[1]) * src_stride_y;
            std::memcpy(dst_base + dst_off, temp + src_off, row_bytes);
          }
        }
      } else {
        this->read_dataset(GridRank, FullOutDims, DataLabel[field], group_id,
                           enzo::hdf5_mem_type<Real>(), BaryonField[field], FALSE, NULL, NULL);

        if (ReadEverything == TRUE)
          this->read_dataset(GridRank, FullOutDims, DataLabel[field], old_fields,
                             enzo::hdf5_mem_type<Real>(), OldBaryonField[field], FALSE, NULL, NULL);
      }

    }  // end: loop over fields

    if (ReadEverything == TRUE) {
      h5_status = H5Gclose(old_fields);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error closing OldFields group");
      }
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      //
      // Define some local variables for MHD.
      //
      if (MyProcessorNumber == ProcessorNumber) {
        int MHDActive[3];
        hsize_t MHDOutDims[3];
        int BiggieSize = (GridDimension[0] + 1) * (GridDimension[1] + 1) * (GridDimension[2] + 1);
        Real *MHDtmp = new Real[BiggieSize];

        this->AllocateMHDSlab(true);

        //
        // Read Magnetic Field.
        //
        for (field = 0; field < 3; field++) {
          for (int dim = 0; dim < 3; dim++)
            MHDActive[dim] = MHDEndIndex[field][dim] - MHDStartIndex[field][dim] + 1;

          for (int dim = 0; dim < GridRank; dim++)
            MHDOutDims[GridRank - dim - 1] = MHDActive[dim];

          if (MagneticField[field] == NULL) {
            ENZO_FAIL("ReadGridHDF5: Not enough memory! Lost it on the MagneticField read.");
          }

          this->read_dataset(GridRank, MHDOutDims, MHDLabel[field], group_id,
                             enzo::hdf5_mem_type<Real>(), (void *)MHDtmp, TRUE,
                             MagneticField[field], MHDActive, MHDStartIndex[field],
                             MHDEndIndex[field], MagneticDims[field]);

        }  //End Read Magnetic Field
        //allocate centeredB and ElectricField

        if (this->CenterMagneticField() == FAIL)
          ENZO_FAIL("error with CenterMagneticField , second call.");

        delete[] MHDtmp;

      }  //processor
    }

  }  // end:   if (NumberOfBaryonFields > 0 && ReadData &&
  //      (MyProcessorNumber == ProcessorNumber)) {

  if (HydroMethod ==
      MHD_RK) {  // This is the MHD with Dedner divergence cleaning that needs an extra field

    /* if we restart from a different solvers output without a Phi Field create here and set to zero */
    int PhiNum;
    if ((PhiNum = FindField(PhiField, FieldType, NumberOfBaryonFields)) < 0) {
      enzo::print(stderr, "Starting with Dedner MHD method with no Phi field. \n");
      enzo::print(stderr, "Adding it in Grid_ReadGrid.C \n");
      const char *PhiName = "Phi";
      PhiNum = NumberOfBaryonFields;
      int PhiToAdd = PhiField;
      this->AddFields(&PhiToAdd, 1);
      DataLabel[PhiNum] = PhiName;
    }

    /* if we restart from a different solvers output without a Phi_pField and yet want to use the divergence cleaning, create here and set to zero */
    if (UsePoissonDivergenceCleaning) {
      int Phi_pNum;
      if ((Phi_pNum = FindField(Phi_pField, FieldType, NumberOfBaryonFields)) < 0) {
        enzo::print(stderr, "Want to use divergence cleaning with no Phi_p field. \n");
        enzo::print(stderr, "Adding it in Grid_ReadGrid.C \n");
        const char *Phi_pName = "Phi_p";
        Phi_pNum = NumberOfBaryonFields;
        int Phi_pToAdd = Phi_pField;
        this->AddFields(&Phi_pToAdd, 1);
        DataLabel[Phi_pNum] = Phi_pName;
      }
    }
  } /* if HydroMethod == MHD */

  /* Check if potential field needs to be added because ComputePotential was
     turned on in after restart */

  if (WritePotential || ComputePotential) {
    int GravNum = FindField(GravPotential, FieldType, NumberOfBaryonFields);
    if (GravNum < 0) {
      const char *GPotName = "Grav_Potential";
      int GravToAdd = GravPotential;
      GravNum = NumberOfBaryonFields;
      this->AddFields(&GravToAdd, 1);
      if (DataLabel[GravNum] == NULL) {
        if (debug)
          enzo::print(stdout, "Adding Grav_Potential field.\n");
        DataLabel[GravNum] = GPotName;
      }
    }
  }

  /* Compute Flux quantities */

  this->PrepareGridDerivedQuantities();

  if (NumberOfParticles > 0 && ReadData && (MyProcessorNumber == ProcessorNumber)) {
    /* Open file if not already done (note: particle name must = grid name). */

    if (group_id < 0) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
      file_id = enzo::io::read_h5_cache().open_or_get(procfilename);
      if (file_id == h5_error)
        ENZO_VFAIL("Error opening file {}", name)
#endif

      group_id = H5Gopen(file_id, name);
      if (group_id == h5_error)
        ENZO_VFAIL("Error opening group {}", name)

    }  // end: if (group_id < 0)

    hid_t pmass_probe = h5_error;
    H5E_BEGIN_TRY {
      pmass_probe = H5Dopen(group_id, "particle_mass");
    }
    H5E_END_TRY

    if (pmass_probe == h5_error) {
      // ParticleIOFormat == 1 dump: particle channels live in /RankParticles of procfilename.
      enzo::particles::RankParticleStore::instance().remember_grid_input_source(this, GridID,
                                                                                procfilename);
    } else {
      H5Dclose(pmass_probe);

      /* Allocate room for particles. */

      this->AllocateNewParticles(NumberOfParticles);

      TempIntArray[0] = NumberOfParticles;

      /* Read ParticlePosition. */

      for (int dim = 0; dim < GridRank; dim++) {
        this->read_dataset(1, TempIntArray, ParticlePositionLabel[dim], group_id,
                           enzo::hdf5_mem_type<Coord>(), (void *)ParticlePosition[dim], FALSE);
      }

      /* Read ParticleVelocity. */

      for (int dim = 0; dim < GridRank; dim++) {
        this->read_dataset(1, TempIntArray, ParticleVelocityLabel[dim], group_id,
                           enzo::hdf5_mem_type<Real>(), (void *)ParticleVelocity[dim], FALSE);
      }

      this->read_dataset(1, TempIntArray, "particle_mass", group_id, enzo::hdf5_mem_type<Real>(),
                         (void *)ParticleMass, FALSE);

      /* Read ParticleNumber into temporary buffer and Copy to ParticleNumber. */

      this->read_dataset(1, TempIntArray, "particle_index", group_id, enzo::hdf5_mem_type<PINT>(),
                         (void *)ParticleNumber, FALSE);

      // Read ParticleType if present

      H5E_BEGIN_TRY {
        dset_id = H5Dopen(group_id, "particle_type");
      }
      H5E_END_TRY

      if (ParticleTypeInFile == TRUE && dset_id != h5_error) {
        if (H5Dread(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                    (void *)ParticleType) == h5_error) {
          ENZO_FAIL("Error reading particle_type");
        }
        H5Dclose(dset_id);

        int abs_type;
        for (i = 0; i < NumberOfParticles; i++) {
          abs_type = enzo::abs(ParticleType[i]);
          if (abs_type < PARTICLE_TYPE_GAS || abs_type > NUM_PARTICLE_TYPES - 1) {
            ENZO_VFAIL("file: {}: particle {} has unknown type {}\n", name, i, ParticleType[i])
          }
        }

      } else {
        if (dset_id != h5_error) {
          H5Dclose(dset_id);
        }
        /* Otherwise create the type. */

        for (i = 0; i < NumberOfParticles; i++)
          ParticleType[i] = ReturnParticleType(i);
      }

      /* Read ParticleAttributes. */
      if (AddParticleAttributes) {
        for (j = 0; j < NumberOfParticleAttributes; j++) {
          if (ParticleAttribute[j] == NULL)
            ParticleAttribute[j] = new Real[NumberOfParticles];
          for (i = 0; i < NumberOfParticles; i++)
            ParticleAttribute[j][i] = 0;
        }
      } else {
        for (j = 0; j < NumberOfParticleAttributes; j++) {
          H5E_BEGIN_TRY {
            dset_id = H5Dopen(group_id, ParticleAttributeLabel[j]);
          }
          H5E_END_TRY;

          if (dset_id != h5_error) {
            if (H5Dread(dset_id, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                        (void *)ParticleAttribute[j]) == h5_error) {
              ENZO_VFAIL("Error reading {}", ParticleAttributeLabel[j]);
            }
            H5Dclose(dset_id);
          } else {
            if (ParticleAttribute[j] == NULL)
              ParticleAttribute[j] = new Real[NumberOfParticles];
            for (i = 0; i < NumberOfParticles; i++)
              ParticleAttribute[j][i] = 0;
          }
        }
      }  // ENDELSE add particle attributes
    }

  }  // end: if (NumberOfParticles > 0) && ReadData && (MyProcessorNumber == ProcessorNumber)

  if (NumberOfActiveParticles > 0 && ReadData && (MyProcessorNumber == ProcessorNumber)) {
    /* Open file if not already done (note: particle name must = grid name). */

    if (group_id < 0) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
      file_id = enzo::io::read_h5_cache().open_or_get(procfilename);
      if (file_id == h5_error)
        ENZO_VFAIL("Error opening file {}", name)
#endif

      group_id = H5Gopen(file_id, name);
      if (group_id == h5_error)
        ENZO_VFAIL("Error opening group {}", name)
    }

    /* Open the active particles group */

    hid_t ActiveParticleGroupID = H5Gopen(group_id, "Active Particles");
    if (ActiveParticleGroupID == h5_error) {
      ENZO_FAIL("Error opening Active Particles group");
    }

    /* Loop over enabled active particle types */

    int offset = 0;

    for (i = 0; i < EnabledActiveParticlesCount; i++) {
      /* Instantiate an active particle helper of this type
         This class contains the function that allows us to read from disk */

      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];

      ActiveParticleTypeToEvaluate->ReadParticles(this->ActiveParticles, offset,
                                                  ActiveParticleTypeToEvaluate->particle_name,
                                                  ActiveParticleGroupID);

    }  // end: for EnabledActiveParticlesCount

    h5_status = H5Gclose(ActiveParticleGroupID);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error closing Active Particles group");
    }

    /* Assign the active particle buffer to this grid. */

    Real dx = (GridRightEdge[0] - GridLeftEdge[0]) / (GridEndIndex[0] - GridStartIndex[0] + 1);
    int level = enzo::nint(logf(TopGridDx[0] / dx) / logf(RefineBy));

    for (i = 0; i < NumberOfActiveParticles; i++) {
      this->ActiveParticles[i]->AssignCurrentGrid(this);  // this->ID not defined yet
      this->ActiveParticles[i]->SetLevel(level);
    }

  }  // end: if (NumberOfActiveParticles > 0) && ReadData && (MyProcessorNumber == ProcessorNumber)

  /* Close file. */

  if ((MyProcessorNumber == ProcessorNumber) && ReadData && (group_id >= 0)) {
    if (ReadEverything == TRUE)
      this->ReadExtraFields(group_id);
    h5_status = H5Gclose(group_id);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

#ifndef SINGLE_HDF5_OPEN_ON_INPUT
    enzo::io::read_h5_cache().close_if_uncached(file_id);
#endif
  }

  return SUCCESS;
}
#endif

int grid::read_dataset([[maybe_unused]] int ndims, [[maybe_unused]] hsize_t *dims, const char *name,
                       hid_t group, hid_t data_type, void *read_to, int copy_back_active,
                       Real *copy_to, int *active_dims, int *grid_start_index, int *grid_end_index,
                       int *data_dims) {
  hid_t dset_id;
  herr_t h5_error = -1;
  int j, k;
  /* get data into temporary array */

  dset_id = H5Dopen(group, name);
  if (dset_id == h5_error)
    ENZO_VFAIL("Error opening {}", name)

  herr_t h5_status = H5Dread(dset_id, data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)read_to);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error reading {}", name)

  h5_status = H5Dclose(dset_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing {}", name)

  if (copy_back_active == TRUE) {
    /* copy active region into whole grid row-by-row */

    if (grid_start_index == NULL) {
      grid_start_index = GridStartIndex;
    }
    if (grid_end_index == NULL) {
      grid_end_index = GridEndIndex;
    }
    if (data_dims == NULL) {
      data_dims = GridDimension;
    }

    const int nx_act = grid_end_index[0] - grid_start_index[0] + 1;
    const std::size_t row_bytes = static_cast<std::size_t>(nx_act) * sizeof(Real);
    const std::size_t dst_stride_y = static_cast<std::size_t>(data_dims[0]);
    const std::size_t dst_stride_z = dst_stride_y * static_cast<std::size_t>(data_dims[1]);
    const std::size_t src_stride_y = static_cast<std::size_t>(active_dims[0]);
    const std::size_t src_stride_z = src_stride_y * static_cast<std::size_t>(active_dims[1]);
    const Real *src_base = static_cast<const Real *>(read_to);
    for (k = grid_start_index[2]; k <= grid_end_index[2]; k++) {
      const std::size_t dst_z = static_cast<std::size_t>(k) * dst_stride_z +
                                static_cast<std::size_t>(grid_start_index[0]);
      const std::size_t src_z =
          static_cast<std::size_t>(k - grid_start_index[2]) * src_stride_z;
      for (j = grid_start_index[1]; j <= grid_end_index[1]; j++) {
        std::memcpy(copy_to + dst_z + static_cast<std::size_t>(j) * dst_stride_y,
                    src_base + src_z +
                        static_cast<std::size_t>(j - grid_start_index[1]) * src_stride_y,
                    row_bytes);
      }
    }
  }
  return SUCCESS;
}

int grid::ReadAllFluxes(hid_t grid_node) {
  /* We get the attribute describing to us the number of subgrids. */

  int i;
  hid_t flux_group, subgrid_group;
  hid_t h5_error = -1;
  char name[255];

  readAttribute(grid_node, enzo::hdf5_mem_type<int>(), "NumberOfSubgrids",
                (void *)&this->NumberOfSubgrids, 1);

  /* Now for every subgrid, we read a flux group, and all of its associated
     baryon fields. */

  //fprintf(stderr, "Received NumberOfSubgrids = %" ISYM"\n", this->NumberOfSubgrids);

  this->SubgridFluxStorage = new fluxes *[this->NumberOfSubgrids];

  flux_group = H5Gopen(grid_node, "Fluxes");
  if (flux_group == h5_error)
    ENZO_FAIL("Can't open Fluxes group");

  for (i = 0; i < this->NumberOfSubgrids; i++) {
    enzo::format_to_buf(name, 254, "Subgrid{:08d}", i);
    subgrid_group = H5Gopen(flux_group, name);
    if (subgrid_group == h5_error)
      ENZO_VFAIL("IO Problem opening {}", name)

    this->SubgridFluxStorage[i] = new fluxes;
    this->ReadFluxGroup(subgrid_group, this->SubgridFluxStorage[i]);
    H5Gclose(subgrid_group);
  }
  H5E_BEGIN_TRY {
    subgrid_group = H5Gopen(flux_group, "BoundaryFluxes");
  }
  H5E_END_TRY
  if (subgrid_group != h5_error) {
    this->BoundaryFluxes = new fluxes;
    this->ReadFluxGroup(subgrid_group, this->BoundaryFluxes);
    H5Gclose(subgrid_group);
  }
  H5Gclose(flux_group);

  return SUCCESS;
}

int grid::ReadFluxGroup(hid_t flux_group, fluxes *fluxgroup) {
  hid_t h5_error = -1;
  hid_t axis_group = h5_error;
  hid_t left_group, right_group;
  int j, field, dim;
  hsize_t size;

  char name[255];

  for (dim = 0; dim < GridRank; dim++) {
    /* compute size (in floats) of flux storage */

    enzo::format_to_buf(name, 254, "Axis{}", dim);
    axis_group = H5Gopen(flux_group, name);
    if (axis_group == h5_error)
      ENZO_VFAIL("Can't open {}", name)

    size = 1;

    left_group = H5Gopen(axis_group, "Left");
    if (left_group == h5_error) {
      ENZO_FAIL("IO Problem with Left");
    }

    right_group = H5Gopen(axis_group, "Right");
    if (right_group == h5_error) {
      ENZO_FAIL("IO Problem with Right");
    }

    readAttribute(left_group, enzo::hdf5_mem_type<std::int64_t>(), "StartIndex",
                  fluxgroup->LeftFluxStartGlobalIndex[dim], TRUE);
    readAttribute(left_group, enzo::hdf5_mem_type<std::int64_t>(), "EndIndex",
                  fluxgroup->LeftFluxEndGlobalIndex[dim], TRUE);

    readAttribute(right_group, enzo::hdf5_mem_type<std::int64_t>(), "StartIndex",
                  fluxgroup->RightFluxStartGlobalIndex[dim], TRUE);
    readAttribute(right_group, enzo::hdf5_mem_type<std::int64_t>(), "EndIndex",
                  fluxgroup->RightFluxEndGlobalIndex[dim], TRUE);

    for (j = 0; j < GridRank; j++) {
      size *= fluxgroup->LeftFluxEndGlobalIndex[dim][j] -
              fluxgroup->LeftFluxStartGlobalIndex[dim][j] + 1;
    }

    for (field = 0; field < NumberOfBaryonFields; field++) {
      /* For now our use case ensures these will always exist forever
         and if they don't, we need a hard failure. */
      /* Note also that if you pass a pre-initialized fluxgroup, this will leak
         memory. */
      fluxgroup->LeftFluxes[field][dim] = new Real[size];
      fluxgroup->RightFluxes[field][dim] = new Real[size];

      this->read_dataset(1, &size, DataLabel[field], left_group, enzo::hdf5_mem_type<Real>(),
                         (void *)fluxgroup->LeftFluxes[field][dim], FALSE);

      this->read_dataset(1, &size, DataLabel[field], right_group, enzo::hdf5_mem_type<Real>(),
                         (void *)fluxgroup->RightFluxes[field][dim], FALSE);
    }
    for (field = NumberOfBaryonFields; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
      fluxgroup->LeftFluxes[field][dim] = NULL;
      fluxgroup->RightFluxes[field][dim] = NULL;
    }

    H5Gclose(left_group);
    H5Gclose(right_group);
    H5Gclose(axis_group);
  }

  return SUCCESS;
}

int grid::ReadExtraFields(hid_t group_id) {
  hid_t acc_node;
  hid_t h5_error = -1;
  int size, dim;
  hsize_t FullOutDims[MAX_DIMENSION];
  hsize_t GMFOutDims[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    FullOutDims[GridRank - dim - 1] = GridDimension[dim];
  }

  H5E_BEGIN_TRY {
    acc_node = H5Gopen(group_id, "Acceleration");
  }
  H5E_END_TRY
  /* We just check for existence, because for SOME REASON grids don't
     know their own level. */
  if (acc_node != h5_error) {
    char acc_name[255];
    size = 1;
    for (dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];
    this->AllocateAccelSlab(size, true);
    for (dim = 0; dim < GridRank; dim++) {
      enzo::format_to_buf(acc_name, 254, "AccelerationField{}", dim);
      this->read_dataset(GridRank, FullOutDims, acc_name, acc_node, enzo::hdf5_mem_type<Real>(),
                         (void *)AccelerationField[dim], FALSE, NULL, NULL);
    }
    H5Gclose(acc_node);
  }
  H5E_BEGIN_TRY {
    acc_node = H5Dopen(group_id, "GravitatingMassField");
  }
  H5E_END_TRY
  if (acc_node != h5_error) {
    H5Dclose(acc_node);
    this->InitializeGravitatingMassField(RefineBy);
    size = 1;
    for (dim = 0; dim < GridRank; dim++) {
      size *= GravitatingMassFieldDimension[dim];
      GMFOutDims[GridRank - dim - 1] = GravitatingMassFieldDimension[dim];
    }
    this->AllocateGravMassSlab(size, false);
    this->read_dataset(GridRank, GMFOutDims, "GravitatingMassField", group_id,
                       enzo::hdf5_mem_type<Real>(), (void *)this->GravitatingMassField, FALSE);
  }

  H5E_BEGIN_TRY {
    acc_node = H5Dopen(group_id, "PotentialField");
  }
  H5E_END_TRY
  if (acc_node != h5_error) {
    H5Dclose(acc_node);
    size = 1;
    for (dim = 0; dim < GridRank; dim++) {
      size *= GravitatingMassFieldDimension[dim];
      GMFOutDims[GridRank - dim - 1] = GravitatingMassFieldDimension[dim];
    }
    this->AllocatePotentialSlab(size, false);
    this->read_dataset(GridRank, GMFOutDims, "PotentialField", group_id,
                       enzo::hdf5_mem_type<Real>(), (void *)this->PotentialField, FALSE);
  }

  this->ReadAllFluxes(group_id);
  return SUCCESS;
}
