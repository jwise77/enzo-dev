/***********************************************************************
/
/  INITIALIZE CLOUDY COOLING
/
/  written by: Britton Smith
/  date:       November, 2005
/  modified1:  May, 2009
/              Converted Cloudy table format from ascii to hdf5.
/
/  PURPOSE:  Read in heating, cooling, and mean molecular weight values 
/            from file.
/  Rank = 1: interpolate over temperature.
/  Rank = 2: interpolate over density and temperature.
/  Rank = 3: interpolate over density, metallicity, and temperature.
/  Rank = 4: interpolate over density, metallicity, electron fraction, 
/            and temperature.
/  Rank = 5: interpolate over density, metallicity, electron fraction, 
/            redshift (for Haardt Madau background), and temperature.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include "hdf5.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

#define SMALL_LOG_VALUE -99.0

/**************************** Functions Prototypes ******************************/

// Initialize Cloudy Cooling
int InitializeCloudyCooling(FLOAT Time) {
  FLOAT a = 1, dadt;
  int q, w;
  double *temp_data;
  std::int64_t temp_int;
  std::int64_t *temp_int_arr;
  char parameter_name[MAX_LINE_LENGTH];

  // Initialize things needed even if cloudy cooling is not used.

  CloudyCoolingData.CloudyCoolingGridParameters = new Real *[CLOUDY_COOLING_MAX_DIMENSION];
  CloudyCoolingData.CloudyCoolingGridDimension = new int[CLOUDY_COOLING_MAX_DIMENSION];
  for (q = 0; q < CLOUDY_COOLING_MAX_DIMENSION; q++) {
    CloudyCoolingData.CloudyCoolingGridDimension[q] = 0;
  }

  // Zero arrays if cloudy cooling not used.

  if (MetalCooling != CLOUDY_METAL_COOLING) {
    CloudyCoolingData.CloudyCoolingGridRank = 0;
    return SUCCESS;
  }

  if (debug) {
    enzo::print(stderr, "Initializing Cloudy cooling.\n");
    enzo::print(stderr, "CloudyCoolingGridFile: {}.\n", CloudyCoolingData.CloudyCoolingGridFile);
    enzo::print(stderr, "IncludingCloudyHeating: {}.\n", CloudyCoolingData.IncludeCloudyHeating);
    enzo::print(stderr, "CMBTemperatureFloor: {}.\n", CloudyCoolingData.CMBTemperatureFloor);
  }

  /* If using cosmology, compute the expansion factor and get units. */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in CosmologyComputeExpansionFactors.\n");
      return FAIL;
    }

    aUnits = 1.0 / (1.0 + InitialRedshift);
  }

  /* Get conversion units. */

  double tbase1 = TimeUnits;
  double xbase1 = LengthUnits / (a * aUnits);
  double dbase1 = DensityUnits * enzo::pow(a * aUnits, 3);
  double CoolUnit = (enzo::pow(aUnits, 5) * enzo::pow(xbase1, 2) * enzo::pow(mh, 2)) /
                    (enzo::pow(tbase1, 3) * dbase1);

  // Read cooling data from HDF5 file on rank 0 only and broadcast to all ranks.

  std::int32_t read_ok = 1;
  if (enzo::is_mpi_root()) {
    hid_t file_id = -1, cooling_dset_id = -1, dset_id = -1, attr_id = -1;
    herr_t status = 0;
    herr_t h5_error = -1;

    auto read_root_hdf5 = [&]() -> bool {
      auto close_cooling_and_file = [&]() {
        if (cooling_dset_id >= 0) {
          H5Dclose(cooling_dset_id);
          cooling_dset_id = -1;
        }
        if (file_id >= 0) {
          H5Fclose(file_id);
          file_id = -1;
        }
      };

      if (debug)
        enzo::print(stderr, "Reading Cloudy data from {}.\n",
                    CloudyCoolingData.CloudyCoolingGridFile);
      file_id = H5Fopen(CloudyCoolingData.CloudyCoolingGridFile, H5F_ACC_RDONLY, H5P_DEFAULT);
      if (file_id == h5_error) {
        enzo::print(stderr, "Can't open Cloudy file {}.\n",
                    CloudyCoolingData.CloudyCoolingGridFile);
        return false;
      }

      // Open cooling dataset (native Enzo layout or Grackle HDF5 layout) and get grid dimensions.
      bool grackle_layout = false;
      H5E_BEGIN_TRY {
        cooling_dset_id = H5Dopen(file_id, "/Cooling");
      }
      H5E_END_TRY;
      if (cooling_dset_id == h5_error) {
        H5E_BEGIN_TRY {
          cooling_dset_id = H5Dopen(file_id, "/CoolingRates/Metals/Cooling");
        }
        H5E_END_TRY;
        if (cooling_dset_id == h5_error) {
          enzo::print(stderr, "Can't open Cooling in {}.\n",
                      CloudyCoolingData.CloudyCoolingGridFile);
          close_cooling_and_file();
          return false;
        }
        grackle_layout = true;
      }

      // Grid rank.
      attr_id = H5Aopen_name(cooling_dset_id, "Rank");
      if (attr_id == h5_error) {
        enzo::print(stderr, "Failed to open Rank attribute in Cooling dataset.\n");
        close_cooling_and_file();
        return false;
      }
      status = H5Aread(attr_id, enzo::hdf5_mem_type<std::int64_t>(), &temp_int);
      H5Aclose(attr_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read Rank attribute in Cooling dataset.\n");
        close_cooling_and_file();
        return false;
      }
      CloudyCoolingData.CloudyCoolingGridRank = (int)temp_int;
      if (CloudyCoolingData.CloudyCoolingGridRank > CLOUDY_COOLING_MAX_DIMENSION) {
        enzo::print(stderr,
                    "Error: rank of Cloudy cooling data must be less than or equal to {}.\n",
                    CLOUDY_COOLING_MAX_DIMENSION);
        close_cooling_and_file();
        return false;
      }
      if (debug)
        enzo::print(stderr, "Cloudy cooling grid rank: {}.\n",
                    CloudyCoolingData.CloudyCoolingGridRank);

      // Grid dimension.
      temp_int_arr = new std::int64_t[CloudyCoolingData.CloudyCoolingGridRank];
      attr_id = H5Aopen_name(cooling_dset_id, "Dimension");
      if (attr_id == h5_error) {
        enzo::print(stderr, "Failed to open Dimension attribute in Cooling dataset.\n");
        delete[] temp_int_arr;
        close_cooling_and_file();
        return false;
      }
      status = H5Aread(attr_id, enzo::hdf5_mem_type<std::int64_t>(), temp_int_arr);
      H5Aclose(attr_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read Dimension attribute in Cooling dataset.\n");
        delete[] temp_int_arr;
        close_cooling_and_file();
        return false;
      }
      if (debug)
        enzo::print(stderr, "Cloudy cooling grid dimensions:");
      for (q = 0; q < CloudyCoolingData.CloudyCoolingGridRank; q++) {
        CloudyCoolingData.CloudyCoolingGridDimension[q] = (int)temp_int_arr[q];
        if (debug)
          enzo::print(stderr, " {}", CloudyCoolingData.CloudyCoolingGridDimension[q]);
      }
      if (debug)
        enzo::print(stderr, ".\n");
      delete[] temp_int_arr;

      // Read Cooling data.
      CloudyCoolingData.CloudyDataSize = 1;
      for (q = 0; q < CloudyCoolingData.CloudyCoolingGridRank; q++) {
        CloudyCoolingData.CloudyDataSize *= CloudyCoolingData.CloudyCoolingGridDimension[q];
      }
      temp_data = new double[CloudyCoolingData.CloudyDataSize];

      status = H5Dread(cooling_dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL,
                       H5P_DEFAULT, temp_data);
      if (debug)
        enzo::print(stderr, "Reading Cloudy Cooling dataset.\n");
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read Cooling dataset.\n");
        delete[] temp_data;
        close_cooling_and_file();
        return false;
      }

      CloudyCoolingData.CloudyCooling = new Real[CloudyCoolingData.CloudyDataSize];
      for (q = 0; q < CloudyCoolingData.CloudyDataSize; q++) {
        CloudyCoolingData.CloudyCooling[q] =
            temp_data[q] > 0 ? (Real)log10(temp_data[q]) : (Real)SMALL_LOG_VALUE;
        // Convert to code units.
        CloudyCoolingData.CloudyCooling[q] -= log10(CoolUnit);
      }
      delete[] temp_data;

      if (!grackle_layout) {
        status = H5Dclose(cooling_dset_id);
        cooling_dset_id = -1;
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close Cooling dataset.\n");
          close_cooling_and_file();
          return false;
        }
      }

      // Read Heating data.
      if (CloudyCoolingData.IncludeCloudyHeating > 0) {
        temp_data = new double[CloudyCoolingData.CloudyDataSize];

        const char *heating_path = grackle_layout ? "/CoolingRates/Metals/Heating" : "/Heating";
        dset_id = H5Dopen(file_id, heating_path);
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open {} in {}.\n", heating_path,
                      CloudyCoolingData.CloudyCoolingGridFile);
          delete[] temp_data;
          close_cooling_and_file();
          return false;
        }

        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         temp_data);
        if (debug)
          enzo::print(stderr, "Reading Cloudy Heating dataset.\n");
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read Heating dataset.\n");
          delete[] temp_data;
          H5Dclose(dset_id);
          close_cooling_and_file();
          return false;
        }

        CloudyCoolingData.CloudyHeating = new Real[CloudyCoolingData.CloudyDataSize];
        for (q = 0; q < CloudyCoolingData.CloudyDataSize; q++) {
          CloudyCoolingData.CloudyHeating[q] =
              temp_data[q] > 0 ? (Real)log10(temp_data[q]) : (Real)SMALL_LOG_VALUE;
          // Convert to code units.
          CloudyCoolingData.CloudyHeating[q] -= log10(CoolUnit);
        }
        delete[] temp_data;

        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close Heating dataset.\n");
          close_cooling_and_file();
          return false;
        }
      }

      // Read in grid parameters.
      for (q = 0; q < CloudyCoolingData.CloudyCoolingGridRank; q++) {
        if (q < CloudyCoolingData.CloudyCoolingGridRank - 1) {
          // Grackle stores axis names as attributes without a leading slash.
          if (grackle_layout) {
            enzo::format_to_buf(parameter_name, "Parameter{}", (q + 1));
          } else {
            enzo::format_to_buf(parameter_name, "/Parameter{}", (q + 1));
          }
        } else {
          if (grackle_layout) {
            enzo::format_to_buf(parameter_name, "Temperature");
          } else {
            enzo::format_to_buf(parameter_name, "/Temperature");
          }
        }

        temp_data = new double[CloudyCoolingData.CloudyCoolingGridDimension[q]];

        // Grackle HDF5 stores axis grids as attributes on the cooling dataset;
        // legacy Enzo stores them as root-level datasets with a leading slash.
        if (grackle_layout) {
          attr_id = H5Aopen_name(cooling_dset_id, parameter_name);
          if (attr_id == h5_error) {
            enzo::print(stderr, "Can't open {} attribute in {}.\n", parameter_name,
                        CloudyCoolingData.CloudyCoolingGridFile);
            delete[] temp_data;
            close_cooling_and_file();
            return false;
          }

          status = H5Aread(attr_id, enzo::hdf5_mem_type<double>(), temp_data);
          H5Aclose(attr_id);
          if (debug)
            enzo::print(stderr, "Reading Cloudy {} attribute.\n", parameter_name);
          if (status == h5_error) {
            enzo::print(stderr, "Failed to read {} attribute.\n", parameter_name);
            delete[] temp_data;
            close_cooling_and_file();
            return false;
          }
        } else {
          // Legacy Enzo layout: read axis grid from a separate dataset and close it.
          dset_id = H5Dopen(file_id, parameter_name);
          if (dset_id == h5_error) {
            enzo::print(stderr, "Can't open {} in {}.\n", parameter_name,
                        CloudyCoolingData.CloudyCoolingGridFile);
            delete[] temp_data;
            close_cooling_and_file();
            return false;
          }

          status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                           temp_data);
          if (debug)
            enzo::print(stderr, "Reading Cloudy {} dataset.\n", parameter_name);
          if (status == h5_error) {
            enzo::print(stderr, "Failed to read {} dataset.\n", parameter_name);
            delete[] temp_data;
            H5Dclose(dset_id);
            close_cooling_and_file();
            return false;
          }

          status = H5Dclose(dset_id);
          if (status == h5_error) {
            enzo::print(stderr, "Failed to close {} dataset.\n", parameter_name);
            delete[] temp_data;
            close_cooling_and_file();
            return false;
          }
        }

        CloudyCoolingData.CloudyCoolingGridParameters[q] =
            new Real[CloudyCoolingData.CloudyCoolingGridDimension[q]];
        for (w = 0; w < CloudyCoolingData.CloudyCoolingGridDimension[q]; w++) {
          if (q < CloudyCoolingData.CloudyCoolingGridRank - 1) {
            CloudyCoolingData.CloudyCoolingGridParameters[q][w] = (Real)temp_data[w];
          } else {
            // convert temperature to log
            CloudyCoolingData.CloudyCoolingGridParameters[q][w] = (Real)log10(temp_data[w]);
          }
        }
        delete[] temp_data;

        if (debug)
          enzo::print(
              stderr, "{}: {:g} to {:g} ({} steps).\n", parameter_name,
              CloudyCoolingData.CloudyCoolingGridParameters[q][0],
              CloudyCoolingData
                  .CloudyCoolingGridParameters[q]
                                              [CloudyCoolingData.CloudyCoolingGridDimension[q] - 1],
              CloudyCoolingData.CloudyCoolingGridDimension[q]);
      }

      // Close the cooling dataset handle before closing the HDF5 file on rank 0.
      if (cooling_dset_id >= 0) {
        status = H5Dclose(cooling_dset_id);
        cooling_dset_id = -1;
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close Cooling dataset.\n");
          close_cooling_and_file();
          return false;
        }
      }

      H5Fclose(file_id);
      return true;
    };

    read_ok = read_root_hdf5() ? 1 : 0;
  }

  // Broadcast rank-0 I/O status first so every rank aborts cleanly on failure,
  // then distribute table metadata and log10 code-unit arrays (scaled by
  // -log10(CoolUnit) and floored at SMALL_LOG_VALUE; final axis is log10(T/K)).
  enzo::bcast_value(read_ok);
  if (read_ok == 0) {
    return FAIL;
  }

  enzo::bcast_value(CloudyCoolingData.CloudyCoolingGridRank);
  enzo::bcast_array(CloudyCoolingData.CloudyCoolingGridDimension, CLOUDY_COOLING_MAX_DIMENSION);
  enzo::bcast_value(CloudyCoolingData.CloudyDataSize);

  const std::size_t data_size = static_cast<std::size_t>(CloudyCoolingData.CloudyDataSize);
  enzo::bcast_alloc_array(CloudyCoolingData.CloudyCooling, data_size);
  if (CloudyCoolingData.IncludeCloudyHeating > 0) {
    enzo::bcast_alloc_array(CloudyCoolingData.CloudyHeating, data_size);
  }
  for (q = 0; q < CloudyCoolingData.CloudyCoolingGridRank; q++) {
    enzo::bcast_alloc_array(
        CloudyCoolingData.CloudyCoolingGridParameters[q],
        static_cast<std::size_t>(CloudyCoolingData.CloudyCoolingGridDimension[q]));
  }

  return SUCCESS;
}
