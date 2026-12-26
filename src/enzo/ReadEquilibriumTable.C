/***********************************************************************
/
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <math.h>
#include "hdf5.h"
#include "macros_and_parameters.h"
#include "mpi/EnzoMpi.h"
#include "typedefs.h"
#include "global_data.h"

/**************************** Functions Prototypes ******************************/

// Purpose: Load the 2D chemical equilibrium abundance table from HDF5 on
//   ROOT_PROCESSOR, broadcast all active arrays in a single packed MPI_Bcast,
//   and convert the density axis from CGS (g cm^-3) to code density units
//   at epoch Time (temperature axis stays in K).
//
// Inputs/outputs:
//   name - HDF5 file path with /indexer/{num_elements,density,temperature}
//          and /table/{HI..HDI} datasets of size dim_size x dim_size.
//   Time - simulation time (code units) passed to GetUnits.
//   Populates global EquilibriumTable; returns SUCCESS or FAIL on HDF5/unit error.
//
// Residency/MPI: Collective across MPI_COMM_WORLD (MPI_Bcast of dim_size plus
//   enzo::mpi::bcast_large over packed species and axis buffers); host-only.
int ReadEquilibriumTable(char *name, FLOAT Time) {
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  std::int64_t *size = new std::int64_t[1];
  hid_t file_id = -1, grp_id, dset_id, attr_id;
  herr_t status;
  herr_t h5_error = -1;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    /* Read data in from hdf5 file.*/

    if (debug)
      enzo::print(stderr, "Reading from {}.\n", name);
    file_id = H5Fopen(name, H5F_ACC_RDONLY, H5P_DEFAULT);
    grp_id = H5Gopen(file_id, "indexer");
    if (grp_id == h5_error) {
      enzo::print(stderr, "Can't open data group in {}.\n", name);
    }

    /* get the size (in one dimension) of the data */

    attr_id = H5Aopen_name(grp_id, "num_elements");
    if (attr_id == h5_error) {
      enzo::print(stderr, "Failed to open num_elements attribute in {}.\n", name);
      return FAIL;
    }
    status = H5Aread(attr_id, enzo::hdf5_mem_type<std::int64_t>(), size);
    if (attr_id == h5_error) {
      enzo::print(stderr, "Failed to read Dimension attribute in Cooling dataset.\n");
      return FAIL;
    }
    status = H5Aclose(attr_id);
    if (attr_id == h5_error) {
      enzo::print(stderr, "Failed to close Dimension attribute in Cooling dataset.\n");
      return FAIL;
    }
    status = H5Gclose(grp_id);
    if (status == h5_error) {
      enzo::print(stderr, "Failed to close group in {}.\n", name);
      return FAIL;
    }
  }  // end root

#ifdef USE_MPI
  MPI_Bcast(size, 1, MPI_LONG_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif

  EquilibriumTable.dim_size = *size;  // pointer to int
  if (debug)
    enzo::print(stderr, "Equilibrium table size is {} x {}\n", EquilibriumTable.dim_size,
                EquilibriumTable.dim_size);
  delete[] size;

  /* get and broadcast the rest of the data */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (MultiSpecies) {
      // Load neutral hydrogen fraction table (/table/HI, dim_size x dim_size).
      EquilibriumTable.HI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      dset_id = H5Dopen(file_id, "/table/HI");
      if (dset_id == h5_error) {
        enzo::print(stderr, "Can't open /table/HI in {}.\n", name);
        return FAIL;
      }
      status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       EquilibriumTable.HI);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read /table/HI in {}.\n", name);
        return FAIL;
      }
      status = H5Dclose(dset_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to close /table/HI in {}.\n", name);
        return FAIL;
      }

      // Load ionized hydrogen fraction table (/table/HII).
      EquilibriumTable.HII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      dset_id = H5Dopen(file_id, "/table/HII");
      if (dset_id == h5_error) {
        enzo::print(stderr, "Can't open /table/HII in {}.\n", name);
        return FAIL;
      }
      status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       EquilibriumTable.HII);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read /table/HII in {}.\n", name);
        return FAIL;
      }
      status = H5Dclose(dset_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to close /table/HII in {}.\n", name);
        return FAIL;
      }

      // Load neutral helium fraction table (/table/HeI).
      EquilibriumTable.HeI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      dset_id = H5Dopen(file_id, "/table/HeI");
      if (dset_id == h5_error) {
        enzo::print(stderr, "Can't open /table/HeI in {}.\n", name);
        return FAIL;
      }
      status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       EquilibriumTable.HeI);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read /table/HeI in {}.\n", name);
        return FAIL;
      }
      status = H5Dclose(dset_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to close /table/HeI in {}.\n", name);
        return FAIL;
      }

      // Load singly ionized helium fraction table (/table/HeII).
      EquilibriumTable.HeII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      dset_id = H5Dopen(file_id, "/table/HeII");
      if (dset_id == h5_error) {
        enzo::print(stderr, "Can't open /table/HeII in {}.\n", name);
        return FAIL;
      }
      status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       EquilibriumTable.HeII);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read /table/HeII in {}.\n", name);
        return FAIL;
      }
      status = H5Dclose(dset_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to close /table/HeII in {}.\n", name);
        return FAIL;
      }

      // Load doubly ionized helium fraction table (/table/HeIII).
      EquilibriumTable.HeIII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      dset_id = H5Dopen(file_id, "/table/HeIII");
      if (dset_id == h5_error) {
        enzo::print(stderr, "Can't open /table/HeIII in {}.\n", name);
        return FAIL;
      }
      status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       EquilibriumTable.HeIII);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read /table/HeIII in {}.\n", name);
        return FAIL;
      }
      status = H5Dclose(dset_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to close /table/HeIII in {}.\n", name);
        return FAIL;
      }

      // Load free-electron fraction table (/table/de).
      EquilibriumTable.de = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      dset_id = H5Dopen(file_id, "/table/de");
      if (dset_id == h5_error) {
        enzo::print(stderr, "Can't open /table/de in {}.\n", name);
        return FAIL;
      }
      status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       EquilibriumTable.de);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to read /table/de in {}.\n", name);
        return FAIL;
      }
      status = H5Dclose(dset_id);
      if (status == h5_error) {
        enzo::print(stderr, "Failed to close /table/de in {}.\n", name);
        return FAIL;
      }

      if (MultiSpecies > 1) {
        // Load H- anion fraction table (/table/HM).
        EquilibriumTable.HM = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        dset_id = H5Dopen(file_id, "/table/HM");
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open /table/HM in {}.\n", name);
          return FAIL;
        }
        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         EquilibriumTable.HM);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read /table/HM in {}.\n", name);
          return FAIL;
        }
        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close /table/HM in {}.\n", name);
          return FAIL;
        }

        // Load molecular hydrogen fraction table (/table/H2I).
        EquilibriumTable.H2I = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        dset_id = H5Dopen(file_id, "/table/H2I");
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open /table/H2I in {}.\n", name);
          return FAIL;
        }
        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         EquilibriumTable.H2I);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read /table/H2I in {}.\n", name);
          return FAIL;
        }
        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close /table/H2I in {}.\n", name);
          return FAIL;
        }

        // Load ionized molecular hydrogen fraction table (/table/H2II).
        EquilibriumTable.H2II = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        dset_id = H5Dopen(file_id, "/table/H2II");
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open /table/H2II in {}.\n", name);
          return FAIL;
        }
        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         EquilibriumTable.H2II);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read /table/H2II in {}.\n", name);
          return FAIL;
        }
        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close /table/H2II in {}.\n", name);
          return FAIL;
        }
      }
      if (MultiSpecies > 2) {
        // Load neutral deuterium fraction table (/table/DI).
        EquilibriumTable.DI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        dset_id = H5Dopen(file_id, "/table/DI");
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open /table/DI in {}.\n", name);
          return FAIL;
        }
        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         EquilibriumTable.DI);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read /table/DI in {}.\n", name);
          return FAIL;
        }
        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close /table/DI in {}.\n", name);
          return FAIL;
        }

        // Load ionized deuterium fraction table (/table/DII).
        EquilibriumTable.DII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        dset_id = H5Dopen(file_id, "/table/DII");
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open /table/DII in {}.\n", name);
          return FAIL;
        }
        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         EquilibriumTable.DII);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read /table/DII in {}.\n", name);
          return FAIL;
        }
        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close /table/DII in {}.\n", name);
          return FAIL;
        }

        // Load hydrogen deuteride fraction table (/table/HDI).
        EquilibriumTable.HDI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        dset_id = H5Dopen(file_id, "/table/HDI");
        if (dset_id == h5_error) {
          enzo::print(stderr, "Can't open /table/HDI in {}.\n", name);
          return FAIL;
        }
        status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                         EquilibriumTable.HDI);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to read /table/HDI in {}.\n", name);
          return FAIL;
        }
        status = H5Dclose(dset_id);
        if (status == h5_error) {
          enzo::print(stderr, "Failed to close /table/HDI in {}.\n", name);
          return FAIL;
        }
      }
    }  // end if MultiSpecies

    /* Read in the density and temperature */

    EquilibriumTable.density = new double[EquilibriumTable.dim_size];
    dset_id = H5Dopen(file_id, "/indexer/density");
    if (dset_id == h5_error) {
      enzo::print(stderr, "Can't open /indexer/density in {}.\n", name);
      return FAIL;
    }
    status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     EquilibriumTable.density);
    if (status == h5_error) {
      enzo::print(stderr, "Failed to read /indexer/density in {}.\n", name);
      return FAIL;
    }
    status = H5Dclose(dset_id);
    if (status == h5_error) {
      enzo::print(stderr, "Failed to close /indexer/density in {}.\n", name);
      return FAIL;
    }

    EquilibriumTable.temperature = new double[EquilibriumTable.dim_size];
    dset_id = H5Dopen(file_id, "/indexer/temperature");
    if (dset_id == h5_error) {
      enzo::print(stderr, "Can't open /indexer/temperature in {}.\n", name);
      return FAIL;
    }
    status = H5Dread(dset_id, enzo::hdf5_mem_type<double>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     EquilibriumTable.temperature);
    if (status == h5_error) {
      enzo::print(stderr, "Failed to read /indexer/temperature in {}.\n", name);
      return FAIL;
    }
    status = H5Dclose(dset_id);
    if (status == h5_error) {
      enzo::print(stderr, "Failed to close /indexer/temperature in {}.\n", name);
      return FAIL;
    }

    status = H5Fclose(file_id);

  } else {  // not root processor
    if (MultiSpecies) {
      EquilibriumTable.HI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      EquilibriumTable.HII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      EquilibriumTable.HeI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      EquilibriumTable.HeII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      EquilibriumTable.HeIII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      EquilibriumTable.de = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      if (MultiSpecies > 1) {
        EquilibriumTable.HM = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        EquilibriumTable.H2I = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        EquilibriumTable.H2II = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      }
      if (MultiSpecies > 2) {
        EquilibriumTable.DI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        EquilibriumTable.DII = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
        EquilibriumTable.HDI = new double[EquilibriumTable.dim_size * EquilibriumTable.dim_size];
      }
    }  // End MultiSpecies

    EquilibriumTable.density = new double[EquilibriumTable.dim_size];
    EquilibriumTable.temperature = new double[EquilibriumTable.dim_size];

  }  // end not root

  // Coalesce all equilibrium table broadcasts into a single packed MPI_Bcast.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const std::size_t d = static_cast<std::size_t>(EquilibriumTable.dim_size);
    const std::size_t sq = d * d;
    double *const species_tables[] = {
        EquilibriumTable.HI,    EquilibriumTable.HII, EquilibriumTable.HeI, EquilibriumTable.HeII,
        EquilibriumTable.HeIII, EquilibriumTable.de,  EquilibriumTable.HM,  EquilibriumTable.H2I,
        EquilibriumTable.H2II,  EquilibriumTable.DI,  EquilibriumTable.DII, EquilibriumTable.HDI,
    };
    const int num_2d =
        (MultiSpecies == 0) ? 0 : (MultiSpecies == 1 ? 6 : (MultiSpecies == 2 ? 9 : 12));
    const std::size_t total = static_cast<std::size_t>(num_2d) * sq + 2 * d;
    std::vector<double> packed(total);
    auto pack_or_unpack = [&](bool do_pack) {
      std::size_t off = 0;
      auto transfer = [&](double *arr, std::size_t len) {
        if (do_pack) {
          std::memcpy(packed.data() + off, arr, len * sizeof(double));
        } else {
          std::memcpy(arr, packed.data() + off, len * sizeof(double));
        }
        off += len;
      };
      for (int s = 0; s < num_2d; ++s) {
        transfer(species_tables[s], sq);
      }
      transfer(EquilibriumTable.density, d);
      transfer(EquilibriumTable.temperature, d);
    };
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      pack_or_unpack(true);
    }
    enzo::mpi::bcast_large(packed.data(), total, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (MyProcessorNumber != ROOT_PROCESSOR) {
      pack_or_unpack(false);
    }
  }
#endif

  /* convert from cgs to code units */
  for (int i = 0; i < EquilibriumTable.dim_size; ++i) {
    EquilibriumTable.density[i] /= DensityUnits;
    //EquilibriumTable.temperature[i] /= TemperatureUnits; // keep in K
  }

  return SUCCESS;
}
