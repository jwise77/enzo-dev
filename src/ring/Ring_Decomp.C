// Parallel particle sorting and distribution for ParallelParticleIO

// Robert Harkness
// April 2008

#ifdef USE_MPI
#include <mpi.h>
#else
#include <chrono>
#endif
#include <hdf5.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <memory>
#include <type_traits>

#define MAXCPU 16384
#define MAX_LINE_LENGTH 512
#define MAX_GRID_TAG_SIZE 16
#define MAX_TASK_TAG_SIZE 16
#define GRID_TAG_FORMAT "4.4"
#define TASK_TAG_FORMAT "4.4"

#include "macros_and_parameters.h"

int Enzo_Dims_create(int nnodes, int ndims, int *dims);

namespace {

constexpr double kBoundaryTinyShift = 1e-12;
constexpr int kRingBaseTag = 30000;

// Shared state, domain geometry, bitmask buffers, and owned heap resources for Ring_Decomp.
struct RingDecompCtx {
  bool mpi_initialized = false;
  int ncpu = 1;
  int jcpu = 0;

  int mode = 0;
  const char *pp_in = NULL;
  const char *pv_in = NULL;
  const char *pm_in = NULL;
  const char *pt_in = NULL;

  char *extension = NULL;
  char *pg_name = NULL;
  char *p_pos = NULL;
  char *p_vel = NULL;
  char *p_mass = NULL;
  char *p_type = NULL;

  FILE *log = NULL;
  int io_log = 1;
  int io_log_d = 0;

  int rank = 3;
  int ngrids = 1;
  int enzo_layout[3] = {0, 0, 0};
  int starts[3] = {0, 0, 0};
  int ends[3] = {0, 0, 0};
  int top_grid_dims[3] = {0, 0, 0};

  double domain_left_edge[3] = {0.0, 0.0, 0.0};
  double domain_right_edge[3] = {1.0, 1.0, 1.0};
  double sub_domain_left_edge[3] = {0.0, 0.0, 0.0};
  double sub_domain_right_edge[3] = {0.0, 0.0, 0.0};
  double left[3] = {0.0, 0.0, 0.0};
  double right[3] = {0.0, 0.0, 0.0};

  int particle_rank = 0;
  PINT total_particle_count = 0;
  PINT fake_particle_count = 0;
  PINT fakes = 0;
  PINT particles_per_cpu = 0;
  std::int64_t dbuff_size = 0;
  int number_of_particles = 0;

  double start_wall_time = 0.0;

  double *buff[2] = {NULL, NULL};
  double *outbuff = NULL;
  unsigned int *bit_mask = NULL;
  unsigned int *bit_array = NULL;
  unsigned int bits_per_int = 0;
  std::size_t bit_mask_size = 0;

  RingDecompCtx() = default;
  RingDecompCtx(const RingDecompCtx &) = delete;
  RingDecompCtx &operator=(const RingDecompCtx &) = delete;

  // Release all owned heap buffers and close the per-rank log handle (idempotent).
  void Cleanup() {
    if (log != NULL) {
      fclose(log);
      log = NULL;
    }
    delete[] extension;
    extension = NULL;
    delete[] pg_name;
    pg_name = NULL;
    delete[] p_pos;
    p_pos = NULL;
    delete[] p_vel;
    p_vel = NULL;
    delete[] p_mass;
    p_mass = NULL;
    delete[] p_type;
    p_type = NULL;
    delete[] buff[0];
    buff[0] = NULL;
    delete[] buff[1];
    buff[1] = NULL;
    delete[] outbuff;
    outbuff = NULL;
    delete[] bit_mask;
    bit_mask = NULL;
    delete[] bit_array;
    bit_array = NULL;
  }

  ~RingDecompCtx() { Cleanup(); }
};

// Descriptor for one particle channel exchanged across the ring and written to HDF5.
struct ParticleFieldSpec {
  const char *input_path;
  const char *output_path;
  const char *log_label;
  int n_components;
};

// Ping-pong ring staging buffers and compacted output buffer for one typed channel.
template <typename T>
struct RingFieldBuffers {
  T *ring[2] = {NULL, NULL};
  T *out = NULL;
};

// Unconditional HDF5 identifier check (active in Release/-DNDEBUG builds).
inline void AssertH5ValidId(hid_t id) {
  if (id < 0) {
    enzo::print(stderr, "Ring_Decomp: HDF5 handle error (id = {})\n", static_cast<long>(id));
#ifdef USE_MPI
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#else
    exit(EXIT_FAILURE);
#endif
  }
}

// Unconditional HDF5 status check (active in Release/-DNDEBUG builds).
inline void AssertH5Ok(herr_t status) {
  if (status < 0) {
    enzo::print(stderr, "Ring_Decomp: HDF5 call failed (status = {})\n", status);
#ifdef USE_MPI
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#else
    exit(EXIT_FAILURE);
#endif
  }
}

// Return wall-clock seconds via MPI_Wtime when USE_MPI is active, or steady_clock otherwise.
inline double WallTimeSeconds() {
#ifdef USE_MPI
  return MPI_Wtime();
#else
  using Clock = std::chrono::steady_clock;
  const std::chrono::duration<double> elapsed = Clock::now().time_since_epoch();
  return elapsed.count();
#endif
}

// Allocate and format "<prefix><pid>[<extension>]" within MAX_LINE_LENGTH bytes.
char *BuildTaggedFilename(const char *prefix, const char *pid, const char *extension) {
  char *path = new char[MAX_LINE_LENGTH];
  enzo::copy_str(path, MAX_LINE_LENGTH, prefix);
  enzo::append_str(path, MAX_LINE_LENGTH, pid);
  if (extension != NULL) {
    enzo::append_str(path, MAX_LINE_LENGTH, extension);
  }
  return path;
}

// Read one HDF5 attribute from dset_id into out using enzo::hdf5_mem_type<T>().
// Logs HDF5 open/read/close status lines to log when io_log is non-zero.
template <typename T>
void ReadH5Attribute(hid_t dset_id, const char *attr_name, T *out, FILE *log, int io_log) {
  const hid_t attr_id = H5Aopen_name(dset_id, attr_name);
  if (io_log) {
    enzo::print(log, "H5Aopen with Name = {}\n", attr_name);
  }
  AssertH5ValidId(attr_id);

  herr_t h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<T>(), out);
  if (io_log) {
    enzo::print(log, "H5Aread: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log) {
    enzo::print(log, "H5Aclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);
}

// Write one HDF5 attribute array of length count on dset_id using an existing dataspace.
template <typename T>
void WriteH5Attribute(const RingDecompCtx &ctx, hid_t dset_id, const char *attr_name,
                      hid_t attr_dsp_id, const T *values) {
  const hid_t attr_id =
      H5Acreate(dset_id, attr_name, enzo::hdf5_file_type<T>(), attr_dsp_id, H5P_DEFAULT);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Acreate with Name = {}\n", attr_name);
  }
  AssertH5ValidId(attr_id);

  herr_t h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<T>(), values);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Awrite: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Aclose(attr_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Aclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);
}

// Write standard per-rank particle dataset attributes (counts and subdomain box edges).
// Scalar attributes use HDF5 types int/PINT; GridLeft/GridRight store 3 double values.
void WriteParticleDatasetAttrs(const RingDecompCtx &ctx, hid_t dset_id) {
  hsize_t attr_count = 1;
  hid_t attr_dsp_id = H5Screate_simple(static_cast<std::int32_t>(1), &attr_count, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(attr_dsp_id));
  }
  AssertH5ValidId(attr_dsp_id);

  WriteH5Attribute(ctx, dset_id, "NumberOfParticles", attr_dsp_id, &ctx.number_of_particles);
  WriteH5Attribute(ctx, dset_id, "TotalParticleCount", attr_dsp_id, &ctx.total_particle_count);

  herr_t h5_status = H5Sclose(attr_dsp_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  attr_count = 3;
  attr_dsp_id = H5Screate_simple(static_cast<std::int32_t>(1), &attr_count, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(attr_dsp_id));
  }
  AssertH5ValidId(attr_dsp_id);

  WriteH5Attribute(ctx, dset_id, "GridLeft", attr_dsp_id, ctx.left);
  WriteH5Attribute(ctx, dset_id, "GridRight", attr_dsp_id, ctx.right);

  h5_status = H5Sclose(attr_dsp_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);
}

// Read this rank's contiguous slab for component of [n_components, total_particle_count].
// Last rank reads (particles_per_cpu - fakes) real elements; callers handle any padding.
template <typename T>
void ReadLocalParticleChunk(const RingDecompCtx &ctx, const char *input_path, int n_components,
                            int component, T *dst) {
  hsize_t dims[2];
  dims[0] = static_cast<hsize_t>(n_components);
  dims[1] = static_cast<hsize_t>(ctx.total_particle_count);

  const hid_t mem_type_id = enzo::hdf5_mem_type<T>();
  const hid_t file_acc_template = H5P_DEFAULT;
  if (ctx.io_log) {
    enzo::print(ctx.log, "Default file_access_template\n");
  }

  const hid_t file_id = H5Fopen(input_path, H5F_ACC_RDONLY, file_acc_template);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Fopen with Name = {}\n", input_path);
  }
  AssertH5ValidId(file_id);

  const hid_t dset_id = H5Dopen(file_id, input_path);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Dopen with Name = {}\n", input_path);
  }
  AssertH5ValidId(dset_id);

  // Last rank trims trailing fake padding slots so HDF5 never reads past total_particle_count.
  hsize_t local_count = static_cast<hsize_t>(ctx.particles_per_cpu);
  if (ctx.jcpu == ctx.ncpu - 1) {
    local_count = static_cast<hsize_t>(ctx.particles_per_cpu - ctx.fakes);
  }

  const hssize_t mem_offset = 0;
  const hsize_t mem_stride = 1;
  const hid_t mem_dsp_id = H5Screate_simple(static_cast<std::int32_t>(1), &local_count, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(mem_dsp_id));
  }
  AssertH5ValidId(mem_dsp_id);

  herr_t h5_status =
      H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &local_count, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sselect_hyperslab: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  // Map the local contiguous 1D buffer into row `component` at this rank's global slab offset.
  const hid_t file_dsp_id = H5Screate_simple(static_cast<std::int32_t>(2), dims, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(file_dsp_id));
  }
  AssertH5ValidId(file_dsp_id);

  const hssize_t slab_offset[2] = {
      static_cast<hssize_t>(component),
      static_cast<hssize_t>(static_cast<PINT>(ctx.jcpu) * ctx.particles_per_cpu)};
  const hsize_t slab_stride[2] = {1, 1};
  const hsize_t slab_count[2] = {1, local_count};

  h5_status =
      H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride, slab_count, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sselect_hyperslab: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  // Read the slab with default collective-free transfer properties and release HDF5 handles.
  const hid_t xfer_prop_list = H5P_DEFAULT;
  if (ctx.io_log) {
    enzo::print(ctx.log, "Default xfer_prop_list\n");
  }

  h5_status = H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, xfer_prop_list, dst);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Dread: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Sclose(file_dsp_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Sclose(mem_dsp_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Dclose(dset_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Dclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Fclose(file_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Fclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);
}

// Read one coordinate dimension of PPin and set trailing fake entries on the last rank to -1.0
// so padding slots are strictly excluded from [0, 1]^3 subdomains during mask classification.
void ReadLocalPositionDimForClassify(const RingDecompCtx &ctx, int dim, double *dst) {
  ReadLocalParticleChunk<double>(ctx, ctx.pp_in, ctx.rank, dim, dst);
  if (ctx.jcpu == ctx.ncpu - 1) {
    for (PINT nfake = 0; nfake < ctx.fakes; nfake++) {
      dst[ctx.particles_per_cpu - ctx.fakes + nfake] = -1.0;
    }
  }
}

// Stage 1: Initialize MPI (when enabled), parse CLI arguments, open PGlog, and probe PPin.
//
// Supported CLI modes:
//   pv   PPin PVin             -> mode 1 (position, velocity)
//   pvm  PPin PVin PMin        -> mode 2 (position, velocity, mass)
//   pvt  PPin PVin PTin        -> mode 3 (position, velocity, type)
//   pvmt PPin PVin PMin PTin   -> mode 4 (all four fields)
//   pvtm PPin PVin PTin PMin   -> mode 4 (all four fields, swapped tail args)
//
// Steps:
//   1. Initialize MPI communicator and validate communicator size against MAXCPU.
//   2. Parse CLI mode flag and input HDF5 paths; abort cleanly if no key matches.
//   3. Derive per-rank PGlog/PPos/PVel/PMass/PType filenames and open PGlog.
//   4. Probe PPin HDF5 attributes (Component_Rank, Component_Size, TopGrid*).
//
// Returns 0 on success or EXIT_FAILURE when CLI arguments or log creation fail.
int ParseArgsAndProbeParticleInputs(RingDecompCtx &ctx, int argc, char *argv[]) {
  char proc_name[MAX_LINE_LENGTH];

  // Step 1: Initialize MPI rank identity (or single-rank fallback without USE_MPI).
#ifdef USE_MPI
  int mpi_argc = argc;
  int lname = 0;
  MPI_Init(&mpi_argc, &argv);
  ctx.mpi_initialized = true;
  MPI_Comm_size(MPI_COMM_WORLD, &ctx.ncpu);
  MPI_Comm_rank(MPI_COMM_WORLD, &ctx.jcpu);
  MPI_Get_processor_name(proc_name, &lname);
  if (lname < 0) {
    lname = 0;
  }
  if (static_cast<std::size_t>(lname) >= sizeof(proc_name)) {
    lname = static_cast<int>(sizeof(proc_name)) - 1;
  }
  proc_name[lname] = '\0';
#else
  ctx.ncpu = 1;
  ctx.jcpu = 0;
  enzo::copy_str(proc_name, "localhost");
#endif

  enzo::print(stderr, "Proc {} of {} is {}\n", ctx.jcpu, ctx.ncpu, proc_name);

  if (ctx.ncpu <= 0 || ctx.ncpu > MAXCPU) {
    enzo::print(stderr, "Invalid MPI communicator size {} (MAXCPU = {})\n", ctx.ncpu, MAXCPU);
#ifdef USE_MPI
    MPI_Abort(MPI_COMM_WORLD, 1);
#else
    return EXIT_FAILURE;
#endif
  }

  // Step 2: Parse CLI mode selector and input dataset filenames.
  const char *argin = (argc > 1) ? argv[1] : NULL;
  ctx.mode = 0;

  if (argc == 4 && strcmp(argin, "pv") == 0) {
    ctx.mode = 1;
    ctx.pp_in = argv[2];
    ctx.pv_in = argv[3];
  } else if (argc == 5 && strcmp(argin, "pvm") == 0) {
    ctx.mode = 2;
    ctx.pp_in = argv[2];
    ctx.pv_in = argv[3];
    ctx.pm_in = argv[4];
  } else if (argc == 5 && strcmp(argin, "pvt") == 0) {
    ctx.mode = 3;
    ctx.pp_in = argv[2];
    ctx.pv_in = argv[3];
    ctx.pt_in = argv[4];
  } else if (argc == 6 && strcmp(argin, "pvmt") == 0) {
    ctx.mode = 4;
    ctx.pp_in = argv[2];
    ctx.pv_in = argv[3];
    ctx.pm_in = argv[4];
    ctx.pt_in = argv[5];
  } else if (argc == 6 && strcmp(argin, "pvtm") == 0) {
    ctx.mode = 4;
    ctx.pp_in = argv[2];
    ctx.pv_in = argv[3];
    ctx.pt_in = argv[4];
    ctx.pm_in = argv[5];
  }

  if (ctx.mode == 0) {
    if (ctx.jcpu == 0) {
      enzo::print("Error: no matching keys\n");
    }
    return EXIT_FAILURE;
  }

  // Report the active mode and dataset paths from rank 0 only.
  if (ctx.jcpu == 0) {
    enzo::print("Input arg {} should be {}\n", argin, argin);
    enzo::print("PPin = {}\n", ctx.pp_in);
    enzo::print("PVin = {}\n", ctx.pv_in);
    if (ctx.pm_in != NULL) {
      enzo::print("PMin = {}\n", ctx.pm_in);
    }
    if (ctx.pt_in != NULL) {
      enzo::print("PTin = {}\n", ctx.pt_in);
    }
    enzo::print("Read Position\n");
    enzo::print("Read Velocity\n");
    if (ctx.mode == 2 || ctx.mode == 4) {
      enzo::print("Read Mass\n");
    }
    if (ctx.mode == 3 || ctx.mode == 4) {
      enzo::print("Read Type\n");
    }
  }

  // Step 3: Build per-rank output filenames carrying any extension from PPin and open PGlog.
  const char *dot = strchr(ctx.pp_in, '.');
  if (dot != NULL) {
    ctx.extension = new char[MAX_LINE_LENGTH];
    enzo::copy_str(ctx.extension, MAX_LINE_LENGTH, dot);
  }

  char pid[MAX_GRID_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", ctx.jcpu);

  ctx.pg_name = BuildTaggedFilename("PGlog", pid, ctx.extension);
  ctx.log = fopen(ctx.pg_name, "a");
  if (ctx.log == NULL) {
    enzo::print(stderr, "Error opening log file {}\n", ctx.pg_name);
#ifdef USE_MPI
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
    return EXIT_FAILURE;
  }

  ctx.p_pos = BuildTaggedFilename("PPos", pid, ctx.extension);
  ctx.p_vel = BuildTaggedFilename("PVel", pid, ctx.extension);
  ctx.p_mass = BuildTaggedFilename("PMass", pid, ctx.extension);
  ctx.p_type = BuildTaggedFilename("PType", pid, ctx.extension);

  // Step 4: Probe global particle count, rank, and top-grid subregion bounds from PPin.
  const hid_t file_id = H5Fopen(ctx.pp_in, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Fopen with Name = {}\n", ctx.pp_in);
  }
  AssertH5ValidId(file_id);

  const hid_t dset_id = H5Dopen(file_id, ctx.pp_in);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Dopen with Name = {}\n", ctx.pp_in);
  }
  AssertH5ValidId(dset_id);

  ReadH5Attribute(dset_id, "Component_Rank", &ctx.particle_rank, ctx.log, ctx.io_log);
  ReadH5Attribute(dset_id, "Component_Size", &ctx.total_particle_count, ctx.log, ctx.io_log);

  hsize_t attr_count = 3;
  const hid_t attr_dsp_id = H5Screate_simple(static_cast<std::int32_t>(1), &attr_count, NULL);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(attr_dsp_id));
  }
  AssertH5ValidId(attr_dsp_id);

  ReadH5Attribute(dset_id, "TopGridStart", ctx.starts, ctx.log, ctx.io_log);
  ReadH5Attribute(dset_id, "TopGridEnd", ctx.ends, ctx.log, ctx.io_log);
  ReadH5Attribute(dset_id, "TopGridDims", ctx.top_grid_dims, ctx.log, ctx.io_log);

  herr_t h5_status = H5Sclose(attr_dsp_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Dclose(dset_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Dclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  h5_status = H5Fclose(file_id);
  if (ctx.io_log) {
    enzo::print(ctx.log, "H5Fclose: {}\n", h5_status);
  }
  AssertH5Ok(h5_status);

  return 0;
}

// Stage 2: Build 3D Cartesian rank layout, allocate ring/bitmask buffers, and read x chunk.
//
// Steps:
//   1. Pad total_particle_count with trailing fakes so fake_particle_count % ncpu == 0,
//      and allocate double-buffered ring staging arrays.
//   2. Factor ncpu into a 3D grid via Enzo_Dims_create, reverse axis order into enzo_layout,
//      and compute this rank's [left, right] subdomain box within [0, 1]^3.
//   3. Initialize the 1-bit-per-particle ownership mask (MSB-first within each unsigned int).
//   4. Record start_wall_time and pre-read dimension 0 of PPin into buff[0] for classification.
//
// Preconditions: ParseArgsAndProbeParticleInputs succeeded and ctx.log is open.
void BuildSubdomainLayoutAndReadLocalChunk(RingDecompCtx &ctx) {
  // Step 1: Equalize per-rank slab lengths with fake trailing slots and allocate ping-pong pair.
  if (ctx.total_particle_count % ctx.ncpu == 0) {
    ctx.particles_per_cpu = ctx.total_particle_count / ctx.ncpu;
    ctx.fake_particle_count = ctx.ncpu * ctx.particles_per_cpu;
    ctx.fakes = 0;
  } else {
    ctx.particles_per_cpu = ctx.total_particle_count / ctx.ncpu + 1;
    ctx.fake_particle_count = ctx.ncpu * ctx.particles_per_cpu;
    ctx.fakes = ctx.fake_particle_count - ctx.total_particle_count;
  }

  enzo::print(stderr, "PROC {} : ParticlesPerCPU = {}, FakeParticleCount = {}, Fakes = {}\n",
              ctx.jcpu, ctx.particles_per_cpu, ctx.fake_particle_count, ctx.fakes);

  ctx.dbuff_size = ctx.particles_per_cpu;
  ctx.buff[0] = new double[ctx.dbuff_size];
  ctx.buff[1] = new double[ctx.dbuff_size];

  // Step 2: Factor ncpu with Enzo_Dims_create and reverse axes to match Enzo grid ordering.
  int mpi_layout[3] = {0, 0, 0};
  ctx.rank = 3;
  ctx.ngrids = 1;
  Enzo_Dims_create(ctx.ncpu, ctx.rank, mpi_layout);

  for (int dim = 0; dim < ctx.rank; dim++) {
    ctx.enzo_layout[dim] = mpi_layout[ctx.rank - 1 - dim];
    ctx.ngrids *= ctx.enzo_layout[dim];
  }

  if (ctx.jcpu == 0) {
    enzo::print(stderr, "NumberOfGrids = {}\n", ctx.ngrids);
    enzo::print(stderr, "ENZO_layout {} x {} x {}\n", ctx.enzo_layout[0], ctx.enzo_layout[1],
                ctx.enzo_layout[2]);
  }

  enzo::print(ctx.log, "NumberOfGrids = {}\n", ctx.ngrids);
  enzo::print(ctx.log, "ENZO_layout {} {} {}\n", ctx.enzo_layout[0], ctx.enzo_layout[1],
              ctx.enzo_layout[2]);
  enzo::print(ctx.log, "TopGridDims = {} {} {}\n", ctx.top_grid_dims[0], ctx.top_grid_dims[1],
              ctx.top_grid_dims[2]);
  enzo::print(ctx.log, "TopGridStart = {} {} {}\n", ctx.starts[0], ctx.starts[1], ctx.starts[2]);
  enzo::print(ctx.log, "TopGridEnd = {} {} {}\n", ctx.ends[0], ctx.ends[1], ctx.ends[2]);

  // Convert TopGridStart..TopGridEnd into physical sub-domain edges and per-rank cell widths.
  for (int dim = 0; dim < ctx.rank; dim++) {
    const double span = ctx.domain_right_edge[dim] - ctx.domain_left_edge[dim];
    const double inv_top = 1.0 / static_cast<double>(ctx.top_grid_dims[dim]);
    ctx.sub_domain_left_edge[dim] = static_cast<double>(ctx.starts[dim]) * span * inv_top;
    ctx.sub_domain_right_edge[dim] = static_cast<double>(ctx.ends[dim] + 1) * span * inv_top;
  }

  const double x0 = ctx.sub_domain_left_edge[0];
  const double y0 = ctx.sub_domain_left_edge[1];
  const double z0 = ctx.sub_domain_left_edge[2];
  const double dx = (ctx.sub_domain_right_edge[0] - x0) / static_cast<double>(ctx.enzo_layout[0]);
  const double dy = (ctx.sub_domain_right_edge[1] - y0) / static_cast<double>(ctx.enzo_layout[1]);
  const double dz = (ctx.sub_domain_right_edge[2] - z0) / static_cast<double>(ctx.enzo_layout[2]);

  const int b = ctx.enzo_layout[1];
  const int c = ctx.enzo_layout[2];
  int gridcounter = 0;

  for (int kk = 0; kk < ctx.enzo_layout[2]; kk++) {
    for (int jj = 0; jj < ctx.enzo_layout[1]; jj++) {
      for (int ii = 0; ii < ctx.enzo_layout[0]; ii++) {
        if (gridcounter == ctx.jcpu) {
          int rem = gridcounter;
          const int ci = rem / (b * c);
          rem %= (b * c);
          const int cj = rem / c;
          const int ck = rem % c;
          const int check = ((ci * b * c) + cj * c) + ck;
          enzo::print(ctx.log, "Grid {}  {{{} {} {}}}  {}\n", gridcounter, ci, cj, ck, check);

          ctx.left[0] = x0 + dx * static_cast<double>(ii);
          ctx.right[0] = x0 + dx * static_cast<double>(ii + 1);
          ctx.left[1] = y0 + dy * static_cast<double>(jj);
          ctx.right[1] = y0 + dy * static_cast<double>(jj + 1);
          ctx.left[2] = z0 + dz * static_cast<double>(kk);
          ctx.right[2] = z0 + dz * static_cast<double>(kk + 1);

          for (int m = 0; m < ctx.rank; m++) {
            enzo::print(ctx.log, "Grid {}    Left   {:16.8f}   Right  {:16.8f}\n", gridcounter,
                        ctx.left[m], ctx.right[m]);
          }
        }
        gridcounter++;
      }
    }
  }

  // Step 3: Allocate 1-bit-per-particle mask initialized to all 1s (MSB-first bit order).
  ctx.bits_per_int = 8U * static_cast<unsigned int>(sizeof(unsigned int));
  ctx.bit_mask_size =
      static_cast<std::size_t>(ctx.fake_particle_count / static_cast<PINT>(ctx.bits_per_int)) + 1;

  ctx.bit_mask = new unsigned int[ctx.bit_mask_size];
  ctx.bit_array = new unsigned int[ctx.bits_per_int];

  ctx.bit_array[ctx.bits_per_int - 1] = 1U;
  unsigned int bit_mask_true = 1U;
  for (unsigned int bit = ctx.bits_per_int - 1; bit > 0; bit--) {
    ctx.bit_array[bit - 1] = 2U * ctx.bit_array[bit];
    bit_mask_true |= ctx.bit_array[bit - 1];
  }

  for (std::size_t ui = 0; ui < ctx.bit_mask_size; ui++) {
    ctx.bit_mask[ui] = bit_mask_true;
  }

  // Step 4: Start classification timer and read dimension 0 of PPin into buff[0].
  ctx.start_wall_time = WallTimeSeconds();
  ReadLocalPositionDimForClassify(ctx, 0, ctx.buff[0]);
}

// Stage 3: Ring-exchange x, y, and z coordinates to classify particles into this rank's box.
//
// Boundary tie-breaking nudges positions lying exactly on Left[dim] or interior Right[dim]
// by +kBoundaryTinyShift (and on sub_domain_right_edge[dim] by -kBoundaryTinyShift) in a
// local scalar without mutating the in-flight MPI_Isend buffer, avoiding send-buffer races
// while keeping ownership strictly disjoint across neighboring subdomains.
//
// Steps:
//   1. For each axis dim in {0, 1, 2}, read dim > 0 into buff[0] (dim 0 was pre-read).
//   2. Circulate slabs left around the ring (MPI_Irecv/MPI_Isend overlapped with scanning)
//      and clear bit_mask for any particle outside [left[dim], right[dim]].
//   3. Report elapsed classification wall time and boundary-hit count, then popcount bit_mask
//      into ctx.number_of_particles.
void ClassifyAndRingExchangeParticleCounts(RingDecompCtx &ctx) {
  int hits = 0;
#ifdef USE_MPI
  const int thisnode = ctx.jcpu;
  const int nextnode = (thisnode + 1) % ctx.ncpu;
  const int prevnode = (thisnode - 1 + ctx.ncpu) % ctx.ncpu;
  const int stype = kRingBaseTag + thisnode;
  const int ltype = kRingBaseTag + nextnode;
  const MPI_Datatype mpi_double = enzo::mpi_type<double>();
  const int mpi_slab_count = enzo::mpi_count(ctx.particles_per_cpu);
#endif

  // Step 1: Sweep x, y, z coordinate slabs across all ranks.
  for (int dim = 0; dim < ctx.rank; dim++) {
    if (dim > 0) {
      ReadLocalPositionDimForClassify(ctx, dim, ctx.buff[0]);
    }

    if (ctx.io_log_d) {
      enzo::print(ctx.log, "Proc {} Dim {}\n", ctx.jcpu, dim);
      for (PINT idx = 0; idx < ctx.particles_per_cpu; idx++) {
        enzo::print(ctx.log, "{:8.4f}", ctx.buff[0][idx]);
        if (((idx + 1) % 16) == 0) {
          enzo::print(ctx.log, "\n");
        }
      }
      enzo::print(ctx.log, "\n");
    }

#ifdef USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
    enzo::print(ctx.log, "P:  {} {} {}\n", prevnode, thisnode, nextnode);
#endif

    // Step 2: Shift each chunk left around the ring and clear mask bits outside this box.
    for (int k = 0; k < ctx.ncpu; k++) {
      const int cur = k % 2;
#ifdef USE_MPI
      const int nxt = (k + 1) % 2;
      MPI_Request req_recv;
      MPI_Request req_send;
      MPI_Status stat;

      MPI_Barrier(MPI_COMM_WORLD);

      int ier = MPI_Irecv(ctx.buff[nxt], mpi_slab_count, mpi_double, nextnode, ltype,
                          MPI_COMM_WORLD, &req_recv);
      if (ctx.io_log) {
        enzo::print(ctx.log, "IRECV proc {} buffer[{}] err {}\n", thisnode, nxt, ier);
      }

      ier = MPI_Isend(ctx.buff[cur], mpi_slab_count, mpi_double, prevnode, stype, MPI_COMM_WORLD,
                      &req_send);
      if (ctx.io_log) {
        enzo::print(ctx.log, "SEND proc {} buffer[{}] err {}\n", thisnode, cur, ier);
      }
#endif

      if (ctx.io_log) {
        enzo::print(ctx.log, "WORK on buffer[{}]\n", cur);
      }

      PINT ipc = static_cast<PINT>((ctx.jcpu + k + ctx.ncpu) % ctx.ncpu) * ctx.particles_per_cpu;
      const PINT jpc = ipc + ctx.particles_per_cpu - 1;

      if (ctx.io_log) {
        enzo::print(ctx.log, "ipc = {} to {}\n", ipc, jpc);
        enzo::print(ctx.log, "left {:6.4f}, right {:6.4f}\n", ctx.left[dim], ctx.right[dim]);
      }

      // Evaluate boundary nudges in local scalar dpos so buff[cur] remains immutable in flight.
      for (PINT ic = 0; ic < ctx.particles_per_cpu; ic++) {
        double dpos = ctx.buff[cur][ic];

        if (dpos == ctx.left[dim]) {
          dpos += kBoundaryTinyShift;
          hits++;
        }

        if (dpos == ctx.right[dim]) {
          if (dpos == ctx.sub_domain_right_edge[dim]) {
            dpos -= kBoundaryTinyShift;
          } else {
            dpos += kBoundaryTinyShift;
          }
          hits++;
        }

        if (dpos < ctx.left[dim] || dpos > ctx.right[dim]) {
          const std::uint64_t mask_addr = static_cast<std::uint64_t>(ipc);
          const std::size_t word_addr = static_cast<std::size_t>(mask_addr / ctx.bits_per_int);
          const unsigned int bit_addr = static_cast<unsigned int>(mask_addr % ctx.bits_per_int);
          if ((ctx.bit_mask[word_addr] & ctx.bit_array[bit_addr]) != 0U) {
            ctx.bit_mask[word_addr] ^= ctx.bit_array[bit_addr];
          }
        }
        ipc++;
      }

#ifdef USE_MPI
      ier = MPI_Wait(&req_send, &stat);
      if (ctx.io_log) {
        enzo::print(ctx.log, "WAIT2 proc {} err {}\n", thisnode, ier);
      }
      ier = MPI_Wait(&req_recv, &stat);
      if (ctx.io_log) {
        enzo::print(ctx.log, "WAIT1 proc {} err {}\n", thisnode, ier);
      }

      MPI_Barrier(MPI_COMM_WORLD);
#endif
    }
  }

  // Step 3: Report timing and boundary shifts, then count surviving particles in bit_mask.
  const double end_wall_time = WallTimeSeconds();
  const double total_wall_time = end_wall_time - ctx.start_wall_time;
  enzo::print("{}: {:16.8f} {:16.8f} {:16.8f}\n", ctx.jcpu, ctx.start_wall_time, end_wall_time,
              total_wall_time);
  enzo::print(stderr, "Proc {}: Particles shifted from grid boundary {} times.\n", ctx.jcpu, hits);

  ctx.number_of_particles = 0;
  for (PINT idx = 0; idx < ctx.fake_particle_count; idx++) {
    const std::uint64_t mask_addr = static_cast<std::uint64_t>(idx);
    const std::size_t word_addr = static_cast<std::size_t>(mask_addr / ctx.bits_per_int);
    const unsigned int bit_addr = static_cast<unsigned int>(mask_addr % ctx.bits_per_int);
    const int xmask = ((ctx.bit_mask[word_addr] & ctx.bit_array[bit_addr]) != 0U) ? 1 : 0;
    if (ctx.io_log_d) {
      enzo::print(ctx.log, "{:1d}", xmask);
      if (((idx + 1) % 128) == 0) {
        enzo::print(ctx.log, "\n");
      }
    }
    ctx.number_of_particles += xmask;
  }

  if (ctx.io_log_d) {
    enzo::print(ctx.log, "\n");
  }
  enzo::print(ctx.log, "Grid {}:  NumberOfParticles {}\n", ctx.jcpu, ctx.number_of_particles);
}

// Read, ring-extract under ctx.bit_mask, and write every component of one particle field.
//
// Two ring passes (2 * ncpu iterations) with initial iblk = -((ncpu - jcpu) % ncpu) ensure
// every rank compacts surviving particles in strictly ascending global index order across
// blocks 0 .. ncpu - 1, preserving bit-identical output ordering regardless of rank.
// Zero-particle ranks create valid length-1 HDF5 dataspaces while skipping H5Dwrite.
// Uses enzo::hdf5_mem_type<T>(), enzo::hdf5_file_type<T>(), and enzo::mpi_type<T>().
template <typename T>
void ExchangeAndWriteParticleField(const RingDecompCtx &ctx, const ParticleFieldSpec &spec,
                                   const RingFieldBuffers<T> &bufs) {
  if (ctx.io_log) {
    enzo::print(ctx.log, "{}", spec.log_label);
  }

  const hid_t mem_type_id = enzo::hdf5_mem_type<T>();
  const hid_t file_type_id = enzo::hdf5_file_type<T>();
#ifdef USE_MPI
  const int thisnode = ctx.jcpu;
  const int nextnode = (thisnode + 1) % ctx.ncpu;
  const int prevnode = (thisnode - 1 + ctx.ncpu) % ctx.ncpu;
  const int stype = kRingBaseTag + thisnode;
  const int ltype = kRingBaseTag + nextnode;
  const MPI_Datatype mpi_elem_type = enzo::mpi_type<T>();
  const int mpi_slab_count = enzo::mpi_count(ctx.particles_per_cpu);
#endif

  for (int dim = 0; dim < spec.n_components; dim++) {
    int ppc = 0;

    // Step 1: Read this rank's contiguous slab for component dim into ring[0].
    ReadLocalParticleChunk<T>(ctx, spec.input_path, spec.n_components, dim, bufs.ring[0]);

    // Step 2: Shift around the ring twice so extraction visits global blocks 0 .. ncpu-1 in order.
#ifdef USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    int iblk = -((ctx.ncpu - ctx.jcpu) % ctx.ncpu);
    const int n_passes = (ctx.ncpu > 1) ? (2 * ctx.ncpu) : 1;

    for (int k = 0; k < n_passes; k++) {
      const int cur = k % 2;
#ifdef USE_MPI
      const int nxt = (k + 1) % 2;
      MPI_Request req_recv;
      MPI_Request req_send;
      MPI_Status stat;

      MPI_Barrier(MPI_COMM_WORLD);

      int ier = MPI_Irecv(bufs.ring[nxt], mpi_slab_count, mpi_elem_type, nextnode, ltype,
                          MPI_COMM_WORLD, &req_recv);
      if (ctx.io_log) {
        enzo::print(ctx.log, "IRECV proc {} buffer[{}] err {}\n", thisnode, nxt, ier);
      }

      ier = MPI_Isend(bufs.ring[cur], mpi_slab_count, mpi_elem_type, prevnode, stype,
                      MPI_COMM_WORLD, &req_send);
      if (ctx.io_log) {
        enzo::print(ctx.log, "SEND proc {} buffer[{}] err {}\n", thisnode, cur, ier);
      }
#endif

      if (ctx.io_log) {
        enzo::print(ctx.log, "K = {}, IBLK = {}\n", k, iblk);
      }

      // Only extract when iblk spans [0, ncpu) so output compacts blocks 0 .. ncpu-1 in order.
      if (iblk > -1 && iblk < ctx.ncpu) {
        PINT ipc = static_cast<PINT>((ctx.jcpu + k + ctx.ncpu) % ctx.ncpu) * ctx.particles_per_cpu;
        const PINT jpc = ipc + ctx.particles_per_cpu - 1;
        if (ctx.io_log) {
          enzo::print(ctx.log, "  ipc = {} to {}\n", ipc, jpc);
        }

        for (PINT ic = 0; ic < ctx.particles_per_cpu; ic++) {
          const std::uint64_t mask_addr = static_cast<std::uint64_t>(ipc);
          const std::size_t word_addr = static_cast<std::size_t>(mask_addr / ctx.bits_per_int);
          const unsigned int bit_addr = static_cast<unsigned int>(mask_addr % ctx.bits_per_int);
          if ((ctx.bit_mask[word_addr] & ctx.bit_array[bit_addr]) != 0U) {
            bufs.out[ppc] = bufs.ring[cur][ic];
            ppc++;
          }
          ipc++;
        }
      }

      iblk++;

#ifdef USE_MPI
      ier = MPI_Wait(&req_send, &stat);
      ier = MPI_Wait(&req_recv, &stat);
      if (ctx.io_log) {
        enzo::print(ctx.log, "WAIT proc {} err {}\n", thisnode, ier);
      }
#endif
    }

    enzo::print(ctx.log, "L {:8.4f}  R {:8.4f}\n", ctx.left[dim], ctx.right[dim]);

    if (ctx.io_log_d) {
      for (int idx = 0; idx < ctx.number_of_particles; idx++) {
        if constexpr (std::is_integral_v<T>) {
          enzo::print(ctx.log, "{:8d}", bufs.out[idx]);
        } else {
          enzo::print(ctx.log, "{:8.4f}", bufs.out[idx]);
        }
        if (((idx + 1) % 16) == 0) {
          enzo::print(ctx.log, "\n");
        }
      }
      enzo::print(ctx.log, "\n");
    }

    // Step 3: Build 1D memory and 2D file hyperslabs (using length 1 for empty ranks).
    const hsize_t slab_length =
        (ctx.number_of_particles == 0) ? 1 : static_cast<hsize_t>(ctx.number_of_particles);
    hsize_t slab_dims[2] = {static_cast<hsize_t>(spec.n_components), slab_length};

    const hssize_t mem_offset = 0;
    const hsize_t mem_stride = 1;
    const hsize_t mem_count = slab_length;

    const hid_t mem_dsp_id = H5Screate_simple(static_cast<std::int32_t>(1), &mem_count, NULL);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(mem_dsp_id));
    }
    AssertH5ValidId(mem_dsp_id);

    herr_t h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Sselect_hyperslab: {}\n", h5_status);
    }
    AssertH5Ok(h5_status);

    const hssize_t slab_offset[2] = {static_cast<hssize_t>(dim), 0};
    const hsize_t slab_stride[2] = {1, 1};
    const hsize_t slab_count[2] = {1, slab_length};

    const hid_t file_dsp_id = H5Screate_simple(static_cast<std::int32_t>(2), slab_dims, NULL);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Screate_simple: {}\n", static_cast<long>(file_dsp_id));
    }
    AssertH5ValidId(file_dsp_id);

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, NULL);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Sselect_hyperslab: {}\n", h5_status);
    }
    AssertH5Ok(h5_status);

    // Step 4: Create output file and attributes on component 0, or reopen for subsequent axes.
    hid_t file_id = -1;
    hid_t dset_id = -1;
    if (dim == 0) {
      file_id = H5Fcreate(spec.output_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      if (ctx.io_log) {
        enzo::print(ctx.log, "H5Fcreate with name = {}\n", spec.output_path);
      }
      AssertH5ValidId(file_id);

      dset_id = H5Dcreate(file_id, spec.output_path, file_type_id, file_dsp_id, H5P_DEFAULT);
      if (ctx.io_log) {
        enzo::print(ctx.log, "H5Dcreate with Name = {}\n", spec.output_path);
      }
      AssertH5ValidId(dset_id);

      WriteParticleDatasetAttrs(ctx, dset_id);
    } else {
      file_id = H5Fopen(spec.output_path, H5F_ACC_RDWR, H5P_DEFAULT);
      if (ctx.io_log) {
        enzo::print(ctx.log, "H5Fopen with Name = {}\n", spec.output_path);
      }
      AssertH5ValidId(file_id);

      dset_id = H5Dopen(file_id, spec.output_path);
      if (ctx.io_log) {
        enzo::print(ctx.log, "H5Dopen with Name = {}\n", spec.output_path);
      }
      AssertH5ValidId(dset_id);
    }

    // Skip H5Dwrite on empty ranks (their file dataspace has length 1) and close all handles.
    if (ctx.number_of_particles > 0) {
      h5_status = H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, bufs.out);
      if (ctx.io_log) {
        enzo::print(ctx.log, "H5Dwrite: {}\n", h5_status);
      }
      AssertH5Ok(h5_status);
    }

    h5_status = H5Dclose(dset_id);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Dclose: {}\n", h5_status);
    }
    AssertH5Ok(h5_status);

    h5_status = H5Sclose(mem_dsp_id);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
    }
    AssertH5Ok(h5_status);

    h5_status = H5Sclose(file_dsp_id);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Sclose: {}\n", h5_status);
    }
    AssertH5Ok(h5_status);

    h5_status = H5Fclose(file_id);
    if (ctx.io_log) {
      enzo::print(ctx.log, "H5Fclose: {}\n", h5_status);
    }
    AssertH5Ok(h5_status);
  }
}

// Stage 4: Exchange and write all enabled per-rank particle HDF5 output files.
//
// Dispatches PPos and PVel unconditionally (double, 3 components), PMass for modes 2 and 4
// (double, 1 component), and PType for modes 3 and 4 (int, 1 component) through the shared
// ExchangeAndWriteParticleField<T> helper so all channels share one ring/hyperslab path.
void ExchangeAndWritePGridDatasets(RingDecompCtx &ctx) {
  if (ctx.mode <= 0) {
    return;
  }

  ctx.outbuff = new double[ctx.number_of_particles];
  const RingFieldBuffers<double> double_bufs = {{ctx.buff[0], ctx.buff[1]}, ctx.outbuff};

  const ParticleFieldSpec pos_spec = {ctx.pp_in, ctx.p_pos,
                                      "Read particle positions under bit mask\n", ctx.rank};
  ExchangeAndWriteParticleField<double>(ctx, pos_spec, double_bufs);

  const ParticleFieldSpec vel_spec = {ctx.pv_in, ctx.p_vel,
                                      "Read particle velocities under bit mask\n", ctx.rank};
  ExchangeAndWriteParticleField<double>(ctx, vel_spec, double_bufs);

  if (ctx.mode == 2 || ctx.mode == 4) {
    const ParticleFieldSpec mass_spec = {ctx.pm_in, ctx.p_mass,
                                         "Read particle masses under bit mask\n", 1};
    ExchangeAndWriteParticleField<double>(ctx, mass_spec, double_bufs);
  }

  if (ctx.mode == 3 || ctx.mode == 4) {
    std::unique_ptr<int[]> ibuff0(new int[ctx.dbuff_size]);
    std::unique_ptr<int[]> ibuff1(new int[ctx.dbuff_size]);
    std::unique_ptr<int[]> outibuff(new int[ctx.number_of_particles]);
    const RingFieldBuffers<int> int_bufs = {{ibuff0.get(), ibuff1.get()}, outibuff.get()};
    const ParticleFieldSpec type_spec = {ctx.pt_in, ctx.p_type,
                                         "Read particle types under bit mask\n", 1};
    ExchangeAndWriteParticleField<int>(ctx, type_spec, int_bufs);
  }
}

}  // namespace

// Parallel ring-based particle decomposition driver for Enzo ParallelParticleIO.
//
// Partitions global 1D/2D HDF5 particle datasets (position, velocity, and optional mass/type)
// across a 3D MPI Cartesian grid matching Enzo_Dims_create without gathering all particles
// onto a single rank.
//
// Algorithm steps:
//   1. ParseArgsAndProbeParticleInputs: initialize MPI, parse CLI mode/paths, open PGlog,
//      and probe PPin HDF5 attributes.
//   2. BuildSubdomainLayoutAndReadLocalChunk: equalize per-rank slab sizes with trailing fakes,
//      compute this rank's [left, right] box, initialize the 1-bit mask, and pre-read x.
//   3. ClassifyAndRingExchangeParticleCounts: circulate x/y/z around the ring, nudge boundary
//      hits inside a local scalar, clear out-of-box mask bits, and count local particles.
//   4. ExchangeAndWritePGridDatasets: run two-pass ring extraction per channel to preserve
//      global particle order and write PPos, PVel, and optional PMass/PType HDF5 files.
//
// Conservation & MPI invariants: every real particle matches exactly one subdomain mask bit
// (fakes are padded to -1.0 outside [0, 1]^3), and all in-flight MPI_Isend buffers stay
// strictly read-only. Builds cleanly with or without USE_MPI.
int main(int argc, char *argv[]) {
  RingDecompCtx ctx;

  // Step 1: Initialize MPI (when enabled), parse CLI mode/paths, open log, and probe PPin.
  if (ParseArgsAndProbeParticleInputs(ctx, argc, argv) != 0) {
    ctx.Cleanup();
#ifdef USE_MPI
    if (ctx.mpi_initialized) {
      MPI_Finalize();
    }
#endif
    return EXIT_FAILURE;
  }

  // Step 2: Build 3D Cartesian layout, initialize bitmask, and pre-read dimension 0 of PPin.
  BuildSubdomainLayoutAndReadLocalChunk(ctx);

  // Step 3: Sweep x/y/z across the ring to classify particles and count local ownership.
  ClassifyAndRingExchangeParticleCounts(ctx);

  // Step 4: Exchange and write masked per-rank particle HDF5 datasets.
  ExchangeAndWritePGridDatasets(ctx);

  ctx.Cleanup();

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  if (ctx.jcpu == 0) {
    enzo::print(stdout, "Sort completed\n");
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return EXIT_SUCCESS;
}
