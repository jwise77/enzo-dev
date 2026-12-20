// Parallel particle sorting and distribution for ParallelParticleIO

// Robert Harkness
// April 2008

#include <mpi.h>
#include <hdf5.h>

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>

#define MAXCPU 16384
#define FAIL 1
#define MAX_LINE_LENGTH 512
#define MAX_GRID_TAG_SIZE 16
#define MAX_TASK_TAG_SIZE 16
#define GRID_TAG_FORMAT "4.4"
#define TASK_TAG_FORMAT "4.4"

#include "macros_and_parameters.h"

int Enzo_Dims_create(int nnodes, int ndims, int *dims);

int main(int argc, char *argv[]) {
  hid_t file_id, dset_id, attr_id;
  hid_t mem_dsp_id, file_dsp_id, attr_dsp_id;
  hid_t file_type_id, mem_type_id;
  hid_t int_file_type_id, int_mem_type_id;
  hid_t file_acc_template;
  hid_t xfer_prop_list;

  hsize_t dims[3];
  herr_t h5_status;
#ifndef NDEBUG
  herr_t h5_error = -1;
#endif

  hsize_t mem_stride, mem_count, attr_count;
  hsize_t slab_stride[3], slab_count[3];
  hsize_t Slab_Rank;
  hsize_t Slab_Dims[2];

  hssize_t mem_offset;
  hssize_t slab_offset[3];

  std::int64_t i;
  int j, k, m, n;
  int b, c;
  int ii, jj, kk;
  std::int64_t ic, ipc, jpc;
  int ppc, iblk;
  int hits;
  int fln, ext, lex;

  int thisnode, prevnode, nextnode, ltype, stype, ier;

  int dim, rank, ngrids, gridcounter;

  int mode;
  char *argin;
  char s1[5];
  char proc_name[MAX_LINE_LENGTH];

  int enzo_layout[3] = {0, 0, 0};

  int Starts[3];
  int Ends[3];
  int TopGridDims[3];

  double DomainLeftEdge[3] = {0.0, 0.0, 0.0};
  double DomainRightEdge[3] = {1.0, 1.0, 1.0};
  double SubDomainLeftEdge[3];
  double SubDomainRightEdge[3];
  double Left[3];
  double Right[3];
  double x0, y0, z0, dx, dy, dz, dpos;

  double GridLeft[MAXCPU][3];
  double GridRight[MAXCPU][3];

  double *outbuff = NULL;
  ;

  std::int64_t dbuff_size;
  PINT TotalParticleCount;
  int NumberOfParticles;
  int ParticleRank;

  double Start_Wall_Time, End_Wall_Time, Total_Wall_Time;

  MPI_Request req1[100];
  MPI_Request req2[100];
  MPI_Status stat[100];

  char *PPin = NULL;
  char *PVin = NULL;
  char *PMin = NULL;
  char *PTin = NULL;
  char *Extension = NULL;

  int io_log = 1;
  int io_log_d = 0;

  //

  int mpi_argc;
  int mpi_size;
  int mpi_rank;

  MPI_Datatype Type;
  int Count;
  int Source;
  int Dest;
  int Tag;

  int lname;

  //  MPI_Arg mpi_layout[3] = {0,0,0};
  //  MPI_Arg ncpu, jcpu

  int mpi_layout[3] = {0, 0, 0};
  int ncpu, jcpu;

  //

  mpi_argc = argc;

  MPI_Init(&mpi_argc, &argv);
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  MPI_Get_processor_name(proc_name, &lname);
  if (lname < 0)
    lname = 0;
  if (static_cast<std::size_t>(lname) >= sizeof(proc_name))
    lname = static_cast<int>(sizeof(proc_name)) - 1;
  proc_name[lname] = '\0';

  enzo::print(stderr, "Proc {} of {} is {}\n", mpi_rank, mpi_size, proc_name);

  ncpu = mpi_size;
  jcpu = mpi_rank;
  if (ncpu <= 0 || ncpu > MAXCPU) {
    enzo::print(stderr, "Invalid MPI communicator size {} (MAXCPU = {})\n", ncpu, MAXCPU);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  /* 
  if ( argc != 5 )
  {
    fprintf(stderr, "USAGE: ring ParticlePositionFile ParticleVelocityFile ParticleMassFile ParticleTypeFile\n");
    MPI_Finalize();
    return FAIL;
  }
*/

  /*
  Mode = 1 then Position and Velocity only
  Mode = 2 then Position, Velocity and Mass
  Mode = 3 then Position, Velocity and Type
  Mode = 4 then Position, Velocity, Mass and Type

  If Mode = 1, skip mass and type
  If Mode = 2, skip type
  If Mode = 3, skip mass

  If Mode = 2 or 4, do mass
  If Mode = 3 or 4, do type
*/

  /* 
  PPin = argv[1];
  PVin = argv[2];
  PMin = argv[3];
  PTin = argv[4];
*/

  argin = (argc > 1) ? argv[1] : NULL;
  mode = 0;

  if (argc == 4) {
    enzo::copy_str(s1, "pv");
    i = strcmp(argin, s1);
    if (i == 0) {
      mode = 1;
      PPin = argv[2];
      PVin = argv[3];
      if (mpi_rank == 0) {
        enzo::print("Input arg {} should be pv\n", argin);
        enzo::print("PPin = {}\n", PPin);
        enzo::print("PVin = {}\n", PVin);
      }
    }
  }

  if (argc == 5) {
    enzo::copy_str(s1, "pvm");
    i = strcmp(argin, s1);
    if (i == 0) {
      mode = 2;
      PPin = argv[2];
      PVin = argv[3];
      PMin = argv[4];
      if (mpi_rank == 0) {
        enzo::print("Input arg {} should be pvm\n", argin);
        enzo::print("PPin = {}\n", PPin);
        enzo::print("PVin = {}\n", PVin);
        enzo::print("PMin = {}\n", PMin);
      }
    }

    enzo::copy_str(s1, "pvt");
    i = strcmp(argin, s1);
    if (i == 0) {
      mode = 3;
      PPin = argv[2];
      PVin = argv[3];
      PTin = argv[4];
      if (mpi_rank == 0) {
        enzo::print("Input arg {} should be pvt\n", argin);
        enzo::print("PPin = {}\n", PPin);
        enzo::print("PVin = {}\n", PVin);
        enzo::print("PTin = {}\n", PTin);
      }
    }
  }

  if (argc == 6) {
    enzo::copy_str(s1, "pvmt");
    i = strcmp(argin, s1);
    if (i == 0) {
      mode = 4;
      PPin = argv[2];
      PVin = argv[3];
      PMin = argv[4];
      PTin = argv[5];
      if (mpi_rank == 0) {
        enzo::print("Input arg {} should be pvmt\n", argin);
        enzo::print("PPin = {}\n", PPin);
        enzo::print("PVin = {}\n", PVin);
        enzo::print("PMin = {}\n", PMin);
        enzo::print("PTin = {}\n", PTin);
      }
    }

    enzo::copy_str(s1, "pvtm");
    i = strcmp(argin, s1);
    if (i == 0) {
      mode = 4;
      PPin = argv[2];
      PVin = argv[3];
      PTin = argv[4];
      PMin = argv[5];
      if (mpi_rank == 0) {
        enzo::print("Input arg {} should be pvtm\n", argin);
        enzo::print("PPin = {}\n", PPin);
        enzo::print("PVin = {}\n", PVin);
        enzo::print("PMin = {}\n", PMin);
        enzo::print("PTin = {}\n", PTin);
      }
    }
  }

  // printf("Mode = %d\n", mode);

  if (mode == 0) {
    if (mpi_rank == 0) {
      enzo::print("Error: no matching keys\n");
    }
    MPI_Finalize();
    return EXIT_FAILURE;
  }

  if (mode > 0) {
    if (mpi_rank == 0) {
      enzo::print("Read Position\n");
      enzo::print("Read Velocity\n");
    }
  }

  if ((mode == 2) || (mode == 4)) {
    if (mpi_rank == 0) {
      enzo::print("Read Mass\n");
    }
  }

  if ((mode == 3) || (mode == 4)) {
    if (mpi_rank == 0) {
      enzo::print("Read Type\n");
    }
  }

  FILE *log;
  char pid[MAX_GRID_TAG_SIZE];

  lex = 0;
  fln = strlen(PPin);
  ext = strcspn(PPin, ".");

  if (fln - ext > 0) {
    lex = strlen(strstr(PPin, "."));
    Extension = new char[MAX_LINE_LENGTH];
    enzo::copy_str(Extension, MAX_LINE_LENGTH, strstr(PPin, "."));
    lex = strlen(Extension);
  }

  enzo::format_to_buf(pid, "{:04d}", jcpu);

  char *pgname = new char[MAX_LINE_LENGTH];
  enzo::copy_str(pgname, MAX_LINE_LENGTH, "PGlog");
  enzo::append_str(pgname, MAX_LINE_LENGTH, pid);
  if (lex > 0)
    enzo::append_str(pgname, MAX_LINE_LENGTH, Extension);

  log = fopen(pgname, "a");

  char *PPos = new char[MAX_LINE_LENGTH];
  enzo::copy_str(PPos, MAX_LINE_LENGTH, "PPos");
  enzo::append_str(PPos, MAX_LINE_LENGTH, pid);
  if (lex > 0)
    enzo::append_str(PPos, MAX_LINE_LENGTH, Extension);

  char *PVel = new char[MAX_LINE_LENGTH];
  enzo::copy_str(PVel, MAX_LINE_LENGTH, "PVel");
  enzo::append_str(PVel, MAX_LINE_LENGTH, pid);
  if (lex > 0)
    enzo::append_str(PVel, MAX_LINE_LENGTH, Extension);

  char *PPro = new char[MAX_LINE_LENGTH];
  enzo::copy_str(PPro, MAX_LINE_LENGTH, "PPro");
  enzo::append_str(PPro, MAX_LINE_LENGTH, pid);
  if (lex > 0)
    enzo::append_str(PPro, MAX_LINE_LENGTH, Extension);

  char *PMass = new char[MAX_LINE_LENGTH];
  enzo::copy_str(PMass, MAX_LINE_LENGTH, "PMass");
  enzo::append_str(PMass, MAX_LINE_LENGTH, pid);
  if (lex > 0)
    enzo::append_str(PMass, MAX_LINE_LENGTH, Extension);

  char *PType = new char[MAX_LINE_LENGTH];
  enzo::copy_str(PType, MAX_LINE_LENGTH, "PType");
  enzo::append_str(PType, MAX_LINE_LENGTH, pid);
  if (lex > 0)
    enzo::append_str(PType, MAX_LINE_LENGTH, Extension);

  mem_type_id = enzo::hdf5_mem_type<double>();
  file_type_id = enzo::hdf5_file_type<double>();

  file_id = H5Fopen(PPin, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (io_log)
    enzo::print(log, "H5Fopen with Name = {}\n", PPin);
  assert(file_id != h5_error);

  dset_id = H5Dopen(file_id, PPin);
  if (io_log)
    enzo::print(log, "H5Dopen with Name = {}\n", PPin);
  assert(dset_id != h5_error);

  attr_id = H5Aopen_name(dset_id, "Component_Rank");
  if (io_log)
    enzo::print(log, "H5Aopen with Name = Component_Rank\n");
  assert(attr_id != h5_error);

  h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<int>(), &ParticleRank);
  if (io_log)
    enzo::print(log, "H5Aread: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log, "H5Aclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  attr_id = H5Aopen_name(dset_id, "Component_Size");
  if (io_log)
    enzo::print(log, "H5Aopen with Name = Component_Size\n");
  assert(attr_id != h5_error);

  h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<PINT>(), &TotalParticleCount);
  if (io_log)
    enzo::print(log, "H5Aread: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log, "H5Aclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  attr_count = 3;

  attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
  if (io_log)
    enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
  assert(attr_dsp_id != h5_error);

  attr_id = H5Aopen_name(dset_id, "TopGridStart");
  if (io_log)
    enzo::print(log, "H5Aopen with Name = TopGridStart\n");
  assert(attr_id != h5_error);

  h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<int>(), Starts);
  if (io_log)
    enzo::print(log, "H5Aread: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log, "H5Aclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  attr_id = H5Aopen_name(dset_id, "TopGridEnd");
  if (io_log)
    enzo::print(log, "H5Aopen with Name = TopGridEnd\n");
  assert(attr_id != h5_error);

  h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<int>(), Ends);
  if (io_log)
    enzo::print(log, "H5Aread: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log, "H5Aclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  attr_id = H5Aopen_name(dset_id, "TopGridDims");
  if (io_log)
    enzo::print(log, "H5Aopen with Name = TopGridDims\n");
  assert(attr_id != h5_error);

  h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<int>(), TopGridDims);
  if (io_log)
    enzo::print(log, "H5Aread: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log, "H5Aclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Sclose(attr_dsp_id);
  if (io_log)
    enzo::print(log, "H5Sclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Dclose(dset_id);
  if (io_log)
    enzo::print(log, "H5Dclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  h5_status = H5Fclose(file_id);
  if (io_log)
    enzo::print(log, "H5Fclose: {}\n", h5_status);
  assert(h5_status != h5_error);

  // Divide particles among cpus and introduce fake particles
  // to keep FakePC % Ncpu = 0
  // Set the xyz values to -1.0 so they are excluded

  PINT FakeParticleCount;
  PINT Fakes;
  PINT ParticlesPerCPU;
  std::int64_t nfake;

  if (TotalParticleCount % ncpu == 0) {
    ParticlesPerCPU = TotalParticleCount / ncpu;
    FakeParticleCount = ncpu * ParticlesPerCPU;
    Fakes = 0;
  } else {
    ParticlesPerCPU = TotalParticleCount / ncpu + 1;
    FakeParticleCount = ncpu * ParticlesPerCPU;
    Fakes = FakeParticleCount - TotalParticleCount;
  }

  enzo::print(stderr, "PROC {} : ParticlesPerCPU = {}, FakeParticleCount = {}, Fakes = {}\n", jcpu,
              ParticlesPerCPU, FakeParticleCount, Fakes);

  dbuff_size = ParticlesPerCPU;

  double *buff[2];
  buff[0] = new double[dbuff_size];
  buff[1] = new double[dbuff_size];

  double tiny_shift = 1e-12;

  rank = 3;
  ngrids = 1;

  // MPI_Dims_create(ncpu, rank, mpi_layout);

  Enzo_Dims_create(ncpu, rank, mpi_layout);

  /*
  if (rank == 3 && ncpu == 8)
  {
    for (dim = 0; dim < rank; dim++)
    {
      mpi_layout[dim] = 2;
    }
    printf("NCPU = 8 ==> coerced to 2**3\n");
  }
 
  if (rank == 3 && ncpu == 64)
  {
    for (dim = 0; dim < rank; dim++)
    {
      mpi_layout[dim] = 4;
    }
    printf("NCPU = 64 ==> coerced to 4**3\n");
  }

  if (rank == 3 && ncpu == 125)
  {
    for (dim = 0; dim < rank; dim++)
    {
      mpi_layout[dim] = 5;
    }
    printf("NCPU = 64 ==> coerced to 4**3\n");
  }

  if (rank == 3 && ncpu == 216)
  {
    for (dim = 0; dim < rank; dim++)
    {
      mpi_layout[dim] = 6;
    }
    printf("NCPU = 216 ==> coerced to 6**3\n");
  }
*/

  for (dim = 0; dim < rank; dim++) {
    enzo_layout[dim] = mpi_layout[rank - 1 - dim];
    ngrids *= enzo_layout[dim];
  }

  if (jcpu == 0) {
    enzo::print(stderr, "NumberOfGrids = {}\n", ngrids);
    enzo::print(stderr, "ENZO_layout {} x {} x {}\n", enzo_layout[0], enzo_layout[1],
                enzo_layout[2]);
  }

  enzo::print(log, "NumberOfGrids = {}\n", ngrids);
  enzo::print(log, "ENZO_layout {} {} {}\n", enzo_layout[0], enzo_layout[1], enzo_layout[2]);

  enzo::print(log, "TopGridDims = {} {} {}\n", TopGridDims[0], TopGridDims[1], TopGridDims[2]);
  enzo::print(log, "TopGridStart = {} {} {}\n", Starts[0], Starts[1], Starts[2]);
  enzo::print(log, "TopGridEnd = {} {} {}\n", Ends[0], Ends[1], Ends[2]);

  for (dim = 0; dim < rank; dim++) {
    SubDomainLeftEdge[dim] =
        Starts[dim] * (DomainRightEdge[dim] - DomainLeftEdge[dim]) / ((double)TopGridDims[dim]);
    SubDomainRightEdge[dim] =
        (Ends[dim] + 1) * (DomainRightEdge[dim] - DomainLeftEdge[dim]) / ((double)TopGridDims[dim]);
    //  SubCellWidth[dim] = (SubDomainRightEdge[dim]-SubDomainLeftEdge[dim])/((double) enzo_layout[dim]);
  }

  x0 = SubDomainLeftEdge[0];
  y0 = SubDomainLeftEdge[1];
  z0 = SubDomainLeftEdge[2];

  dx = (SubDomainRightEdge[0] - SubDomainLeftEdge[0]) / ((double)enzo_layout[0]);
  dy = (SubDomainRightEdge[1] - SubDomainLeftEdge[1]) / ((double)enzo_layout[1]);
  dz = (SubDomainRightEdge[2] - SubDomainLeftEdge[2]) / ((double)enzo_layout[2]);

  b = enzo_layout[1];
  c = enzo_layout[2];

  gridcounter = 0;

  for (kk = 0; kk < enzo_layout[2]; kk++)
    for (jj = 0; jj < enzo_layout[1]; jj++)
      for (ii = 0; ii < enzo_layout[0]; ii++) {
        n = gridcounter;

        if (n == jcpu) {
          // rank to coordinate
          m = n;
          i = m / (b * c);
          m = m % (b * c);
          j = m / c;
          m = m % c;
          k = m;
          // coordinate to rank check
          m = ((i * b * c) + j * c) + k;
          enzo::print(log, "Grid {}  {{{} {} {}}}  {}\n", n, i, j, k, m);

          Left[0] = x0 + dx * (double)ii;
          Right[0] = x0 + dx * (double)(ii + 1);
          Left[1] = y0 + dy * (double)jj;
          Right[1] = y0 + dy * (double)(jj + 1);
          Left[2] = z0 + dz * (double)kk;
          Right[2] = z0 + dz * (double)(kk + 1);

          GridLeft[jcpu][0] = Left[0];
          GridLeft[jcpu][1] = Left[1];
          GridLeft[jcpu][2] = Left[2];

          GridRight[jcpu][0] = Right[0];
          GridRight[jcpu][1] = Right[1];
          GridRight[jcpu][2] = Right[2];

          for (m = 0; m < rank; m++)
            enzo::print(log, "Grid {}    Left   {:16.8f}   Right  {:16.8f}\n", gridcounter, Left[m],
                        Right[m]);
        }

        gridcounter++;
      }

  // Particle mask array - one bit per particle

  unsigned int *BitArray = NULL;
  unsigned int *BitMask = NULL;
  unsigned int BitsPerInt;
  std::size_t BitMaskSize;
  unsigned int BitMaskTrue;
  unsigned int TestBit;
  std::uint64_t MaskAddr;
  std::size_t WordAddr;
  unsigned int BitAddr;

  int XMask;

  BitsPerInt = 8 * sizeof(BitsPerInt);
  BitMaskSize = static_cast<std::size_t>(FakeParticleCount / BitsPerInt) + 1;

  BitMask = new unsigned int[BitMaskSize];
  BitArray = new unsigned int[BitsPerInt];

  for (std::size_t ui = 0; ui < BitMaskSize; ui++)
    BitMask[ui] = 0;

  BitArray[BitsPerInt - 1] = 1;
  BitMaskTrue = 1;

  for (i = BitsPerInt - 1; i > 0; i--) {
    BitArray[i - 1] = 2 * BitArray[i];
    BitMaskTrue = (BitMaskTrue | BitArray[i - 1]);
  }

  for (std::size_t ui = 0; ui < BitMaskSize; ui++)
    BitMask[ui] = BitMaskTrue;

  hits = 0;  // count direct hits on grid boundaries

  Start_Wall_Time = MPI_Wtime();

  for (dim = 0; dim < rank; dim++) {
    dims[0] = 3;
    dims[1] = TotalParticleCount;

    mem_type_id = enzo::hdf5_mem_type<double>();

    //  file_acc_template = H5Pcreate (H5P_FILE_ACCESS);
    //    if (io_log) fprintf(log, "H5Pcreate file_access_template\n");
    //    assert( file_acc_template != h5_error );

    //  h5_status = H5Pset_fapl_mpio(file_acc_template, MPI_COMM_WORLD, MPI_INFO_NULL);
    //    if (io_log) fprintf(log, "H5Pset_fapl_mpio: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    file_acc_template = H5P_DEFAULT;
    if (io_log)
      enzo::print(log, "Default file_access_template\n");

    file_id = H5Fopen(PPin, H5F_ACC_RDONLY, file_acc_template);
    if (io_log)
      enzo::print(log, "H5Fopen with Name = {}\n", PPin);
    assert(file_id != h5_error);

    dset_id = H5Dopen(file_id, PPin);
    if (io_log)
      enzo::print(log, "H5Dopen with Name = {}\n", PPin);
    assert(dset_id != h5_error);

    mem_offset = 0;
    mem_count = ParticlesPerCPU;
    mem_stride = 1;

    if (jcpu == ncpu - 1) {
      mem_count = ParticlesPerCPU - Fakes;
    }

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
    assert(mem_dsp_id != h5_error);

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    file_dsp_id = H5Screate_simple((std::int32_t)2, dims, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
    assert(file_dsp_id != h5_error);

    slab_offset[0] = dim;  // x,y,z
    slab_stride[0] = 1;
    slab_count[0] = 1;

    slab_offset[1] = jcpu * ParticlesPerCPU;
    slab_stride[1] = 1;
    slab_count[1] = ParticlesPerCPU;

    if (jcpu == ncpu - 1) {
      slab_count[1] = ParticlesPerCPU - Fakes;
    }

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  xfer_prop_list = H5Pcreate (H5P_DATASET_XFER);
    //    if (io_log) fprintf(log, "H5Pcreate xfer_prop_list\n");
    //    assert( xfer_prop_list != h5_error );

    //  h5_status = H5Pset_dxpl_mpio(xfer_prop_list, H5FD_MPIO_COLLECTIVE);
    //    if (io_log) fprintf(log, "H5Pset_dxpl_mpio: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    xfer_prop_list = H5P_DEFAULT;
    if (io_log)
      enzo::print(log, "Default xfer_prop_list\n");

    h5_status = H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, xfer_prop_list, buff[0]);
    assert(h5_status != h5_error);

    //  h5_status = H5Pclose(xfer_prop_list);
    //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log, "H5Dclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log, "H5Fclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  h5_status = H5Pclose(file_acc_template);
    //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    if (jcpu == ncpu - 1) {
      for (nfake = 0; nfake < Fakes; nfake++) {
        buff[0][ParticlesPerCPU - Fakes + nfake] = -1.0;
      }
    }

    if (io_log_d) {
      enzo::print(log, "Proc {} Dim {}\n", jcpu, dim);
      for (i = 0; i < ParticlesPerCPU; i++) {
        enzo::print(log, "{:8.4f}", buff[0][i]);
        if (((i + 1) % 16) == 0)
          enzo::print(log, "\n");
      }
      enzo::print(log, "\n");
    }

    MPI_Barrier(MPI_COMM_WORLD);

    thisnode = jcpu;
    nextnode = (thisnode + 1) % ncpu;
    prevnode = (thisnode - 1 + ncpu) % ncpu;

    enzo::print(log, "P:  {} {} {}\n", prevnode, thisnode, nextnode);

    stype = 30000 + thisnode;
    ltype = 30000 + nextnode;

    for (k = 0; k < ncpu; k++) {
      i = (k) % 2;
      j = (k + 1) % 2;

      MPI_Barrier(MPI_COMM_WORLD);

      /* Transmit right
    ier = MPI_Irecv( buff[j], ParticlesPerCPU, MPI_DOUBLE, prevnode, rtype, MPI_COMM_WORLD, req1 );
    if (io_log) fprintf(log, "IRECV proc %" ISYM " buffer[%" ISYM "] err %" ISYM "\n", thisnode, j, ier);
 
    ier = MPI_Isend( buff[i], ParticlesPerCPU, MPI_DOUBLE, nextnode, stype, MPI_COMM_WORLD, req2 );
    if (io_log) fprintf(log, "SEND proc %" ISYM " buffer[%" ISYM "] err %" ISYM "\n", thisnode, i, ier);
  */

      /* Transmit left */

      Count = enzo::mpi_count(ParticlesPerCPU);
      Source = nextnode;
      Tag = ltype;
      Type = MPI_DOUBLE;

      //    ier = MPI_Irecv( buff[j], ParticlesPerCPU, MPI_DOUBLE, nextnode, ltype, MPI_COMM_WORLD, req1 );
      ier = MPI_Irecv(buff[j], Count, Type, Source, Tag, MPI_COMM_WORLD, req1);
      if (io_log)
        enzo::print(log, "IRECV proc {} buffer[{}] err {}\n", thisnode, j, ier);

      Count = enzo::mpi_count(ParticlesPerCPU);
      Dest = prevnode;
      Tag = stype;
      Type = MPI_DOUBLE;

      //    ier = MPI_Isend( buff[i], ParticlesPerCPU, MPI_DOUBLE, prevnode, stype, MPI_COMM_WORLD, req2 );
      ier = MPI_Isend(buff[i], Count, Type, Dest, Tag, MPI_COMM_WORLD, req2);
      if (io_log)
        enzo::print(log, "SEND proc {} buffer[{}] err {}\n", thisnode, i, ier);

      // work on buff[i]

      if (io_log)
        enzo::print(log, "WORK on buffer[{}]\n", i);

      /*
    if (io_log_d)
    {
          fprintf(log, "Proc %" ISYM " Dim %" ISYM " K %" ISYM " Buffer%" ISYM "\n", jcpu, dim, k, i);
          for (int idim = 0; idim < ParticlesPerCPU; idim++ )
          {
            fprintf(log, "%8.4" FSYM, buff[i][idim]);
            if ( ((idim+1) % 16) == 0 )
              fprintf(log, "\n");
          }
          fprintf(log, "\n");
    }
*/

      /* Transmit right
    ipc = (jcpu-k+ncpu) % ncpu;
  */

      /* Transmit left */
      ipc = (jcpu + k + ncpu) % ncpu;

      ipc = ipc * ParticlesPerCPU;
      jpc = ipc + ParticlesPerCPU - 1;

      if (io_log)
        enzo::print(log, "ipc = {} to {}\n", ipc, jpc);
      if (io_log)
        enzo::print(log, "left {:6.4f}, right {:6.4f}\n", Left[dim], Right[dim]);

      for (ic = 0; ic < ParticlesPerCPU; ic++) {
        dpos = (double)buff[i][ic];

        if (dpos == Left[dim]) {
          //fprintf(stderr, "Particle on left boundary [%" ISYM "] [%" ISYM "] %16.8" FSYM "\n", i, ic, buff[i][ic]);
          dpos += tiny_shift;
          buff[i][ic] = dpos;
          hits = hits + 1;
        }

        if (dpos == Right[dim]) {
          //fprintf(stderr, "Particle on right boundary [%" ISYM "] [%" ISYM "] %16.8" FSYM "\n", i, ic, buff[i][ic]);
          if (dpos == SubDomainRightEdge[dim]) {
            dpos -= tiny_shift;
          } else {
            dpos += tiny_shift;
          }
          buff[i][ic] = dpos;
          hits = hits + 1;
        }

        if (dpos < Left[dim] || dpos > Right[dim]) {
          //  Mask[ipc] = 0;
          MaskAddr = ipc;
          WordAddr = MaskAddr / BitsPerInt;
          BitAddr = MaskAddr % BitsPerInt;
          TestBit = (BitMask[WordAddr] & BitArray[BitAddr]);
          if (TestBit != 0)
            BitMask[WordAddr] = (BitMask[WordAddr] ^ BitArray[BitAddr]);
        }
        ipc++;
      }

      /*
    if (io_log_d)
    {
      for (ic = 0; ic < FakeParticleCount; ic++)
      {
        fprintf(log, "%1" ISYM, Mask[ic]);
        if ( ((ic+1) % 128) == 0 )
          fprintf(log, "\n");
      }
      fprintf(log, "\n");
    }
*/

      ier = MPI_Wait(req2, stat);
      if (io_log)
        enzo::print(log, "WAIT2 proc {} err {}\n", thisnode, ier);
      ier = MPI_Wait(req1, stat);
      if (io_log)
        enzo::print(log, "WAIT1 proc {} err {}\n", thisnode, ier);

      MPI_Barrier(MPI_COMM_WORLD);

    }  // End loop over ring

  }  // End loop over {x,y,z}

  End_Wall_Time = MPI_Wtime();
  Total_Wall_Time = End_Wall_Time - Start_Wall_Time;
  enzo::print("{}: {:16.8f} {:16.8f} {:16.8f}\n", jcpu, Start_Wall_Time, End_Wall_Time,
              Total_Wall_Time);

  // FAIL here if any particles are on the mesh
  // Do not count the fakes

  enzo::print(stderr, "Proc {}: Particles shifted from grid boundary {} times.\n", jcpu, hits);
  //  assert( hits == 0 );

  // CHOP if(0)
  // CHOP {

  NumberOfParticles = 0;

  for (i = 0; i < FakeParticleCount; i++) {
    XMask = 1;
    MaskAddr = i;
    WordAddr = MaskAddr / BitsPerInt;
    BitAddr = MaskAddr % BitsPerInt;
    TestBit = (BitMask[WordAddr] & BitArray[BitAddr]);
    if (TestBit == 0)
      XMask = 0;
    if (io_log_d) {
      enzo::print(log, "{:1d}", XMask);
      if (((i + 1) % 128) == 0) {
        enzo::print(log, "\n");
      }
    }
    NumberOfParticles += XMask;
  }

  if (io_log_d)
    enzo::print(log, "\n");

  enzo::print(log, "Grid {}:  NumberOfParticles {}\n", jcpu, NumberOfParticles);

  /*
  if (io_log_d)
  {
    for (i = 0; i < FakeParticleCount; i++)
    {
      fprintf(log, "%1" ISYM, Mask[i]);
      if ( ((i+1) % 128) == 0 )
        fprintf(log, "\n");
    }
    fprintf(log, "\n");
  }
*/

  //  Read particle data under bit mask

  if (mode > 0) {
    if (io_log)
      enzo::print(log, "Read particle positions under bit mask\n");

    //  double *outbuff = NULL;

    outbuff = new double[NumberOfParticles];

    for (dim = 0; dim < rank; dim++) {
      ppc = 0;  // output particle counter

      dims[0] = 3;
      dims[1] = TotalParticleCount;

      mem_type_id = enzo::hdf5_mem_type<double>();

      //  file_acc_template = H5Pcreate (H5P_FILE_ACCESS);
      //    if (io_log) fprintf(log, "H5Pcreate file_acc_template\n");
      //    assert( file_acc_template != h5_error );

      //  h5_status = H5Pset_fapl_mpio(file_acc_template, MPI_COMM_WORLD, MPI_INFO_NULL);
      //    if (io_log) fprintf(log, "H5Pset_fapl_mpio: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      file_acc_template = H5P_DEFAULT;
      if (io_log)
        enzo::print(log, "Default file_acc_template\n");

      file_id = H5Fopen(PPin, H5F_ACC_RDONLY, file_acc_template);
      if (io_log)
        enzo::print(log, "H5Fopen with Name = {}\n", PPin);
      assert(file_id != h5_error);

      dset_id = H5Dopen(file_id, PPin);
      if (io_log)
        enzo::print(log, "H5Dopen with name = {}\n", PPin);
      assert(dset_id != h5_error);

      mem_offset = 0;
      mem_count = ParticlesPerCPU;
      mem_stride = 1;

      if (jcpu == ncpu - 1) {
        mem_count = ParticlesPerCPU - Fakes;
      }

      mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
      assert(mem_dsp_id != h5_error);

      h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                      &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      file_dsp_id = H5Screate_simple((std::int32_t)2, dims, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
      assert(file_dsp_id != h5_error);

      slab_offset[0] = dim;  // x,y,z
      slab_stride[0] = 1;
      slab_count[0] = 1;

      slab_offset[1] = jcpu * ParticlesPerCPU;
      slab_stride[1] = 1;
      slab_count[1] = ParticlesPerCPU;

      if (jcpu == ncpu - 1) {
        slab_count[1] = ParticlesPerCPU - Fakes;
      }

      h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                      slab_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      //  xfer_prop_list = H5Pcreate (H5P_DATASET_XFER);
      //    if (io_log) fprintf(log, "H5Pcreate: %" ISYM "\n", xfer_prop_list);
      //    assert( xfer_prop_list != h5_error );

      //  h5_status = H5Pset_dxpl_mpio(xfer_prop_list, H5FD_MPIO_COLLECTIVE);
      //    if (io_log) fprintf(log, "H5Pset_dxpl_mpio: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      xfer_prop_list = H5P_DEFAULT;
      if (io_log)
        enzo::print(log, "Default xfer_prop_list\n");

      h5_status = H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, xfer_prop_list, buff[0]);
      if (io_log)
        enzo::print(log, "H5Dread: {}\n", h5_status);
      assert(h5_status != h5_error);

      //  h5_status = H5Pclose(xfer_prop_list);
      //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(mem_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log, "H5Dclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Fclose(file_id);
      if (io_log)
        enzo::print(log, "H5Fclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      //  h5_status = H5Pclose(file_acc_template);
      //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      /*
  if ( jcpu == ncpu - 1 )
  {
     for ( nfake = 0; nfake < Fakes; nfake++ )
     {
       buff[0][ParticlesPerCPU - Fakes + nfake] = -1.0;
     }
  }
*/

      MPI_Barrier(MPI_COMM_WORLD);

      thisnode = jcpu;
      nextnode = (thisnode + 1) % ncpu;
      prevnode = (thisnode - 1 + ncpu) % ncpu;

      stype = 30000 + thisnode;
      ltype = 30000 + nextnode;

      iblk = -((ncpu - jcpu) % ncpu);

      for (k = 0; k < 2 * ncpu; k++)  // two passes
      {
        i = (k) % 2;
        j = (k + 1) % 2;

        MPI_Barrier(MPI_COMM_WORLD);

        // Transmit left

        Count = enzo::mpi_count(ParticlesPerCPU);
        Source = nextnode;
        Tag = ltype;
        Type = MPI_DOUBLE;

        //  ier = MPI_Irecv( buff[j], ParticlesPerCPU, MPI_DOUBLE, nextnode, ltype, MPI_COMM_WORLD, req1 );
        ier = MPI_Irecv(buff[j], Count, Type, Source, Tag, MPI_COMM_WORLD, req1);
        if (io_log)
          enzo::print(log, "IRECV proc {} buffer[{}] err {}\n", thisnode, j, ier);

        Count = enzo::mpi_count(ParticlesPerCPU);
        Dest = prevnode;
        Tag = stype;
        Type = MPI_DOUBLE;

        //  ier = MPI_Isend( buff[i], ParticlesPerCPU, MPI_DOUBLE, prevnode, stype, MPI_COMM_WORLD, req2 );
        ier = MPI_Isend(buff[i], Count, Type, Dest, Tag, MPI_COMM_WORLD, req2);
        if (io_log)
          enzo::print(log, "SEND proc {} buffer[{}] err {}\n", thisnode, i, ier);

        // work on buff[i]

        if (io_log)
          enzo::print(log, "K = {}, IBLK = {}\n", k, iblk);

        if (iblk > -1 && iblk < ncpu) {
          ipc = (jcpu + k + ncpu) % ncpu;

          ipc = ipc * ParticlesPerCPU;
          jpc = ipc + ParticlesPerCPU - 1;

          if (io_log)
            enzo::print(log, "  ipc = {} to {}\n", ipc, jpc);

          for (ic = 0; ic < ParticlesPerCPU; ic++) {
            MaskAddr = ipc;
            WordAddr = MaskAddr / BitsPerInt;
            BitAddr = MaskAddr % BitsPerInt;
            TestBit = (BitMask[WordAddr] & BitArray[BitAddr]);
            if (TestBit == 0)
              XMask = 0;
            if (TestBit != 0) {
              XMask = 1;
              outbuff[ppc] = buff[i][ic];
              ppc++;
            }
            ipc++;
          }
        }

        iblk++;

        ier = MPI_Wait(req2, stat);
        ier = MPI_Wait(req1, stat);

        if (io_log)
          enzo::print(log, "WAIT proc {} err {}\n", thisnode, ier);

      }  // end loop over rings

      enzo::print(log, "L {:8.4f}  R {:8.4f}\n", GridLeft[jcpu][dim], GridRight[jcpu][dim]);

      if (io_log_d) {
        for (i = 0; i < NumberOfParticles; i++) {
          enzo::print(log, "{:8.4f}", outbuff[i]);
          if (((i + 1) % 16) == 0)
            enzo::print(log, "\n");
        }
        enzo::print(log, "\n");
      }

      Slab_Rank = 2;
      Slab_Dims[0] = 3;
      Slab_Dims[1] = NumberOfParticles;

      if (NumberOfParticles == 0) {
        Slab_Dims[1] = 1;
      }

      /*
  component_rank_attr = 3;
  component_size_attr = NumberOfParticles;
  field_rank_attr = 1;
  field_dims_attr = NumberOfParticles;
*/

      // Data in memory is considered 1D, stride 1, with zero offset

      mem_stride = 1;                 // contiguous elements
      mem_count = NumberOfParticles;  // number of elements in field
      mem_offset = 0;                 // zero offset in buffer

      if (NumberOfParticles == 0) {
        mem_count = 1;
      }

      // 1D memory model

      mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
      assert(mem_dsp_id != h5_error);

      h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                      &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      // Data in the file is (1+Rank)D with Npart components per grid point.
      // Offset[0] is the component Part of Npart components.  Data for each
      // Part are contiguous in the file, so stride = 1.

      slab_stride[0] = 1;    // contiguous elements
      slab_count[0] = 1;     // one component per call
      slab_offset[0] = dim;  // component Part of Npart

      slab_stride[1] = 1;                 // contiguous elements
      slab_count[1] = NumberOfParticles;  // field dimensions
      slab_offset[1] = 0;                 // complete field, no offset

      if (NumberOfParticles == 0) {
        slab_count[1] = 1;
      }

      file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
      assert(file_dsp_id != h5_error);

      h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                      slab_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      if (dim == 0) {
        file_id = H5Fcreate(PPos, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Fcreate with name = {}\n", PPos);
        assert(file_id != h5_error);

        dset_id = H5Dcreate(file_id, PPos, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Dcreate with Name = {}\n", PPos);
        assert(dset_id != h5_error);

        attr_count = 1;

        attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
        if (io_log)
          enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
        assert(attr_dsp_id != h5_error);

        attr_id = H5Acreate(dset_id, "NumberOfParticles", enzo::hdf5_file_type<int>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = NumberOfParticles\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &NumberOfParticles);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        attr_id = H5Acreate(dset_id, "TotalParticleCount", enzo::hdf5_file_type<PINT>(),
                            attr_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = TotalParticleCount\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<PINT>(), &TotalParticleCount);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Sclose(attr_dsp_id);
        if (io_log)
          enzo::print(log, "H5Sclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        attr_count = 3;

        attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
        if (io_log)
          enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
        assert(attr_dsp_id != h5_error);

        attr_id = H5Acreate(dset_id, "GridLeft", enzo::hdf5_file_type<double>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = GridLeft\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Left);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        attr_id = H5Acreate(dset_id, "GridRight", enzo::hdf5_file_type<double>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = GridRight\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Right);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Sclose(attr_dsp_id);
        if (io_log)
          enzo::print(log, "H5Sclose: {}\n", h5_status);
        assert(h5_status != h5_error);

      } else {
        file_id = H5Fopen(PPos, H5F_ACC_RDWR, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Fopen with Name = {}\n", PPos);
        assert(file_id != h5_error);

        dset_id = H5Dopen(file_id, PPos);
        if (io_log)
          enzo::print(log, "H5Dopen with Name = {}\n", PPos);
        assert(dset_id != h5_error);
      }

      if (NumberOfParticles > 0) {
        h5_status = H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, outbuff);
        if (io_log)
          enzo::print(log, "H5Dwrite: {}\n", h5_status);
        assert(h5_status != h5_error);
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log, "H5Dclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(mem_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Fclose(file_id);
      if (io_log)
        enzo::print(log, "H5Fclose: {}\n", h5_status);
      assert(h5_status != h5_error);

    }  // end of loop over dims
  }

  //  Read particle velocities under bit mask

  if (mode > 0) {
    if (io_log)
      enzo::print(log, "Read particle velocities under bit mask\n");

    for (dim = 0; dim < rank; dim++) {
      ppc = 0;  // output particle counter

      dims[0] = 3;
      dims[1] = TotalParticleCount;

      mem_type_id = enzo::hdf5_mem_type<double>();

      //  file_acc_template = H5Pcreate (H5P_FILE_ACCESS);
      //    if (io_log) fprintf(log, "H5Pcreate file_access_template\n");
      //    assert( file_acc_template != h5_error );

      //  h5_status = H5Pset_fapl_mpio(file_acc_template, MPI_COMM_WORLD, MPI_INFO_NULL);
      //    if (io_log) fprintf(log, "H5Pset_fapl_mpio: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      file_acc_template = H5P_DEFAULT;
      if (io_log)
        enzo::print(log, "Default file_access_template\n");

      file_id = H5Fopen(PVin, H5F_ACC_RDONLY, file_acc_template);
      if (io_log)
        enzo::print(log, "H5Fopen with Name = {}\n", PVin);
      assert(file_id != h5_error);

      dset_id = H5Dopen(file_id, PVin);
      if (io_log)
        enzo::print(log, "H5Dopen with Name = {}\n", PVin);
      assert(dset_id != h5_error);

      mem_offset = 0;
      mem_count = ParticlesPerCPU;
      mem_stride = 1;

      if (jcpu == ncpu - 1) {
        mem_count = ParticlesPerCPU - Fakes;
      }

      mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
      assert(mem_dsp_id != h5_error);

      h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                      &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      file_dsp_id = H5Screate_simple((std::int32_t)2, dims, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
      assert(file_dsp_id != h5_error);

      slab_offset[0] = dim;  // x,y,z
      slab_stride[0] = 1;
      slab_count[0] = 1;

      slab_offset[1] = jcpu * ParticlesPerCPU;
      slab_stride[1] = 1;
      slab_count[1] = ParticlesPerCPU;

      if (jcpu == ncpu - 1) {
        slab_count[1] = ParticlesPerCPU - Fakes;
      }

      h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                      slab_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      //  xfer_prop_list = H5Pcreate (H5P_DATASET_XFER);
      //    if (io_log) fprintf(log, "H5Pcreate xfer_prop_list\n");
      //    assert( xfer_prop_list != h5_error );

      //  h5_status = H5Pset_dxpl_mpio(xfer_prop_list, H5FD_MPIO_COLLECTIVE);
      //    if (io_log) fprintf(log, "H5Pset_dxpl_mpio: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      xfer_prop_list = H5P_DEFAULT;
      if (io_log)
        enzo::print(log, "Default xfer_prop_list\n");

      h5_status = H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, xfer_prop_list, buff[0]);
      if (io_log)
        enzo::print(log, "H5Dread: {}\n", h5_status);
      assert(h5_status != h5_error);

      //  h5_status = H5Pclose(xfer_prop_list);
      //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(mem_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log, "H5Dclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Fclose(file_id);
      if (io_log)
        enzo::print(log, "H5Fclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      //  h5_status = H5Pclose(file_acc_template);
      //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
      //    assert( h5_status != h5_error );

      /*
  if ( jcpu == ncpu - 1 )
  {
     for ( nfake = 0; nfake < Fakes; nfake++ )
     {
       buff[0][ParticlesPerCPU - Fakes + nfake] = 0.0;
     }
  }
*/

      MPI_Barrier(MPI_COMM_WORLD);

      thisnode = jcpu;
      nextnode = (thisnode + 1) % ncpu;
      prevnode = (thisnode - 1 + ncpu) % ncpu;

      stype = 30000 + thisnode;
      ltype = 30000 + nextnode;

      iblk = -((ncpu - jcpu) % ncpu);

      for (k = 0; k < 2 * ncpu; k++)  // two passes
      {
        i = (k) % 2;
        j = (k + 1) % 2;

        MPI_Barrier(MPI_COMM_WORLD);

        // Transmit left

        Count = enzo::mpi_count(ParticlesPerCPU);
        Source = nextnode;
        Tag = ltype;
        Type = MPI_DOUBLE;

        //  ier = MPI_Irecv( buff[j], ParticlesPerCPU, MPI_DOUBLE, nextnode, ltype, MPI_COMM_WORLD, req1 );
        ier = MPI_Irecv(buff[j], Count, Type, Source, Tag, MPI_COMM_WORLD, req1);
        if (io_log)
          enzo::print(log, "IRECV proc {} buffer[{}] err {}\n", thisnode, j, ier);

        Count = enzo::mpi_count(ParticlesPerCPU);
        Dest = prevnode;
        Tag = stype;
        Type = MPI_DOUBLE;

        ier = MPI_Isend(buff[i], Count, Type, Dest, Tag, MPI_COMM_WORLD, req2);
        if (io_log)
          enzo::print(log, "SEND proc {} buffer[{}] err {}\n", thisnode, i, ier);

        // work on buff[i]

        if (io_log)
          enzo::print(log, "K = {}, IBLK = {}\n", k, iblk);

        if (iblk > -1 && iblk < ncpu) {
          ipc = (jcpu + k + ncpu) % ncpu;

          ipc = ipc * ParticlesPerCPU;
          jpc = ipc + ParticlesPerCPU - 1;

          if (io_log)
            enzo::print(log, "  ipc = {} to {}\n", ipc, jpc);

          for (ic = 0; ic < ParticlesPerCPU; ic++) {
            MaskAddr = ipc;
            WordAddr = MaskAddr / BitsPerInt;
            BitAddr = MaskAddr % BitsPerInt;
            TestBit = (BitMask[WordAddr] & BitArray[BitAddr]);
            if (TestBit == 0)
              XMask = 0;
            if (TestBit != 0) {
              XMask = 1;
              outbuff[ppc] = buff[i][ic];
              ppc++;
            }
            ipc++;
          }
        }

        iblk++;

        ier = MPI_Wait(req2, stat);
        ier = MPI_Wait(req1, stat);

        if (io_log)
          enzo::print(log, "WAIT proc {} err {}\n", thisnode, ier);

      }  // end loop over rings

      enzo::print(log, "L {:8.4f}  R {:8.4f}\n", GridLeft[jcpu][dim], GridRight[jcpu][dim]);

      if (io_log_d) {
        for (i = 0; i < NumberOfParticles; i++) {
          enzo::print(log, "{:8.4f}", outbuff[i]);
          if (((i + 1) % 16) == 0)
            enzo::print(log, "\n");
        }
        enzo::print(log, "\n");
      }

      Slab_Rank = 2;
      Slab_Dims[0] = 3;
      Slab_Dims[1] = NumberOfParticles;

      if (NumberOfParticles == 0) {
        Slab_Dims[1] = 1;
      }

      /*
  component_rank_attr = 3;
  component_size_attr = NumberOfParticles;
  field_rank_attr = 1;
  field_dims_attr = NumberOfParticles;
*/

      // Data in memory is considered 1D, stride 1, with zero offset

      mem_stride = 1;                 // contiguous elements
      mem_count = NumberOfParticles;  // number of elements in field
      mem_offset = 0;                 // zero offset in buffer

      if (NumberOfParticles == 0) {
        mem_count = 1;
      }

      // 1D memory model

      mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
      assert(mem_dsp_id != h5_error);

      h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                      &mem_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      // Data in the file is (1+Rank)D with Npart components per grid point.
      // Offset[0] is the component Part of Npart components.  Data for each
      // Part are contiguous in the file, so stride = 1.

      slab_stride[0] = 1;    // contiguous elements
      slab_count[0] = 1;     // one component per call
      slab_offset[0] = dim;  // component Part of Npart

      slab_stride[1] = 1;                 // contiguous elements
      slab_count[1] = NumberOfParticles;  // field dimensions
      slab_offset[1] = 0;                 // complete field, no offset

      if (NumberOfParticles == 0) {
        slab_count[1] = 1;
      }

      file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
      assert(file_dsp_id != h5_error);

      h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                      slab_count, NULL);
      if (io_log)
        enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
      assert(h5_status != h5_error);

      if (dim == 0) {
        file_id = H5Fcreate(PVel, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Fcreate with name = {}\n", PVel);
        assert(file_id != h5_error);

        dset_id = H5Dcreate(file_id, PVel, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Dcreate with Name = {}\n", PVel);
        assert(dset_id != h5_error);

        attr_count = 1;

        attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
        if (io_log)
          enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
        assert(attr_dsp_id != h5_error);

        attr_id = H5Acreate(dset_id, "NumberOfParticles", enzo::hdf5_file_type<int>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = NumberOfParticles\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &NumberOfParticles);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        attr_id = H5Acreate(dset_id, "TotalParticleCount", enzo::hdf5_file_type<PINT>(),
                            attr_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = TotalParticleCount\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<PINT>(), &TotalParticleCount);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Sclose(attr_dsp_id);
        if (io_log)
          enzo::print(log, "H5Sclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        attr_count = 3;

        attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
        if (io_log)
          enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
        assert(attr_dsp_id != h5_error);

        attr_id = H5Acreate(dset_id, "GridLeft", enzo::hdf5_file_type<double>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = GridLeft\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Left);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        attr_id = H5Acreate(dset_id, "GridRight", enzo::hdf5_file_type<double>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Acreate with Name = GridRight\n");
        assert(attr_id != h5_error);

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Right);
        if (io_log)
          enzo::print(log, "H5Awrite: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log, "H5Aclose: {}\n", h5_status);
        assert(h5_status != h5_error);

        h5_status = H5Sclose(attr_dsp_id);
        if (io_log)
          enzo::print(log, "H5Sclose: {}\n", h5_status);
        assert(h5_status != h5_error);

      } else {
        file_id = H5Fopen(PVel, H5F_ACC_RDWR, H5P_DEFAULT);
        if (io_log)
          enzo::print(log, "H5Fopen with Name = {}\n", PVel);
        assert(file_id != h5_error);

        dset_id = H5Dopen(file_id, PVel);
        if (io_log)
          enzo::print(log, "H5Dopen with Name = {}\n", PPos);
        assert(dset_id != h5_error);
      }

      if (NumberOfParticles > 0) {
        h5_status = H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, outbuff);
        if (io_log)
          enzo::print(log, "H5Dwrite: {}\n", h5_status);
        assert(h5_status != h5_error);
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log, "H5Dclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(mem_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Fclose(file_id);
      if (io_log)
        enzo::print(log, "H5Fclose: {}\n", h5_status);
      assert(h5_status != h5_error);

    }  // end of loop over dims
  }

  // CHOP  }

  //  Read particle masses under bit mask

  if ((mode == 2) || (mode == 4)) {
    if (io_log)
      enzo::print(log, "Read particle masses under bit mask\n");

    dim = 0;

    ppc = 0;  // output particle counter

    dims[0] = 1;
    dims[1] = TotalParticleCount;

    mem_type_id = enzo::hdf5_mem_type<double>();
    file_type_id = enzo::hdf5_file_type<double>();

    //  file_acc_template = H5Pcreate (H5P_FILE_ACCESS);
    //    if (io_log) fprintf(log, "H5Pcreate file_access_template\n");
    //    assert( file_acc_template != h5_error );

    //  h5_status = H5Pset_fapl_mpio(file_acc_template, MPI_COMM_WORLD, MPI_INFO_NULL);
    //    if (io_log) fprintf(log, "H5Pset_fapl_mpio: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    file_acc_template = H5P_DEFAULT;
    if (io_log)
      enzo::print(log, "Default file_access_template\n");

    file_id = H5Fopen(PMin, H5F_ACC_RDONLY, file_acc_template);
    if (io_log)
      enzo::print(log, "H5Fopen with Name = {}\n", PMin);
    assert(file_id != h5_error);

    dset_id = H5Dopen(file_id, PMin);
    if (io_log)
      enzo::print(log, "H5Dopen with Name = {}\n", PMin);
    assert(dset_id != h5_error);

    mem_offset = 0;
    mem_count = ParticlesPerCPU;
    mem_stride = 1;

    if (jcpu == ncpu - 1) {
      mem_count = ParticlesPerCPU - Fakes;
    }

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
    assert(mem_dsp_id != h5_error);

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    file_dsp_id = H5Screate_simple((std::int32_t)2, dims, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
    assert(file_dsp_id != h5_error);

    slab_offset[0] = dim;  // x,y,z
    slab_stride[0] = 1;
    slab_count[0] = 1;

    slab_offset[1] = jcpu * ParticlesPerCPU;
    slab_stride[1] = 1;
    slab_count[1] = ParticlesPerCPU;

    if (jcpu == ncpu - 1) {
      slab_count[1] = ParticlesPerCPU - Fakes;
    }

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  xfer_prop_list = H5Pcreate (H5P_DATASET_XFER);
    //    if (io_log) fprintf(log, "H5Pcreate xfer_prop_list\n");
    //    assert( xfer_prop_list != h5_error );

    //  h5_status = H5Pset_dxpl_mpio(xfer_prop_list, H5FD_MPIO_COLLECTIVE);
    //    if (io_log) fprintf(log, "H5Pset_dxpl_mpio: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    xfer_prop_list = H5P_DEFAULT;
    if (io_log)
      enzo::print(log, "Default xfer_prop_list\n");

    h5_status = H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, xfer_prop_list, buff[0]);
    if (io_log)
      enzo::print(log, "H5Dread: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  h5_status = H5Pclose(xfer_prop_list);
    //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log, "H5Dclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log, "H5Fclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  h5_status = H5Pclose(file_acc_template);
    //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    /*
  if ( jcpu == ncpu - 1 )
  {
     for ( nfake = 0; nfake < Fakes; nfake++ )
     {
       buff[0][ParticlesPerCPU - Fakes + nfake] = 0.0;
     }
  }
*/

    MPI_Barrier(MPI_COMM_WORLD);

    thisnode = jcpu;
    nextnode = (thisnode + 1) % ncpu;
    prevnode = (thisnode - 1 + ncpu) % ncpu;

    stype = 30000 + thisnode;
    ltype = 30000 + nextnode;

    iblk = -((ncpu - jcpu) % ncpu);

    for (k = 0; k < 2 * ncpu; k++)  // two passes
    {
      i = (k) % 2;
      j = (k + 1) % 2;

      MPI_Barrier(MPI_COMM_WORLD);

      // Transmit left

      Count = enzo::mpi_count(ParticlesPerCPU);
      Source = nextnode;
      Tag = ltype;
      Type = MPI_DOUBLE;

      //  ier = MPI_Irecv( buff[j], ParticlesPerCPU, MPI_DOUBLE, nextnode, ltype, MPI_COMM_WORLD, req1 );
      ier = MPI_Irecv(buff[j], Count, Type, Source, Tag, MPI_COMM_WORLD, req1);
      if (io_log)
        enzo::print(log, "IRECV proc {} buffer[{}] err {}\n", thisnode, j, ier);

      Count = enzo::mpi_count(ParticlesPerCPU);
      Dest = prevnode;
      Tag = stype;
      Type = MPI_DOUBLE;

      //  ier = MPI_Isend( buff[i], ParticlesPerCPU, MPI_DOUBLE, prevnode, stype, MPI_COMM_WORLD, req2 );
      ier = MPI_Isend(buff[i], Count, Type, Dest, Tag, MPI_COMM_WORLD, req2);
      if (io_log)
        enzo::print(log, "SEND proc {} buffer[{}] err {}\n", thisnode, i, ier);

      // work on buff[i]

      if (io_log)
        enzo::print(log, "K = {}, IBLK = {}\n", k, iblk);

      if (iblk > -1 && iblk < ncpu) {
        ipc = (jcpu + k + ncpu) % ncpu;

        ipc = ipc * ParticlesPerCPU;
        jpc = ipc + ParticlesPerCPU - 1;

        if (io_log)
          enzo::print(log, "  ipc = {} to {}\n", ipc, jpc);

        for (ic = 0; ic < ParticlesPerCPU; ic++) {
          MaskAddr = ipc;
          WordAddr = MaskAddr / BitsPerInt;
          BitAddr = MaskAddr % BitsPerInt;
          TestBit = (BitMask[WordAddr] & BitArray[BitAddr]);
          if (TestBit == 0)
            XMask = 0;
          if (TestBit != 0) {
            XMask = 1;
            outbuff[ppc] = buff[i][ic];
            ppc++;
          }
          ipc++;
        }
      }

      iblk++;

      ier = MPI_Wait(req2, stat);
      ier = MPI_Wait(req1, stat);

      if (io_log)
        enzo::print(log, "WAIT proc {} err {}\n", thisnode, ier);

    }  // end loop over rings

    enzo::print(log, "L {:8.4f}  R {:8.4f}\n", GridLeft[jcpu][dim], GridRight[jcpu][dim]);

    if (io_log_d) {
      for (i = 0; i < NumberOfParticles; i++) {
        enzo::print(log, "{:8.4f}", outbuff[i]);
        if (((i + 1) % 16) == 0)
          enzo::print(log, "\n");
      }
      enzo::print(log, "\n");
    }

    Slab_Rank = 2;
    Slab_Dims[0] = 1;
    Slab_Dims[1] = NumberOfParticles;

    if (NumberOfParticles == 0) {
      Slab_Dims[1] = 1;
    }

    // Data in memory is considered 1D, stride 1, with zero offset

    mem_stride = 1;                 // contiguous elements
    mem_count = NumberOfParticles;  // number of elements in field
    mem_offset = 0;                 // zero offset in buffer

    if (NumberOfParticles == 0) {
      mem_count = 1;
    }

    // 1D memory model

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
    assert(mem_dsp_id != h5_error);

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    // Data in the file is (1+Rank)D with Npart components per grid point.
    // Offset[0] is the component Part of Npart components.  Data for each
    // Part are contiguous in the file, so stride = 1.

    slab_stride[0] = 1;    // contiguous elements
    slab_count[0] = 1;     // one component per call
    slab_offset[0] = dim;  // component Part of Npart

    slab_stride[1] = 1;                 // contiguous elements
    slab_count[1] = NumberOfParticles;  // field dimensions
    slab_offset[1] = 0;                 // complete field, no offset

    if (NumberOfParticles == 0) {
      slab_count[1] = 1;
    }

    file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
    assert(file_dsp_id != h5_error);

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    if (dim == 0) {
      file_id = H5Fcreate(PMass, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Fcreate with name = {}\n", PMass);
      assert(file_id != h5_error);

      dset_id = H5Dcreate(file_id, PMass, file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Dcreate with Name = {}\n", PMass);
      assert(dset_id != h5_error);

      attr_count = 1;

      attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
      assert(attr_dsp_id != h5_error);

      attr_id = H5Acreate(dset_id, "NumberOfParticles", enzo::hdf5_file_type<int>(), attr_dsp_id,
                          H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = NumberOfParticles\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &NumberOfParticles);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      attr_id = H5Acreate(dset_id, "TotalParticleCount", enzo::hdf5_file_type<PINT>(), attr_dsp_id,
                          H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = TotalParticleCount\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<PINT>(), &TotalParticleCount);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(attr_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      attr_count = 3;

      attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
      assert(attr_dsp_id != h5_error);

      attr_id =
          H5Acreate(dset_id, "GridLeft", enzo::hdf5_file_type<double>(), attr_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = GridLeft\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Left);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      attr_id =
          H5Acreate(dset_id, "GridRight", enzo::hdf5_file_type<double>(), attr_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = GridRight\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Right);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(attr_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

    } else {
      file_id = H5Fopen(PMass, H5F_ACC_RDWR, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Fopen with Name = {}\n", PMass);
      assert(file_id != h5_error);

      dset_id = H5Dopen(file_id, PMass);
      if (io_log)
        enzo::print(log, "H5Dopen with Name = {}\n", PMass);
      assert(dset_id != h5_error);
    }

    if (NumberOfParticles > 0) {
      h5_status = H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, outbuff);
      if (io_log)
        enzo::print(log, "H5Dwrite: {}\n", h5_status);
      assert(h5_status != h5_error);
    }

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log, "H5Dclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log, "H5Fclose: {}\n", h5_status);
    assert(h5_status != h5_error);
  }

  //  Read particle types under bit mask

  if ((mode == 3) || (mode == 4)) {
    if (io_log)
      enzo::print(log, "Read particle types under bit mask\n");

    int *ibuff[2];
    ibuff[0] = new int[dbuff_size];
    ibuff[1] = new int[dbuff_size];

    int *outibuff = NULL;
    outibuff = new int[NumberOfParticles];

    dim = 0;

    ppc = 0;  // output particle counter

    dims[0] = 1;
    dims[1] = TotalParticleCount;

    int_mem_type_id = enzo::hdf5_mem_type<int>();
    int_file_type_id = enzo::hdf5_file_type<int>();

    //  file_acc_template = H5Pcreate (H5P_FILE_ACCESS);
    //    if (io_log) fprintf(log, "H5Pcreate file_access_template\n");
    //    assert( file_acc_template != h5_error );

    //  h5_status = H5Pset_fapl_mpio(file_acc_template, MPI_COMM_WORLD, MPI_INFO_NULL);
    //    if (io_log) fprintf(log, "H5Pset_fapl_mpio: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    file_acc_template = H5P_DEFAULT;
    if (io_log)
      enzo::print(log, "Default file_access_template\n");

    file_id = H5Fopen(PTin, H5F_ACC_RDONLY, file_acc_template);
    if (io_log)
      enzo::print(log, "H5Fopen with Name = {}\n", PTin);
    assert(file_id != h5_error);

    dset_id = H5Dopen(file_id, PTin);
    if (io_log)
      enzo::print(log, "H5Dopen with Name = {}\n", PTin);
    assert(dset_id != h5_error);

    mem_offset = 0;
    mem_count = ParticlesPerCPU;
    mem_stride = 1;

    if (jcpu == ncpu - 1) {
      mem_count = ParticlesPerCPU - Fakes;
    }

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
    assert(mem_dsp_id != h5_error);

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    file_dsp_id = H5Screate_simple((std::int32_t)2, dims, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
    assert(file_dsp_id != h5_error);

    slab_offset[0] = dim;  // x,y,z
    slab_stride[0] = 1;
    slab_count[0] = 1;

    slab_offset[1] = jcpu * ParticlesPerCPU;
    slab_stride[1] = 1;
    slab_count[1] = ParticlesPerCPU;

    if (jcpu == ncpu - 1) {
      slab_count[1] = ParticlesPerCPU - Fakes;
    }

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  xfer_prop_list = H5Pcreate (H5P_DATASET_XFER);
    //    if (io_log) fprintf(log, "H5Pcreate xfer_prop_list\n");
    //    assert( xfer_prop_list != h5_error );

    //  h5_status = H5Pset_dxpl_mpio(xfer_prop_list, H5FD_MPIO_COLLECTIVE);
    //    if (io_log) fprintf(log, "H5Pset_dxpl_mpio: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    xfer_prop_list = H5P_DEFAULT;
    if (io_log)
      enzo::print(log, "Default xfer_prop_list\n");

    h5_status =
        H5Dread(dset_id, int_mem_type_id, mem_dsp_id, file_dsp_id, xfer_prop_list, ibuff[0]);
    if (io_log)
      enzo::print(log, "H5Dread: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  h5_status = H5Pclose(xfer_prop_list);
    //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log, "H5Dclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log, "H5Fclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    //  h5_status = H5Pclose(file_acc_template);
    //    if (io_log) fprintf(log, "H5Pclose: %" ISYM "\n", h5_status);
    //    assert( h5_status != h5_error );

    /*
  if ( jcpu == ncpu - 1 )
  {
     for ( nfake = 0; nfake < Fakes; nfake++ )
     {
       ibuff[0][ParticlesPerCPU - Fakes + nfake] = 0;
     }
  }
*/

    MPI_Barrier(MPI_COMM_WORLD);

    thisnode = jcpu;
    nextnode = (thisnode + 1) % ncpu;
    prevnode = (thisnode - 1 + ncpu) % ncpu;

    stype = 30000 + thisnode;
    ltype = 30000 + nextnode;

    iblk = -((ncpu - jcpu) % ncpu);

    for (k = 0; k < 2 * ncpu; k++)  // two passes
    {
      i = (k) % 2;
      j = (k + 1) % 2;

      MPI_Barrier(MPI_COMM_WORLD);

      // Transmit left

      Count = enzo::mpi_count(ParticlesPerCPU);
      Source = nextnode;
      Tag = ltype;
      Type = enzo::mpi_type<int>();

      //  ier = MPI_Irecv( ibuff[j], ParticlesPerCPU, MPI_INT, nextnode, ltype, MPI_COMM_WORLD, req1 );
      ier = MPI_Irecv(ibuff[j], Count, Type, Source, Tag, MPI_COMM_WORLD, req1);
      if (io_log)
        enzo::print(log, "IRECV proc {} buffer[{}] err {}\n", thisnode, j, ier);

      Count = enzo::mpi_count(ParticlesPerCPU);
      Dest = prevnode;
      Tag = stype;
      Type = enzo::mpi_type<int>();

      //  ier = MPI_Isend( ibuff[i], ParticlesPerCPU, MPI_INT, prevnode, stype, MPI_COMM_WORLD, req2 );
      ier = MPI_Isend(ibuff[i], Count, Type, Dest, Tag, MPI_COMM_WORLD, req2);
      if (io_log)
        enzo::print(log, "SEND proc {} buffer[{}] err {}\n", thisnode, i, ier);

      // work on ibuff[i]

      if (io_log)
        enzo::print(log, "K = {}, IBLK = {}\n", k, iblk);

      if (iblk > -1 && iblk < ncpu) {
        ipc = (jcpu + k + ncpu) % ncpu;

        ipc = ipc * ParticlesPerCPU;
        jpc = ipc + ParticlesPerCPU - 1;

        if (io_log)
          enzo::print(log, "  ipc = {} to {}\n", ipc, jpc);

        for (ic = 0; ic < ParticlesPerCPU; ic++) {
          MaskAddr = ipc;
          WordAddr = MaskAddr / BitsPerInt;
          BitAddr = MaskAddr % BitsPerInt;
          TestBit = (BitMask[WordAddr] & BitArray[BitAddr]);
          if (TestBit == 0)
            XMask = 0;
          if (TestBit != 0) {
            XMask = 1;
            outibuff[ppc] = ibuff[i][ic];
            ppc++;
          }
          ipc++;
        }
      }

      iblk++;

      ier = MPI_Wait(req2, stat);
      ier = MPI_Wait(req1, stat);

      if (io_log)
        enzo::print(log, "WAIT proc {} err {}\n", thisnode, ier);

    }  // end loop over rings

    enzo::print(log, "L {:8.4f}  R {:8.4f}\n", GridLeft[jcpu][dim], GridRight[jcpu][dim]);

    if (io_log_d) {
      for (i = 0; i < NumberOfParticles; i++) {
        enzo::print(log, "{:8d}", outibuff[i]);
        if (((i + 1) % 16) == 0)
          enzo::print(log, "\n");
      }
      enzo::print(log, "\n");
    }

    Slab_Rank = 2;
    Slab_Dims[0] = 1;
    Slab_Dims[1] = NumberOfParticles;

    if (NumberOfParticles == 0) {
      Slab_Dims[1] = 1;
    }

    /*
  component_rank_attr = 3;
  component_size_attr = NumberOfParticles;
  field_rank_attr = 1;
  field_dims_attr = NumberOfParticles;
*/

    // Data in memory is considered 1D, stride 1, with zero offset

    mem_stride = 1;                 // contiguous elements
    mem_count = NumberOfParticles;  // number of elements in field
    mem_offset = 0;                 // zero offset in buffer

    if (NumberOfParticles == 0) {
      mem_count = 1;
    }

    // 1D memory model

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)mem_dsp_id);
    assert(mem_dsp_id != h5_error);

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    // Data in the file is (1+Rank)D with Npart components per grid point.
    // Offset[0] is the component Part of Npart components.  Data for each
    // Part are contiguous in the file, so stride = 1.

    slab_stride[0] = 1;    // contiguous elements
    slab_count[0] = 1;     // one component per call
    slab_offset[0] = dim;  // component Part of Npart

    slab_stride[1] = 1;                 // contiguous elements
    slab_count[1] = NumberOfParticles;  // field dimensions
    slab_offset[1] = 0;                 // complete field, no offset

    if (NumberOfParticles == 0) {
      slab_count[1] = 1;
    }

    file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)file_dsp_id);
    assert(file_dsp_id != h5_error);

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect_hyperslab: {}\n", h5_status);
    assert(h5_status != h5_error);

    if (dim == 0) {
      file_id = H5Fcreate(PType, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Fcreate with name = {}\n", PType);
      assert(file_id != h5_error);

      dset_id = H5Dcreate(file_id, PType, int_file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Dcreate with Name = {}\n", PType);
      assert(dset_id != h5_error);

      attr_count = 1;

      attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
      assert(attr_dsp_id != h5_error);

      attr_id = H5Acreate(dset_id, "NumberOfParticles", enzo::hdf5_file_type<int>(), attr_dsp_id,
                          H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = NumberOfParticles\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &NumberOfParticles);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      attr_id = H5Acreate(dset_id, "TotalParticleCount", enzo::hdf5_file_type<PINT>(), attr_dsp_id,
                          H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = TotalParticleCount\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<PINT>(), &TotalParticleCount);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(attr_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      attr_count = 3;

      attr_dsp_id = H5Screate_simple((std::int32_t)1, &attr_count, NULL);
      if (io_log)
        enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
      assert(attr_dsp_id != h5_error);

      attr_id =
          H5Acreate(dset_id, "GridLeft", enzo::hdf5_file_type<double>(), attr_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = GridLeft\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Left);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      attr_id =
          H5Acreate(dset_id, "GridRight", enzo::hdf5_file_type<double>(), attr_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Acreate with Name = GridRight\n");
      assert(attr_id != h5_error);

      h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), Right);
      if (io_log)
        enzo::print(log, "H5Awrite: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Aclose(attr_id);
      if (io_log)
        enzo::print(log, "H5Aclose: {}\n", h5_status);
      assert(h5_status != h5_error);

      h5_status = H5Sclose(attr_dsp_id);
      if (io_log)
        enzo::print(log, "H5Sclose: {}\n", h5_status);
      assert(h5_status != h5_error);

    } else {
      file_id = H5Fopen(PType, H5F_ACC_RDWR, H5P_DEFAULT);
      if (io_log)
        enzo::print(log, "H5Fopen with Name = {}\n", PType);
      assert(file_id != h5_error);

      dset_id = H5Dopen(file_id, PType);
      if (io_log)
        enzo::print(log, "H5Dopen with Name = {}\n", PType);
      assert(dset_id != h5_error);
    }

    if (NumberOfParticles > 0) {
      h5_status =
          H5Dwrite(dset_id, int_mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, outibuff);
      if (io_log)
        enzo::print(log, "H5Dwrite: {}\n", h5_status);
      assert(h5_status != h5_error);
    }

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log, "H5Dclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != h5_error);

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log, "H5Fclose: {}\n", h5_status);
    assert(h5_status != h5_error);
  }

  fclose(log);

  MPI_Barrier(MPI_COMM_WORLD);

  if (mpi_rank == 0) {
    enzo::print(stdout, "Sort completed\n");
  }

  MPI_Finalize();
}
