#ifdef USE_MPI
#include <mpi.h>
#endif
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

#include "ealInt.h"

void my_exit(int exit_status);

ealInt::ealInt(int size) {
  Size = size;
  Array = new int[size];
  Zero();
}

ealInt::ealInt(const ealInt &orig) : Size(orig.Size) {
  Array = new int[Size];
  for (int i = 0; i < Size; i++)
    Array[i] = orig.Array[i];
}

ealInt::~ealInt() {
  delete[] Array;
}

// Print all Size elements to stream (stdout if NULL) using fmt or {:6d}.
void ealInt::Print(const char *fmt, FILE *stream) {
  FILE *out = stream ? stream : stdout;
  if (fmt == NULL) {
    for (int i = 0; i < Size; i++)
      enzo::print(out, "{:6d}", Array[i]);
  } else {
    for (int i = 0; i < Size; i++)
      fprintf(out, fmt, Array[i]);
  }
}

// Print (index, value) pairs to stream (stdout if NULL) using fmt or default.
void ealInt::PrintWithIndex(const char *fmt, FILE *stream) {
  FILE *out = stream ? stream : stdout;
  if (fmt == NULL) {
    for (int i = 0; i < Size; i++)
      enzo::print(out, "{}  {:6d}", i, Array[i]);
  } else {
    for (int i = 0; i < Size; i++)
      fprintf(out, fmt, i, Array[i]);
  }
}

void ealInt::Zero() {
  for (int i = 0; i < Size; i++)
    Array[i] = 0;
}

int ealInt::Sum() {
  int result = 0;

  for (int i = 0; i < Size; i++)
    result += Array[i];

  return result;
}

int ealInt::Min() {
  int min_element = Array[0];

  for (int i = 1; i < Size; i++)
    min_element = enzo::min(min_element, Array[i]);

  return min_element;
}

int ealInt::Max() {
  int max_element = Array[0];

  for (int i = 1; i < Size; i++)
    max_element = enzo::max(max_element, Array[i]);

  return max_element;
}

// Element-wise MPI_Allreduce sum over MPI_COMM_WORLD into Array in-place.
void ealInt::ReduceSum() {
#ifdef USE_MPI
  int *RecvBuffer = new int[Size];

  int mpi_err =
      MPI_Allreduce(Array, RecvBuffer, Size, enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::ReduceSum, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (int i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

// Element-wise MPI_Allreduce minimum over MPI_COMM_WORLD into Array in-place.
void ealInt::ReduceMin() {
#ifdef USE_MPI
  int *RecvBuffer = new int[Size];
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<int>(), MPI_MIN, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::ReduceMax, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (int i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

// Element-wise MPI_Allreduce maximum over MPI_COMM_WORLD into Array in-place.
void ealInt::ReduceMax() {
#ifdef USE_MPI
  int *RecvBuffer = new int[Size];
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<int>(), MPI_MAX, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::ReduceMax, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (int i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

// Return global sum across all elements and MPI ranks without modifying *this.
int ealInt::GlobalSum() {
#ifdef USE_MPI
  ealInt temp(*this);
  temp.ReduceSum();
  return temp.Sum();
#else
  return this->Sum();
#endif
}

// Return global minimum across all elements and MPI ranks without modifying *this.
int ealInt::GlobalMin() {
#ifdef USE_MPI
  ealInt temp(*this);
  temp.ReduceMin();
  return temp.Min();
#else
  return this->Min();
#endif
}

// Return global maximum across all elements and MPI ranks without modifying *this.
int ealInt::GlobalMax() {
#ifdef USE_MPI
  ealInt temp(*this);
  temp.ReduceMax();
  return temp.Max();
#else
  return this->Max();
#endif
}

// Broadcast all Size int elements from rank FromProcessor over MPI_COMM_WORLD.
void ealInt::Bcast(int FromProcessor) {
#ifdef USE_MPI
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err = MPI_Bcast(Array, array_size, enzo::mpi_type<int>(), FromProcessor, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::Bcast, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }
#endif
}

int &ealInt::operator[](int subscript) {
  if (subscript < 0 || subscript >= Size) {
    enzo::print(stderr, "ealInt: subscript {} out of range. Size = {}.\n", subscript, Size);
    my_exit(EXIT_FAILURE);
  }

  return Array[subscript];
}

int ealInt::operator[](int subscript) const {
  if (subscript < 0 || subscript >= Size) {
    enzo::print(stderr, "ealInt: subscript {} out of range. Size = {}.\n", subscript, Size);
    my_exit(EXIT_FAILURE);
  }

  return Array[subscript];
}

// Assign from matching-size ealInt or broadcast scalar ealInt (Size == 1).
const ealInt &ealInt::operator=(const ealInt &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealInt::assignment Size {} != right.Size {}.\n", Size, right.Size);
    my_exit(EXIT_FAILURE);
  }

  if (&right != this) {
    if (right.Size != 1) {
      for (int i = 0; i < Size; i++)
        Array[i] = right.Array[i];
    } else {
      for (int i = 0; i < Size; i++)
        Array[i] = right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator=(const int &right) {
  for (int i = 0; i < Size; i++)
    Array[i] = right;

  return *this;
}

/********** Addition **********/
const ealInt &ealInt::operator+=(const ealInt &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealInt::Math Error Size {} != right.Size {}.\n", Size, right.Size);
    my_exit(EXIT_FAILURE);
  }

  if (&right != this) {
    if (right.Size != 1) {
      for (int i = 0; i < Size; i++)
        Array[i] += right.Array[i];
    } else {
      for (int i = 0; i < Size; i++)
        Array[i] += right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator+=(const int &right) {
  for (int i = 0; i < Size; i++)
    Array[i] += right;

  return *this;
}

/********** Subtraction **********/
const ealInt &ealInt::operator-=(const ealInt &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealInt::Math Error Size {} != right.Size {}.\n", Size, right.Size);
    my_exit(EXIT_FAILURE);
  }

  if (&right != this) {
    if (right.Size != 1) {
      for (int i = 0; i < Size; i++)
        Array[i] -= right.Array[i];
    } else {
      for (int i = 0; i < Size; i++)
        Array[i] -= right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator-=(const int &right) {
  for (int i = 0; i < Size; i++)
    Array[i] -= right;

  return *this;
}

/********** Multiplication **********/
const ealInt &ealInt::operator*=(const ealInt &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealInt::Math Error Size {} != right.Size {}.\n", Size, right.Size);
    my_exit(EXIT_FAILURE);
  }

  if (&right != this) {
    if (right.Size != 1) {
      for (int i = 0; i < Size; i++)
        Array[i] *= right.Array[i];
    } else {
      for (int i = 0; i < Size; i++)
        Array[i] *= right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator*=(const int &right) {
  for (int i = 0; i < Size; i++)
    Array[i] *= right;

  return *this;
}

/********** Division **********/
const ealInt &ealInt::operator/=(const ealInt &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealInt::Math Error Size {} != right.Size {}.\n", Size, right.Size);
    my_exit(EXIT_FAILURE);
  }

  if (&right != this) {
    if (right.Size != 1) {
      for (int i = 0; i < Size; i++)
        Array[i] /= right.Array[i];
    } else {
      for (int i = 0; i < Size; i++)
        Array[i] /= right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator/=(const int &right) {
  for (int i = 0; i < Size; i++)
    Array[i] /= right;

  return *this;
}

/******** Math Ops ********/
const ealInt ealInt::operator+(const ealInt &right) {
  ealInt result(*this);
  result += right;
  return result;
}

const ealInt ealInt::operator+(const int &right) {
  ealInt result(*this);
  result += right;
  return result;
}

const ealInt ealInt::operator-(const ealInt &right) {
  ealInt result(*this);
  result -= right;
  return result;
}

const ealInt ealInt::operator-(const int &right) {
  ealInt result(*this);
  result -= right;
  return result;
}

const ealInt ealInt::operator*(const ealInt &right) {
  ealInt result(*this);
  result *= right;
  return result;
}

const ealInt ealInt::operator*(const int &right) {
  ealInt result(*this);
  result *= right;
  return result;
}

const ealInt ealInt::operator/(const ealInt &right) {
  ealInt result(*this);
  result /= right;
  return result;
}

const ealInt ealInt::operator/(const int &right) {
  ealInt result(*this);
  result /= right;
  return result;
}
