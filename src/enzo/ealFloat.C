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
#include "ealFloat.h"

void my_exit(int exit_status);

// Construct a Real array of length size initialized to zero ("none"), uniform
// linear spacing ("linear"), or log10 spacing ("log") over [start, end].
ealFloat::ealFloat(int size, Real start, Real end, const char *axis_type) {
  Size = size;
  Array = new Real[size];
  if (!strcmp(axis_type, "none")) {
    Zero();
  } else if (!strcmp(axis_type, "linear")) {
    Linear(start, end);
  } else if (!strcmp(axis_type, "log")) {
    Log(start, end);
  } else {
    enzo::print(stderr, "ealFloat::ealFloat, invalid axis type.\n");
    enzo::print(stderr, "Given {}, valid arguments are \"log\" or \"linear\".\n", axis_type);
    my_exit(EXIT_FAILURE);
  }
}

ealFloat::ealFloat(const ealFloat &orig) : Size(orig.Size) {
  Array = new Real[Size];
  for (int i = 0; i < Size; i++)
    Array[i] = orig.Array[i];
}

ealFloat::~ealFloat() {
  delete[] Array;
}

// Print all Size elements to stream (stdout if NULL) using fmt or {:6.3f}.
void ealFloat::Print(const char *fmt, FILE *stream) {
  FILE *out = stream ? stream : stdout;
  if (fmt == NULL) {
    for (int i = 0; i < Size; i++)
      enzo::print(out, "{:6.3f}", Array[i]);
  } else {
    for (int i = 0; i < Size; i++)
      fprintf(out, fmt, Array[i]);
  }
}

// Print (index, value) pairs to stream (stdout if NULL) using fmt or default.
void ealFloat::PrintWithIndex(const char *fmt, FILE *stream) {
  FILE *out = stream ? stream : stdout;
  if (fmt == NULL) {
    for (int i = 0; i < Size; i++)
      enzo::print(out, "{}  {:6.3f}", i, Array[i]);
  } else {
    for (int i = 0; i < Size; i++)
      fprintf(out, fmt, i, Array[i]);
  }
}

void ealFloat::Zero() {
  for (int i = 0; i < Size; i++)
    Array[i] = 0.0;
}

// Fill Array with Size logarithmically spaced samples in [start, end] (Size >= 2).
void ealFloat::Log(Real start, Real end) {
  int i;
  Real step = 1. / ((Real)(Size - 1)) * log10(end / start);

  Array[0] = start;
  Array[Size - 1] = end;

  for (i = 1; i < (Size - 1); i++)
    Array[i] = Array[i - 1] * enzo::pow(10., step);
}

// Fill Array with Size linearly spaced samples in [start, end] (Size >= 2).
void ealFloat::Linear(Real start, Real end) {
  int i;
  Real step = (end - start) / ((Real)(Size - 1));

  Array[0] = start;
  Array[Size - 1] = end;

  for (i = 1; i < (Size - 1); i++)
    Array[i] = i * step + Array[0];
}

Real ealFloat::Sum() {
  Real result = 0;

  for (int i = 0; i < Size; i++)
    result += Array[i];

  return result;
}

Real ealFloat::Min() {
  Real min_element = Array[0];

  for (int i = 1; i < Size; i++)
    min_element = enzo::min(min_element, Array[i]);

  return min_element;
}

Real ealFloat::Max() {
  Real max_element = Array[0];

  for (int i = 1; i < Size; i++)
    max_element = enzo::max(max_element, Array[i]);

  return max_element;
}

// Element-wise MPI_Allreduce sum over MPI_COMM_WORLD into Array in-place.
void ealFloat::ReduceSum() {
#ifdef USE_MPI
  Real *RecvBuffer = new Real[Size];
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<Real>(), MPI_SUM, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealFloat::ReduceSum, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (int i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

// Element-wise MPI_Allreduce minimum over MPI_COMM_WORLD into Array in-place.
void ealFloat::ReduceMin() {
#ifdef USE_MPI
  Real *RecvBuffer = new Real[Size];
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<Real>(), MPI_MIN, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealFloat::ReduceMax, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (int i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

// Element-wise MPI_Allreduce maximum over MPI_COMM_WORLD into Array in-place.
void ealFloat::ReduceMax() {
#ifdef USE_MPI
  Real *RecvBuffer = new Real[Size];
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<Real>(), MPI_MAX, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealFloat::ReduceMax, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (int i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

// Return global sum across all elements and MPI ranks without modifying *this.
Real ealFloat::GlobalSum() {
#ifdef USE_MPI
  ealFloat temp(*this);
  temp.ReduceSum();
  return temp.Sum();
#else
  return this->Sum();
#endif
}

// Return global minimum across all elements and MPI ranks without modifying *this.
Real ealFloat::GlobalMin() {
#ifdef USE_MPI
  ealFloat temp(*this);
  temp.ReduceMin();
  return temp.Min();
#else
  return this->Min();
#endif
}

// Return global maximum across all elements and MPI ranks without modifying *this.
Real ealFloat::GlobalMax() {
#ifdef USE_MPI
  ealFloat temp(*this);
  temp.ReduceMax();
  return temp.Max();
#else
  return this->Max();
#endif
}

// Broadcast all Size Real elements from rank FromProcessor over MPI_COMM_WORLD.
void ealFloat::Bcast(int FromProcessor) {
#ifdef USE_MPI
  std::int32_t array_size = (std::int32_t)Size;
  int mpi_err = MPI_Bcast(Array, array_size, enzo::mpi_type<Real>(), FromProcessor, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealFloat::Bcast, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }
#endif
}

Real &ealFloat::operator[](int subscript) {
  if (subscript < 0 || subscript >= Size) {
    enzo::print(stderr, "ealFloat: subscript {} out of range.\n", subscript);
    my_exit(EXIT_FAILURE);
  }

  return Array[subscript];
}

Real ealFloat::operator[](int subscript) const {
  if (subscript < 0 || subscript >= Size) {
    enzo::print(stderr, "ealFloat: subscript {} out of range.\n", subscript);
    my_exit(EXIT_FAILURE);
  }

  return Array[subscript];
}

// Assign from matching-size ealFloat or broadcast scalar ealFloat (Size == 1).
const ealFloat &ealFloat::operator=(const ealFloat &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealFloat::assignment Size {} != right.Size {}.\n", Size, right.Size);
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

const ealFloat &ealFloat::operator=(const Real &right) {
  for (int i = 0; i < Size; i++)
    Array[i] = right;

  return *this;
}

/********** Addition **********/
const ealFloat &ealFloat::operator+=(const ealFloat &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealFloat::Math Error Size {} != right.Size {}.\n", Size, right.Size);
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

const ealFloat &ealFloat::operator+=(const Real &right) {
  for (int i = 0; i < Size; i++)
    Array[i] += right;

  return *this;
}

/********** Subtraction **********/
const ealFloat &ealFloat::operator-=(const ealFloat &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealFloat::Math Error Size {} != right.Size {}.\n", Size, right.Size);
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

const ealFloat &ealFloat::operator-=(const Real &right) {
  for (int i = 0; i < Size; i++)
    Array[i] -= right;

  return *this;
}

/********** Multiplication **********/
const ealFloat &ealFloat::operator*=(const ealFloat &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealFloat::Math Error Size {} != right.Size {}.\n", Size, right.Size);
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

const ealFloat &ealFloat::operator*=(const Real &right) {
  for (int i = 0; i < Size; i++)
    Array[i] *= right;

  return *this;
}

/********** Division **********/
const ealFloat &ealFloat::operator/=(const ealFloat &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealFloat::Math Error Size {} != right.Size {}.\n", Size, right.Size);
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

const ealFloat &ealFloat::operator/=(const Real &right) {
  for (int i = 0; i < Size; i++)
    Array[i] /= right;

  return *this;
}

/******** Math Ops ********/
const ealFloat ealFloat::operator+(const ealFloat &right) {
  ealFloat result(*this);
  result += right;
  return result;
}

const ealFloat ealFloat::operator+(const Real &right) {
  ealFloat result(*this);
  result += right;
  return result;
}

const ealFloat ealFloat::operator-(const ealFloat &right) {
  ealFloat result(*this);
  result -= right;
  return result;
}

const ealFloat ealFloat::operator-(const Real &right) {
  ealFloat result(*this);
  result -= right;
  return result;
}

const ealFloat ealFloat::operator*(const ealFloat &right) {
  ealFloat result(*this);
  result *= right;
  return result;
}

const ealFloat ealFloat::operator*(const Real &right) {
  ealFloat result(*this);
  result *= right;
  return result;
}

const ealFloat ealFloat::operator/(const ealFloat &right) {
  ealFloat result(*this);
  result /= right;
  return result;
}

const ealFloat ealFloat::operator/(const Real &right) {
  ealFloat result(*this);
  result /= right;
  return result;
}
