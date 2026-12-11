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

void my_exit(Eint exit_status);

ealInt::ealInt(Eint size) {
  Size = size;
  Array = new Eint[size];
  Zero();
}

ealInt::ealInt(const ealInt &orig) : Size(orig.Size) {
  Array = new Eint[Size];
  for (Eint i = 0; i < Size; i++)
    Array[i] = orig.Array[i];
}

ealInt::~ealInt() {
  delete[] Array;
}

void ealInt::Print(const char *fmt, FILE *stream) {
  FILE *out = stream ? stream : stdout;
  if (fmt == NULL) {
    for (Eint i = 0; i < Size; i++)
      enzo::print(out, "{:6d}", Array[i]);
  } else {
    for (Eint i = 0; i < Size; i++)
      fprintf(out, fmt, Array[i]);
  }
}

void ealInt::PrintWithIndex(const char *fmt, FILE *stream) {
  FILE *out = stream ? stream : stdout;
  if (fmt == NULL) {
    for (Eint i = 0; i < Size; i++)
      enzo::print(out, "{}  {:6d}", i, Array[i]);
  } else {
    for (Eint i = 0; i < Size; i++)
      fprintf(out, fmt, i, Array[i]);
  }
}

void ealInt::Zero() {
  for (Eint i = 0; i < Size; i++)
    Array[i] = 0;
}

Eint ealInt::Sum() {
  Eint result = 0;

  for (Eint i = 0; i < Size; i++)
    result += Array[i];

  return result;
}

Eint ealInt::Min() {
  Eint min_element = Array[0];

  for (Eint i = 1; i < Size; i++)
    min_element = enzo::min(min_element, Array[i]);

  return min_element;
}

Eint ealInt::Max() {
  Eint max_element = Array[0];

  for (Eint i = 1; i < Size; i++)
    max_element = enzo::max(max_element, Array[i]);

  return max_element;
}

void ealInt::ReduceSum() {
#ifdef USE_MPI
  Eint *RecvBuffer = new Eint[Size];

  Eint mpi_err =
      MPI_Allreduce(Array, RecvBuffer, Size, enzo::mpi_type<Eint>(), MPI_SUM, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::ReduceSum, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (Eint i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

void ealInt::ReduceMin() {
#ifdef USE_MPI
  Eint *RecvBuffer = new Eint[Size];
  std::int32_t array_size = (std::int32_t)Size;
  Eint mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<Eint>(), MPI_MIN, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::ReduceMax, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (Eint i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

void ealInt::ReduceMax() {
#ifdef USE_MPI
  Eint *RecvBuffer = new Eint[Size];
  std::int32_t array_size = (std::int32_t)Size;
  Eint mpi_err =
      MPI_Allreduce(Array, RecvBuffer, array_size, enzo::mpi_type<Eint>(), MPI_MAX, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::ReduceMax, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }

  for (Eint i = 0; i < Size; i++)
    Array[i] = RecvBuffer[i];

  delete[] RecvBuffer;
#endif
}

Eint ealInt::GlobalSum() {
#ifdef USE_MPI
  ealInt temp(*this);
  temp.ReduceSum();
  return temp.Sum();
#else
  return this->Sum();
#endif
}

Eint ealInt::GlobalMin() {
#ifdef USE_MPI
  ealInt temp(*this);
  temp.ReduceMin();
  return temp.Min();
#else
  return this->Min();
#endif
}

Eint ealInt::GlobalMax() {
#ifdef USE_MPI
  ealInt temp(*this);
  temp.ReduceMax();
  return temp.Max();
#else
  return this->Max();
#endif
}

void ealInt::Bcast(Eint FromProcessor) {
#ifdef USE_MPI
  std::int32_t array_size = (std::int32_t)Size;
  Eint mpi_err =
      MPI_Bcast(Array, array_size, enzo::mpi_type<Eint>(), FromProcessor, MPI_COMM_WORLD);

  if (mpi_err != MPI_SUCCESS) {
    enzo::print(stderr, "ealInt::Bcast, mpi_err = {}, exiting.\n", mpi_err);
    my_exit(EXIT_FAILURE);
  }
#endif
}

Eint &ealInt::operator[](Eint subscript) {
  if (subscript < 0 || subscript >= Size) {
    enzo::print(stderr, "ealInt: subscript {} out of range. Size = {}.\n", subscript, Size);
    my_exit(EXIT_FAILURE);
  }

  return Array[subscript];
}

Eint ealInt::operator[](Eint subscript) const {
  if (subscript < 0 || subscript >= Size) {
    enzo::print(stderr, "ealInt: subscript {} out of range. Size = {}.\n", subscript, Size);
    my_exit(EXIT_FAILURE);
  }

  return Array[subscript];
}

const ealInt &ealInt::operator=(const ealInt &right) {
  if (Size != right.Size && right.Size != 1) {
    enzo::print(stderr, "ealInt::assignment Size {} != right.Size {}.\n", Size, right.Size);
    my_exit(EXIT_FAILURE);
  }

  if (&right != this) {
    if (right.Size != 1) {
      for (Eint i = 0; i < Size; i++)
        Array[i] = right.Array[i];
    } else {
      for (Eint i = 0; i < Size; i++)
        Array[i] = right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator=(const Eint &right) {
  for (Eint i = 0; i < Size; i++)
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
      for (Eint i = 0; i < Size; i++)
        Array[i] += right.Array[i];
    } else {
      for (Eint i = 0; i < Size; i++)
        Array[i] += right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator+=(const Eint &right) {
  for (Eint i = 0; i < Size; i++)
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
      for (Eint i = 0; i < Size; i++)
        Array[i] -= right.Array[i];
    } else {
      for (Eint i = 0; i < Size; i++)
        Array[i] -= right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator-=(const Eint &right) {
  for (Eint i = 0; i < Size; i++)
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
      for (Eint i = 0; i < Size; i++)
        Array[i] *= right.Array[i];
    } else {
      for (Eint i = 0; i < Size; i++)
        Array[i] *= right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator*=(const Eint &right) {
  for (Eint i = 0; i < Size; i++)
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
      for (Eint i = 0; i < Size; i++)
        Array[i] /= right.Array[i];
    } else {
      for (Eint i = 0; i < Size; i++)
        Array[i] /= right.Array[0];
    }
  }

  return *this;
}

const ealInt &ealInt::operator/=(const Eint &right) {
  for (Eint i = 0; i < Size; i++)
    Array[i] /= right;

  return *this;
}

/******** Math Ops ********/
const ealInt ealInt::operator+(const ealInt &right) {
  ealInt result(*this);
  result += right;
  return result;
}

const ealInt ealInt::operator+(const Eint &right) {
  ealInt result(*this);
  result += right;
  return result;
}

const ealInt ealInt::operator-(const ealInt &right) {
  ealInt result(*this);
  result -= right;
  return result;
}

const ealInt ealInt::operator-(const Eint &right) {
  ealInt result(*this);
  result -= right;
  return result;
}

const ealInt ealInt::operator*(const ealInt &right) {
  ealInt result(*this);
  result *= right;
  return result;
}

const ealInt ealInt::operator*(const Eint &right) {
  ealInt result(*this);
  result *= right;
  return result;
}

const ealInt ealInt::operator/(const ealInt &right) {
  ealInt result(*this);
  result /= right;
  return result;
}

const ealInt ealInt::operator/(const Eint &right) {
  ealInt result(*this);
  result /= right;
  return result;
}
