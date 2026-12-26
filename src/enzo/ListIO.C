/***********************************************************************
/
/  READ/WRITE LIST OF INTS/FLOATS
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include "EnzoFormat.h"
#include "EnzoParamIO.h"

#include <cctype>
#include <cstdint>
#include <stdio.h>
#include "ErrorExceptions.h"

#ifdef FAIL
#undef FAIL
#endif
#define FAIL 0
#define SUCCESS 1

namespace {
// Advance fptr past any trailing whitespace (including newlines) without consuming the first
// character of the next token so sequential list reads stay aligned. Host-only I/O helper.
inline void consume_list_whitespace(std::FILE *fptr) {
  int ch = std::fgetc(fptr);
  while (ch != EOF && std::isspace(static_cast<unsigned char>(ch))) {
    ch = std::fgetc(fptr);
  }
  if (ch != EOF) {
    std::ungetc(ch, fptr);
  }
}

// Read N whitespace-delimited values of type ValT from fptr into vals[0..N-1] via
// enzo::fscan_values, then consume trailing whitespace. Returns SUCCESS or FAIL on short/bad
// input; host-only file I/O helper.
template <typename CountT, typename ValT>
inline int read_list_impl(std::FILE *fptr, CountT N, ValT vals[]) {
  for (CountT i = 0; i < N; i++) {
    if (enzo::fscan_values(fptr, vals[i]) != 1) {
      return FAIL;
    }
  }
  consume_list_whitespace(fptr);
  return SUCCESS;
}
}  // namespace

int ReadListOfInts(FILE *fptr, int N, int nums[]) {
  if (read_list_impl(fptr, N, nums) == FAIL) {
    enzo::print(stderr, "ReadListOfInts called with {} numbers to read.\n", N);
    throw(EnzoFatalException("Error in: " __FILE__));
  }
  return SUCCESS;
}

int ReadListOfInts(FILE *fptr, std::int64_t N, std::int64_t nums[]) {
  if (read_list_impl(fptr, N, nums) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}

void WriteListOfInts(FILE *fptr, int N, int nums[]) {
  for (int i = 0; i < N; i++)
    enzo::print(fptr, "{} ", nums[i]);
  enzo::print(fptr, "\n");
}

void WriteListOfInts(FILE *fptr, std::int64_t N, std::int64_t nums[]) {
  for (std::int64_t i = 0; i < N; i++)
    enzo::print(fptr, "{} ", nums[i]);
  enzo::print(fptr, "\n");
}

int ReadListOfFloats(FILE *fptr, int N, float floats[]) {
  if (read_list_impl(fptr, N, floats) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}

std::int64_t ReadListOfFloats(FILE *fptr, std::int64_t N, float floats[]) {
  if (read_list_impl(fptr, N, floats) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}

void WriteListOfFloats(FILE *fptr, int N, float floats[]) {
  for (int i = 0; i < N; i++)
    enzo::print(fptr, "{:.7g} ", floats[i]);
  enzo::print(fptr, "\n");
}

void WriteListOfFloats(FILE *fptr, std::int64_t N, float floats[]) {
  for (std::int64_t i = 0; i < N; i++)
    enzo::print(fptr, "{:.7g} ", floats[i]);
  enzo::print(fptr, "\n");
}

void WriteListOfFloats(FILE *fptr, int N, double floats[]) {
  for (int i = 0; i < N; i++)
    enzo::print(fptr, "{:.14g} ", floats[i]);
  enzo::print(fptr, "\n");
}

void WriteListOfFloats(FILE *fptr, std::int64_t N, double floats[]) {
  for (std::int64_t i = 0; i < N; i++)
    enzo::print(fptr, "{:.14g} ", floats[i]);
  enzo::print(fptr, "\n");
}

int ReadListOfFloats(FILE *fptr, int N, double floats[]) {
  if (read_list_impl(fptr, N, floats) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}

std::int64_t ReadListOfFloats(FILE *fptr, std::int64_t N, double floats[]) {
  if (read_list_impl(fptr, N, floats) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}

void WriteListOfFloats(FILE *fptr, int N, long double floats[]) {
  for (int i = 0; i < N; i++)
    enzo::print(fptr, "{:.21g} ", floats[i]);
  enzo::print(fptr, "\n");
}

void WriteListOfFloats(FILE *fptr, std::int64_t N, long double floats[]) {
  for (std::int64_t i = 0; i < N; i++)
    enzo::print(fptr, "{:.21g} ", floats[i]);
  enzo::print(fptr, "\n");
}

int ReadListOfFloats(FILE *fptr, int N, long double floats[]) {
  if (read_list_impl(fptr, N, floats) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}

std::int64_t ReadListOfFloats(FILE *fptr, std::int64_t N, long double floats[]) {
  if (read_list_impl(fptr, N, floats) == FAIL)
    throw(EnzoFatalException("Error in: " __FILE__));

  return SUCCESS;
}
