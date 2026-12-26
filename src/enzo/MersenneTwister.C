/* 
   This is an implementation of the Mersenne Twister which was written by  Michael
   Brundage. The original source code, which was copied and pasted into this file,
   can be found at http://qbrundage.com/michaelb/pubs/essays/random_number_generation,
   and a description of the Mersenne Twister random number generator can be found here:
   http://www.math.sci.hiroshima-u.ac.jp/~m-mat/MT/emt.html
   It has a claimed periodicity of 2^{19937}-1, which is pretty incredible.  The algorithm
   as-is is mainly intended for Monte Carlo realizations, and is not intended to be used for
   cryptography.  See the website for more information.

   This code was placed into the public domain by Michael Brundage, and was put into Enzo
   by Brian W. O'Shea on 11 December 2007.  It uses the system random number generator as
   an initial seed, and the user must specify a seed for the system random number generator.

*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"

#define MT_LEN 624

int mt_index;
std::uint64_t mt_buffer[MT_LEN];

void mt_init(unsigned int seed) {
  int i;

  srand(seed);

  for (i = 0; i < MT_LEN; i++)
    mt_buffer[i] = ((std::uint64_t)rand());
  mt_index = 0;
}

// Writes mt_index and all MT_LEN 64-bit entries of mt_buffer as text to fname
// for checkpointing. Aborts with ENZO_VFAIL if fname cannot be opened.
int mt_save(char *fname) {
  FILE *fptr;

  if ((fptr = fopen(fname, "w")) == NULL)
    ENZO_VFAIL("mt_save: failed to open file  {}\n", fname)

  enzo::print(fptr, "{}\n", mt_index);

  for (int i = 0; i < MT_LEN; i++)
    enzo::print(fptr, "{}\n", mt_buffer[i]);

  fclose(fptr);

  return SUCCESS;
}

// Restores mt_index and all MT_LEN 64-bit words of mt_buffer from a checkpoint
// file written by mt_save. Aborts with ENZO_VFAIL if fname cannot be opened.
int mt_read(char *fname) {
  FILE *fptr;

  if ((fptr = fopen(fname, "r")) == NULL)
    ENZO_VFAIL("mt_read: failed to open file  {}\n", fname)

  char line[MAX_LINE_LENGTH];

  if (fgets(line, MAX_LINE_LENGTH, fptr) == NULL) {
    fclose(fptr);
    ENZO_VFAIL("mt_read: unexpected EOF in {}\n", fname);
  }
  enzo::scan_values(line, mt_index);

  for (int i = 0; i < MT_LEN; i++) {
    if (fgets(line, MAX_LINE_LENGTH, fptr) == NULL) {
      fclose(fptr);
      ENZO_VFAIL("mt_read: unexpected EOF in {}\n", fname);
    }
    enzo::scan_values(line, mt_buffer[i]);
  }

  fclose(fptr);

  return SUCCESS;
}

#define MT_IA 397
#define MT_IB (MT_LEN - MT_IA)
#define UPPER_MASK 0x80000000
#define LOWER_MASK 0x7FFFFFFF
#define MATRIX_A 0x9908B0DF
#define TWIST(b, i, j) ((b)[i] & UPPER_MASK) | ((b)[j] & LOWER_MASK)
#define MAGIC(s) (((s) & 1) * MATRIX_A)

// Returns the next 64-bit pseudorandom word from mt_buffer, twisting the
// MT_LEN=624 state array in place whenever byte offset mt_index reaches its end.
// Tempering shifts are omitted per the trailing note to avoid ~25% overhead.
std::uint64_t mt_random() {
  std::uint64_t *b = mt_buffer;
  int idx = mt_index;
  std::uint64_t s;
  int i;

  if (idx == MT_LEN * sizeof(std::uint64_t)) {
    idx = 0;
    i = 0;
    for (; i < MT_IB; i++) {
      s = TWIST(b, i, i + 1);
      b[i] = b[i + MT_IA] ^ (s >> 1) ^ MAGIC(s);
    }
    for (; i < MT_LEN - 1; i++) {
      s = TWIST(b, i, i + 1);
      b[i] = b[i - MT_IB] ^ (s >> 1) ^ MAGIC(s);
    }

    s = TWIST(b, MT_LEN - 1, 0);
    b[MT_LEN - 1] = b[MT_IA - 1] ^ (s >> 1) ^ MAGIC(s);
  }
  mt_index = idx + sizeof(std::uint64_t);
  return *(std::uint64_t *)((unsigned char *)b + idx);
  /*
    Matsumoto and Nishimura additionally confound the bits returned to the caller
    but this doesn't increase the randomness, and slows down the generator by
    as much as 25%.  So I omit these operations here.
    
    r ^= (r >> 11);
    r ^= (r << 7) & 0x9D2C5680;
    r ^= (r << 15) & 0xEFC60000;
    r ^= (r >> 18);
  */
}
