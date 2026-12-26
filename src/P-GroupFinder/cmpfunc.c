#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "allvars.h"
#include "nrsrc/nrutil.h"
#include "proto.h"

/* qsort comparator ordering particle_data entries by ascending group MinID. */
int comp_func_partminid(void const *a, void const *b) {
  struct particle_data const *pa, *pb;

  pa = static_cast<struct particle_data const *>(a);
  pb = static_cast<struct particle_data const *>(b);

  if (pa->MinID < pb->MinID)
    return -1;

  if (pa->MinID > pb->MinID)
    return +1;

  return 0;
}

/* qsort comparator ordering particle_data entries lexicographically by Pos[0..2]
 * in code length units. */
int comp_func_partcoord(void const *a, void const *b) {
  struct particle_data const *pa, *pb;

  pa = static_cast<struct particle_data const *>(a);
  pb = static_cast<struct particle_data const *>(b);

  if (pa->Pos[0] < pb->Pos[0])
    return -1;

  if (pa->Pos[0] > pb->Pos[0])
    return +1;

  if (pa->Pos[1] < pb->Pos[1])
    return -1;

  if (pa->Pos[1] > pb->Pos[1])
    return +1;

  if (pa->Pos[2] < pb->Pos[2])
    return -1;

  if (pa->Pos[2] > pb->Pos[2])
    return +1;

  return 0;
}

/* qsort comparator ordering id_data entries by ascending particle ID. */
int comp_func(void const *a, void const *b) {
  struct id_data const *pa, *pb;
  pa = static_cast<struct id_data const *>(a);
  pb = static_cast<struct id_data const *>(b);

  if (pa->ID < pb->ID)
    return -1;

  if (pa->ID > pb->ID)
    return +1;

  return 0;
}

/* qsort comparator ordering idmin_data entries by ascending group minID. */
int comp_func2(void const *a, void const *b) {
  struct idmin_data const *pa, *pb;
  pa = static_cast<struct idmin_data const *>(a);
  pb = static_cast<struct idmin_data const *>(b);

  if (pa->minID < pb->minID)
    return -1;

  if (pa->minID > pb->minID)
    return +1;

  return 0;
}

/* qsort comparator ordering gr_data groups by ascending Len, breaking ties by Tag. */
int comp_func_gr(void const *a, void const *b) {
  struct gr_data const *pa, *pb;
  pa = static_cast<struct gr_data const *>(a);
  pb = static_cast<struct gr_data const *>(b);

  if (pa->Len < pb->Len)
    return -1;

  if (pa->Len > pb->Len)
    return +1;

  if (pa->Tag < pb->Tag)
    return -1;

  if (pa->Tag > pb->Tag)
    return +1;

  return 0;
}
