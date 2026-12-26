/***********************************************************************
/
/  FUNCTIONS FOR QUICKSORT CALLS
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   
/
/  PURPOSE: 
/
************************************************************************/

#include <stdlib.h>
#include "macros_and_parameters.h"
#include "typedefs.h"

// qsort comparator ordering particle_data entries by ascending owning grid index.
std::int32_t compare_grid(const void *a, const void *b) {
  struct particle_data *ia = (struct particle_data *)a;
  struct particle_data *ib = (struct particle_data *)b;
  if (ia->grid - ib->grid < 0)
    return -1;
  else if (ia->grid - ib->grid > 0)
    return 1;
  return 0;
}

// qsort comparator ordering particle_data entries by ascending owning MPI rank.
std::int32_t compare_proc(const void *a, const void *b) {
  struct particle_data *ia = (struct particle_data *)a;
  struct particle_data *ib = (struct particle_data *)b;
  if (ia->proc - ib->proc < 0)
    return -1;
  else if (ia->proc - ib->proc > 0)
    return 1;
  return 0;
}

/***********************************************************************/

std::int32_t compare_flt(const void *a, const void *b) {
  if (*(Real *)a - *(Real *)b < 0)
    return -1;
  else if (*(Real *)a - *(Real *)b > 0)
    return 1;
  return 0;
}

// qsort comparator ordering hilbert_data lexicographically by (hkey_u64, hkey,
// grid_num) for deterministic space-filling-curve grid load balancing.
std::int32_t compare_hkey(const void *a, const void *b) {
  const struct hilbert_data *ia = static_cast<const struct hilbert_data *>(a);
  const struct hilbert_data *ib = static_cast<const struct hilbert_data *>(b);
  if (ia->hkey_u64 < ib->hkey_u64)
    return -1;
  if (ia->hkey_u64 > ib->hkey_u64)
    return 1;
  if (ia->hkey < ib->hkey)
    return -1;
  if (ia->hkey > ib->hkey)
    return 1;
  return (ia->grid_num < ib->grid_num) ? -1 : ((ia->grid_num > ib->grid_num) ? 1 : 0);
}
