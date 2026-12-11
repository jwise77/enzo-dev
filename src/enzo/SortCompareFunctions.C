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

std::int32_t compare_grid(const void *a, const void *b) {
  struct particle_data *ia = (struct particle_data *)a;
  struct particle_data *ib = (struct particle_data *)b;
  if (ia->grid - ib->grid < 0)
    return -1;
  else if (ia->grid - ib->grid > 0)
    return 1;
  return 0;
}

/***********************************************************************/

std::int32_t compare_proc(const void *a, const void *b) {
  struct particle_data *ia = (struct particle_data *)a;
  struct particle_data *ib = (struct particle_data *)b;
  if (ia->proc - ib->proc < 0)
    return -1;
  else if (ia->proc - ib->proc > 0)
    return 1;
  return 0;
}

/************************************************************************/

std::int32_t compare_star_grid(const void *a, const void *b) {
  struct star_data *ia = (struct star_data *)a;
  struct star_data *ib = (struct star_data *)b;
  if (ia->grid - ib->grid < 0)
    return -1;
  else if (ia->grid - ib->grid > 0)
    return 1;
  return 0;
}
/***********************************************************************/

std::int32_t compare_star_proc(const void *a, const void *b) {
  struct star_data *ia = (struct star_data *)a;
  struct star_data *ib = (struct star_data *)b;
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

/***********************************************************************/

std::int32_t compare_hkey(const void *a, const void *b) {
  struct hilbert_data *ia = (struct hilbert_data *)a;
  struct hilbert_data *ib = (struct hilbert_data *)b;
  if (ia->hkey - ib->hkey < 0)
    return -1;
  else if (ia->hkey - ib->hkey > 0)
    return 1;
  return 0;
}
