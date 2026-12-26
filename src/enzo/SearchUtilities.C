/***********************************************************************
/
/  BASIC SEARCHING UTILITIES
/
/  written by: John Wise
/  date:       August, 2010
/  modified:   
/
/  PURPOSE:
/
************************************************************************/
// std::lower_bound has too much overhead

#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

// Recursively binary-searches a sorted ascending array arr[low..high] (total length
// total) for the lower-bound interval index i satisfying arr[i] <= value < arr[i + 1],
// or the exact match index when arr[mid] == value. Pure read-only helper; aborts via
// ENZO_VFAIL if high < low.
int search_lower_bound(int *arr, int value, int low, int high, int total) {
  int mid, width;
  if (high < low)
    ENZO_VFAIL("high ({}) < low ({}) when searching for lower bound.", high, low);
  width = high - low;
  mid = low + width / 2;
  // First catch here if it's the last recursive call
  //  if (debug)
  //    printf("low high mid :: width value = %" ISYM " (%" ISYM ") %" ISYM " (%" ISYM ") %" ISYM " (%" ISYM ") :: %" ISYM " %" ISYM "\n",
  //	   low, arr[low], high, arr[high], mid, arr[mid], width, value);
  if (width <= 1) {
    if (mid < total - 1)
      if (value >= arr[mid] && value < arr[mid + 1])
        return mid;
    if (mid > 0)
      if (value >= arr[mid - 1] && value < arr[mid])
        return mid - 1;
  }  // ENDIF width <= 1
  if (arr[mid] > value)
    return search_lower_bound(arr, value, low, mid - 1, total);
  else if (arr[mid] < value)
    return search_lower_bound(arr, value, mid + 1, high, total);
  else
    return mid;  // found it exactly.
}

// Real-precision overload of search_lower_bound; returns the lower-bound index i in
// sorted arr[low..high] (total length total) with arr[i] <= value < arr[i + 1].
int search_lower_bound(Real *arr, Real value, int low, int high, int total) {
  int mid, width;
  if (high < low)
    ENZO_VFAIL("high ({}) < low ({}) when searching for lower bound.", high, low);
  width = high - low;
  mid = low + width / 2;
  // First catch here if it's the last recursive call
  //  if (debug)
  //    printf("low high mid :: width value = %" ISYM " (%" ISYM ") %" ISYM " (%" ISYM ") %" ISYM " (%" ISYM ") :: %" ISYM " %" ISYM "\n",
  //	   low, arr[low], high, arr[high], mid, arr[mid], width, value);
  if (width <= 1) {
    if (mid < total - 1)
      if (value >= arr[mid] && value < arr[mid + 1])
        return mid;
    if (mid > 0)
      if (value >= arr[mid - 1] && value < arr[mid])
        return mid - 1;
  }  // ENDIF width <= 1
  if (arr[mid] > value)
    return search_lower_bound(arr, value, low, mid - 1, total);
  else if (arr[mid] < value)
    return search_lower_bound(arr, value, mid + 1, high, total);
  else
    return mid;  // found it exactly.
}
