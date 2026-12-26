//----------------------------------------------------------------------
//
// File: sort.C
//
// Description: Randomized quicksort routines for `reg_struct *` arrays
//   used by lcaperf/jbPerf utilities. See jb.h for `reg_struct`.
//
//----------------------------------------------------------------------
//
// Copyright 2005 James Bordner
// Copyright 2005 Laboratory for Computational Astrophysics
// Copyright 2005 Regents of the University of California
//
//----------------------------------------------------------------------

#include "jb.h"

//------------------------------------------------------------------------
// Purpose: Hoare-style partition of `y[f..l]` around a randomly chosen
//   pivot using the `reg_struct::x` coordinate key.
// Inputs: `y` vector of `reg_struct *` pointers; inclusive bounds `f`, `l`.
// Outputs: Returns final pivot index `down` with `y[f..down]` <= pivot->x
//   and `y[down+1..l]` > pivot->x (elements reordered in place).
//------------------------------------------------------------------------
int partition_x(vector<struct reg_struct *> &y, int f, int l) {
  int up, down;
  int ipiv = int(double(rand()) / double(RAND_MAX) * (l - f - 1) + f);
  struct reg_struct *piv = y[ipiv];
  swap(y[ipiv], y[f]);
  up = f;
  down = l;
  do {
    while (y[up]->x <= piv->x && up < l) {
      up++;
    }
    while (y[down]->x > piv->x && down > f) {
      down--;
    }
    if (up < down)
      swap(y[up], y[down]);
  } while (down > up);
  y[f] = y[down];
  y[down] = piv;
  return down;
}

//------------------------------------------------------------------------
// Purpose: Recursively quicksort `x[first..last]` in ascending order of
//   `reg_struct::x` using `partition_x`.
// Inputs: `x` pointer vector; inclusive slice bounds `first` and `last`.
//------------------------------------------------------------------------
void jb_sort_x(vector<struct reg_struct *> &x, int first, int last) {
  int pivIndex = 0;
  if (first < last) {
    pivIndex = partition_x(x, first, last);
    jb_sort_x(x, first, (pivIndex - 1));
    jb_sort_x(x, (pivIndex + 1), last);
  }
}

//------------------------------------------------------------------------
// Purpose: Hoare-style partition of `y[f..l]` around a randomly chosen
//   pivot using the `reg_struct::sorted` string key.
// Inputs: `y` vector of `reg_struct *` pointers; inclusive bounds `f`, `l`.
// Outputs: Returns final pivot index `down` partitioning `y[f..l]` in
//   place by lexicographical `sorted` key order.
//------------------------------------------------------------------------
int partition_sorted(vector<struct reg_struct *> &y, int f, int l) {
  int up, down;
  int ipiv = int(double(rand()) / double(RAND_MAX) * (l - f - 1) + f);
  struct reg_struct *piv = y[ipiv];
  swap(y[ipiv], y[f]);
  up = f;
  down = l;
  do {
    while (y[up]->sorted <= piv->sorted && up < l) {
      up++;
    }
    while (y[down]->sorted > piv->sorted && down > f) {
      down--;
    }
    if (up < down)
      swap(y[up], y[down]);
  } while (down > up);
  y[f] = y[down];
  y[down] = piv;
  return down;
}

//------------------------------------------------------------------------
// Purpose: Recursively quicksort `x[first..last]` in ascending
//   lexicographical order of `reg_struct::sorted` using `partition_sorted`.
// Inputs: `x` pointer vector; inclusive slice bounds `first` and `last`.
//------------------------------------------------------------------------
void jb_sort_sorted(vector<struct reg_struct *> &x, int first, int last) {
  int pivIndex = 0;
  if (first < last) {
    pivIndex = partition_sorted(x, first, last);
    jb_sort_sorted(x, first, (pivIndex - 1));
    jb_sort_sorted(x, (pivIndex + 1), last);
  }
}
