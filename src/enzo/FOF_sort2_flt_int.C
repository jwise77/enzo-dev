#include <stdlib.h>
#include <stdio.h>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#define NRANSI
#include "FOF_nrutil.h"
#define SWAP(a, b) \
  temp = (a);      \
  (a) = (b);       \
  (b) = temp;
#define SWAP2(a, b) \
  temp2 = (a);      \
  (a) = (b);        \
  (b) = temp2;
#define M 7
#define NSTACK 50

/*
 * Iterative in-place Quicksort with insertion-sort cutoff (`M = 7`) sorting 1-based
 * `Real` keys `arr[1..n]` in ascending order while permuting companion 1-based `int`
 * payload `brr[1..n]` in lockstep. Uses an explicit `istack[1..NSTACK]` buffer
 * (`NSTACK = 50`); serial CPU routine (aborts via `nrerror` on stack overflow).
 */
void sort2_flt_int(unsigned long n, Real arr[], int brr[]) {
  unsigned long i, ir = n, j, k, l = 1;
  int *istack, jstack = 0;
  Real a, temp;
  int b, temp2;

  istack = ivector(1, NSTACK);
  for (;;) {
    // Insertion sort subarrays smaller than M, then pop next pending interval.
    if (ir - l < M) {
      for (j = l + 1; j <= ir; j++) {
        a = arr[j];
        b = brr[j];
        for (i = j - 1; i >= l; i--) {
          if (arr[i] <= a)
            break;
          arr[i + 1] = arr[i];
          brr[i + 1] = brr[i];
        }
        arr[i + 1] = a;
        brr[i + 1] = b;
      }
      if (!jstack) {
        free_ivector(istack, 1, NSTACK);
        return;
      }
      ir = istack[jstack];
      l = istack[jstack - 1];
      jstack -= 2;
    } else {
      // Select median-of-three pivot and enforce arr[l] <= arr[l + 1] <= arr[ir].
      k = (l + ir) >> 1;
      SWAP(arr[k], arr[l + 1])
      SWAP2(brr[k], brr[l + 1])
      if (arr[l] > arr[ir]) {
        SWAP(arr[l], arr[ir])
        SWAP2(brr[l], brr[ir])
      }
      if (arr[l + 1] > arr[ir]) {
        SWAP(arr[l + 1], arr[ir])
        SWAP2(brr[l + 1], brr[ir])
      }
      if (arr[l] > arr[l + 1]) {
        SWAP(arr[l], arr[l + 1])
        SWAP2(brr[l], brr[l + 1])
      }
      i = l + 1;
      j = ir;
      a = arr[l + 1];
      b = brr[l + 1];
      // Partition around pivot a and push larger sub-interval onto istack first.
      for (;;) {
        do
          i++;
        while (arr[i] < a);
        do
          j--;
        while (arr[j] > a);
        if (j < i)
          break;
        SWAP(arr[i], arr[j])
        SWAP2(brr[i], brr[j])
      }
      arr[l + 1] = arr[j];
      arr[j] = a;
      brr[l + 1] = brr[j];
      brr[j] = b;
      jstack += 2;
      if (jstack > NSTACK)
        nrerror("NSTACK too small in sort2.");
      if (ir - i + 1 >= j - l) {
        istack[jstack] = ir;
        istack[jstack - 1] = i;
        ir = j - 1;
      } else {
        istack[jstack] = j - 1;
        istack[jstack - 1] = l;
        l = i;
      }
    }
  }
}
#undef M
#undef NSTACK
#undef SWAP
#undef SWAP2
#undef NRANSI
