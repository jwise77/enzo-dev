/* CAUTION: This is the ANSI C (only) version of the Numerical Recipes
   utility file nrutil.c.  Do not confuse this file with the same-named
   file nrutil.c that is supplied in the same subdirectory or archive
   as the header file nrutil.h.  *That* file contains both ANSI and
   traditional K&R versions, along with #ifdef macros to select the
   correct version.  *This* file contains only ANSI C.               */

#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#define NR_END 1
#define FREE_ARG char *

void nrerror(const char error_text[])
/* Numerical Recipes standard error handler */
{
  enzo::print(stderr, "Numerical Recipes run-time error...\n");
  enzo::print(stderr, "{}\n", error_text);
  enzo::print(stderr, "...now exiting to system...\n");
  exit(1);
}

// Allocates a Real vector with NR subscript range v[nl..nh] shifted by NR_END;
// caller must release with free_vector(v, nl, nh).
Real *vector(long nl, long nh) {
  Real *v;

  v = (Real *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(Real)));
  if (!v)
    nrerror("allocation failure in vector()");
  return v - nl + NR_END;
}

// Allocates an int vector with NR subscript range v[nl..nh] shifted by NR_END;
// caller must release with free_ivector(v, nl, nh).
int *ivector(long nl, long nh) {
  int *v;

  v = (int *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(int)));
  if (!v)
    nrerror("allocation failure in ivector()");
  return v - nl + NR_END;
}

// Allocates an unsigned char vector with subscript range v[nl..nh] shifted by NR_END;
// caller must release with free_cvector(v, nl, nh).
unsigned char *cvector(long nl, long nh) {
  unsigned char *v;

  v = (unsigned char *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(unsigned char)));
  if (!v)
    nrerror("allocation failure in cvector()");
  return v - nl + NR_END;
}

// Allocates an unsigned long vector with subscript range v[nl..nh] shifted by NR_END;
// caller must release with free_lvector(v, nl, nh).
unsigned long *lvector(long nl, long nh) {
  unsigned long *v;

  v = (unsigned long *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(long)));
  if (!v)
    nrerror("allocation failure in lvector()");
  return v - nl + NR_END;
}

// Allocates a double vector with NR subscript range v[nl..nh] shifted by NR_END;
// caller must release with free_dvector(v, nl, nh).
double *dvector(long nl, long nh) {
  double *v;

  v = (double *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(double)));
  if (!v)
    nrerror("allocation failure in dvector()");
  return v - nl + NR_END;
}

// Allocates a contiguous Real matrix with NR subscript range m[nrl..nrh][ncl..nch]
// using NR_END pointer offsets; caller must release with free_matrix().
Real **matrix(long nrl, long nrh, long ncl, long nch) {
  long i, nrow = nrh - nrl + 1, ncol = nch - ncl + 1;
  Real **m;

  /* allocate pointers to rows */
  m = (Real **)malloc((size_t)((nrow + NR_END) * sizeof(Real *)));
  if (!m)
    nrerror("allocation failure 1 in matrix()");
  m += NR_END;
  m -= nrl;

  /* allocate rows and set pointers to them */
  m[nrl] = (Real *)malloc((size_t)((nrow * ncol + NR_END) * sizeof(Real)));
  if (!m[nrl])
    nrerror("allocation failure 2 in matrix()");
  m[nrl] += NR_END;
  m[nrl] -= ncl;

  for (i = nrl + 1; i <= nrh; i++)
    m[i] = m[i - 1] + ncol;

  /* return pointer to array of pointers to rows */
  return m;
}

// Allocates a contiguous double matrix with NR subscript range m[nrl..nrh][ncl..nch]
// using NR_END pointer offsets; caller must release with free_dmatrix().
double **dmatrix(long nrl, long nrh, long ncl, long nch) {
  long i, nrow = nrh - nrl + 1, ncol = nch - ncl + 1;
  double **m;

  /* allocate pointers to rows */
  m = (double **)malloc((size_t)((nrow + NR_END) * sizeof(double *)));
  if (!m)
    nrerror("allocation failure 1 in matrix()");
  m += NR_END;
  m -= nrl;

  /* allocate rows and set pointers to them */
  m[nrl] = (double *)malloc((size_t)((nrow * ncol + NR_END) * sizeof(double)));
  if (!m[nrl])
    nrerror("allocation failure 2 in matrix()");
  m[nrl] += NR_END;
  m[nrl] -= ncl;

  for (i = nrl + 1; i <= nrh; i++)
    m[i] = m[i - 1] + ncol;

  /* return pointer to array of pointers to rows */
  return m;
}

// Allocates a contiguous int matrix with NR subscript range m[nrl..nrh][ncl..nch]
// using NR_END pointer offsets; caller must release with free_imatrix().
int **imatrix(long nrl, long nrh, long ncl, long nch) {
  long i, nrow = nrh - nrl + 1, ncol = nch - ncl + 1;
  int **m;

  /* allocate pointers to rows */
  m = (int **)malloc((size_t)((nrow + NR_END) * sizeof(int *)));
  if (!m)
    nrerror("allocation failure 1 in matrix()");
  m += NR_END;
  m -= nrl;

  /* allocate rows and set pointers to them */
  m[nrl] = (int *)malloc((size_t)((nrow * ncol + NR_END) * sizeof(int)));
  if (!m[nrl])
    nrerror("allocation failure 2 in matrix()");
  m[nrl] += NR_END;
  m[nrl] -= ncl;

  for (i = nrl + 1; i <= nrh; i++)
    m[i] = m[i - 1] + ncol;

  /* return pointer to array of pointers to rows */
  return m;
}

// Builds a row-pointer view m[newrl..][newcl..] aliasing subblock
// a[oldrl..oldrh][oldcl..oldch] without copying data; release with free_submatrix().
Real **submatrix(Real **a, long oldrl, long oldrh, long oldcl, long oldch, long newrl, long newcl) {
  long i, j, nrow = oldrh - oldrl + 1, ncol = oldcl - newcl;
  Real **m;

  /* allocate array of pointers to rows */
  m = (Real **)malloc((size_t)((nrow + NR_END) * sizeof(Real *)));
  if (!m)
    nrerror("allocation failure in submatrix()");
  m += NR_END;
  m -= newrl;

  /* set pointers to rows */
  for (i = oldrl, j = newrl; i <= oldrh; i++, j++)
    m[j] = a[i] + ncol;

  /* return pointer to array of pointers to rows */
  return m;
}

// Wraps a flat row-major C array &a[0][0] as a Numerical Recipes 2D pointer table
// m[nrl..nrh][ncl..nch]; release the row pointer array via free_convert_matrix().
Real **convert_matrix(Real *a, long nrl, long nrh, long ncl, long nch) {
  long i, j, nrow = nrh - nrl + 1, ncol = nch - ncl + 1;
  Real **m;

  /* allocate pointers to rows */
  m = (Real **)malloc((size_t)((nrow + NR_END) * sizeof(Real *)));
  if (!m)
    nrerror("allocation failure in convert_matrix()");
  m += NR_END;
  m -= nrl;

  /* set pointers to rows */
  m[nrl] = a - ncl;
  for (i = 1, j = nrl + 1; i < nrow; i++, j++)
    m[j] = m[j - 1] + ncol;
  /* return pointer to array of pointers to rows */
  return m;
}

// Allocates a contiguous 3D Real tensor with arbitrary NR subscript bounds
// t[nrl..nrh][ncl..nch][ndl..ndh] adjusted by NR_END offsets; release with
// free_f3tensor().
Real ***f3tensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh) {
  long i, j, nrow = nrh - nrl + 1, ncol = nch - ncl + 1, ndep = ndh - ndl + 1;
  Real ***t;

  /* allocate pointers to pointers to rows */
  t = (Real ***)malloc((size_t)((nrow + NR_END) * sizeof(Real **)));
  if (!t)
    nrerror("allocation failure 1 in f3tensor()");
  t += NR_END;
  t -= nrl;

  /* allocate pointers to rows and set pointers to them */
  t[nrl] = (Real **)malloc((size_t)((nrow * ncol + NR_END) * sizeof(Real *)));
  if (!t[nrl])
    nrerror("allocation failure 2 in f3tensor()");
  t[nrl] += NR_END;
  t[nrl] -= ncl;

  /* allocate rows and set pointers to them */
  t[nrl][ncl] = (Real *)malloc((size_t)((nrow * ncol * ndep + NR_END) * sizeof(Real)));
  if (!t[nrl][ncl])
    nrerror("allocation failure 3 in f3tensor()");
  t[nrl][ncl] += NR_END;
  t[nrl][ncl] -= ndl;

  for (j = ncl + 1; j <= nch; j++)
    t[nrl][j] = t[nrl][j - 1] + ndep;
  for (i = nrl + 1; i <= nrh; i++) {
    t[i] = t[i - 1] + ncol;
    t[i][ncl] = t[i - 1][ncl] + ncol * ndep;
    for (j = ncl + 1; j <= nch; j++)
      t[i][j] = t[i][j - 1] + ndep;
  }

  /* return pointer to array of pointers to rows */
  return t;
}

void free_vector(Real *v, long nl, long nh)
/* free a float vector allocated with vector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

void free_ivector(int *v, long nl, long nh)
/* free an int vector allocated with ivector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

void free_cvector(unsigned char *v, long nl, long nh)
/* free an unsigned char vector allocated with cvector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

void free_lvector(unsigned long *v, long nl, long nh)
/* free an unsigned long vector allocated with lvector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

void free_dvector(double *v, long nl, long nh)
/* free a double vector allocated with dvector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

void free_matrix(Real **m, long nrl, long nrh, long ncl, long nch)
/* free a float matrix allocated by matrix() */
{
  free((FREE_ARG)(m[nrl] + ncl - NR_END));
  free((FREE_ARG)(m + nrl - NR_END));
}

void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch)
/* free a double matrix allocated by dmatrix() */
{
  free((FREE_ARG)(m[nrl] + ncl - NR_END));
  free((FREE_ARG)(m + nrl - NR_END));
}

void free_imatrix(int **m, long nrl, long nrh, long ncl, long nch)
/* free an int matrix allocated by imatrix() */
{
  free((FREE_ARG)(m[nrl] + ncl - NR_END));
  free((FREE_ARG)(m + nrl - NR_END));
}

void free_submatrix(Real **b, long nrl, long nrh, long ncl, long nch)
/* free a submatrix allocated by submatrix() */
{
  free((FREE_ARG)(b + nrl - NR_END));
}

void free_convert_matrix(Real **b, long nrl, long nrh, long ncl, long nch)
/* free a matrix allocated by convert_matrix() */
{
  free((FREE_ARG)(b + nrl - NR_END));
}

void free_f3tensor(Real ***t, long nrl, long nrh, long ncl, long nch, long ndl, long ndh)
/* free a float f3tensor allocated by f3tensor() */
{
  free((FREE_ARG)(t[nrl][ncl] + ndl - NR_END));
  free((FREE_ARG)(t[nrl] + ncl - NR_END));
  free((FREE_ARG)(t + nrl - NR_END));
}

void free_i3tensor(int ***t, long nrl, long nrh, long ncl, long nch, long ndl, long ndh)
/* free a float f3tensor allocated by f3tensor() */
{
  free((FREE_ARG)(t[nrl][ncl] + ndl - NR_END));
  free((FREE_ARG)(t[nrl] + ncl - NR_END));
  free((FREE_ARG)(t + nrl - NR_END));
}

// Allocates a contiguous unsigned char matrix m[nrl..nrh][ncl..nch] using NR_END
// pointer offsets; caller must release the backing buffers with free().
unsigned char **cmatrix(long nrl, long nrh, long ncl, long nch) {
  long i, nrow = nrh - nrl + 1, ncol = nch - ncl + 1;
  unsigned char **m;

  /* allocate pointers to rows */
  m = (unsigned char **)malloc((size_t)((nrow + NR_END) * sizeof(unsigned char *)));
  if (!m)
    nrerror("allocation failure 1 in matrix()");
  m += NR_END;
  m -= nrl;

  /* allocate rows and set pointers to them */
  m[nrl] = (unsigned char *)malloc((size_t)((nrow * ncol + NR_END) * sizeof(unsigned char)));
  if (!m[nrl])
    nrerror("allocation failure 2 in matrix()");
  m[nrl] += NR_END;
  m[nrl] -= ncl;

  for (i = nrl + 1; i <= nrh; i++)
    m[i] = m[i - 1] + ncol;

  /* return pointer to array of pointers to rows */
  return m;
}

// Allocates a contiguous 3D int tensor with arbitrary NR subscript bounds
// t[nrl..nrh][ncl..nch][ndl..ndh] adjusted by NR_END offsets; release with
// free_i3tensor().
int ***i3tensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh) {
  long i, j, nrow = nrh - nrl + 1, ncol = nch - ncl + 1, ndep = ndh - ndl + 1;
  int ***t;

  /* allocate pointers to pointers to rows */
  t = (int ***)malloc((size_t)((nrow + NR_END) * sizeof(int **)));
  if (!t)
    nrerror("allocation failure 1 in f3tensor()");
  t += NR_END;
  t -= nrl;

  /* allocate pointers to rows and set pointers to them */
  t[nrl] = (int **)malloc((size_t)((nrow * ncol + NR_END) * sizeof(int *)));
  if (!t[nrl])
    nrerror("allocation failure 2 in f3tensor()");
  t[nrl] += NR_END;
  t[nrl] -= ncl;

  /* allocate rows and set pointers to them */
  t[nrl][ncl] = (int *)malloc((size_t)((nrow * ncol * ndep + NR_END) * sizeof(int)));
  if (!t[nrl][ncl])
    nrerror("allocation failure 3 in f3tensor()");
  t[nrl][ncl] += NR_END;
  t[nrl][ncl] -= ndl;

  for (j = ncl + 1; j <= nch; j++)
    t[nrl][j] = t[nrl][j - 1] + ndep;
  for (i = nrl + 1; i <= nrh; i++) {
    t[i] = t[i - 1] + ncol;
    t[i][ncl] = t[i - 1][ncl] + ncol * ndep;
    for (j = ncl + 1; j <= nch; j++)
      t[i][j] = t[i][j - 1] + ndep;
  }

  /* return pointer to array of pointers to rows */
  return t;
}
