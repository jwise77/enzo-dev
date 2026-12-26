/* SLICE.C, Daniel Eisenstein, 1997 */
/* Based on a paper by Daniel Eisenstein & Piet Hut,
"HOP: A New Group-Finding Algorithm for N-body Simulations."
See the included documentation or view it at
http://www.sns.ias.edu/~eisenste/hop/hop_doc.html */

/* Version 1.0 (12/15/97) -- Original Release */

#include <stddef.h>
#include "slice.h"
#include "macros.h"

/* ===================== Creating and Destroying Slices ================ */

Slice *newslice()
/* Returns a pointer to a newly allocated Slice variable, with internal
variables initialized */
{
  Slice *s;
  s = (Slice *)malloc(sizeof(Slice));
  s->pid = NULL;
  s->offset = 0;
  s->px = s->py = s->pz = s->vx = s->vy = s->vz = NULL;
  s->ntag = NULL;
  s->ID = NULL; /* S Skory */
  s->numpart = s->numlist = 0;
  return s;
}

/* Free 1-based tag and true-ID vectors s->ntag[1..numlist] and
 * s->ID[1..numlist] (S. Skory) if allocated, and null both pointers. Assumes
 * s->ID shares s->ntag's allocation lifetime. */
void free_tags(Slice *s) {
  if (s->ntag != NULL) {
    free_ivector(s->ntag, 1, s->numlist);
    s->ntag = NULL;
    free_ivector(s->ID, 1, s->numlist); /* S Skory */
    s->ID = NULL;
  }
  return;
}

/* Free all particle kinematic storage in Slice s: optional raw s->pid via
 * free() and each non-NULL 1-based float vector (px, py, pz, vx, vy, vz over
 * 1..s->numlist) via free_vector(). Sets every freed pointer to NULL so
 * repeated cleanup calls are safe. */
void free_data(Slice *s) {
  if (s->pid != NULL) {
    free(s->pid);
    s->pid = NULL;
  }
  if (s->px != NULL) {
    free_vector(s->px, 1, s->numlist);
    s->px = NULL;
  }
  if (s->py != NULL) {
    free_vector(s->py, 1, s->numlist);
    s->py = NULL;
  }
  if (s->pz != NULL) {
    free_vector(s->pz, 1, s->numlist);
    s->pz = NULL;
  }
  if (s->vx != NULL) {
    free_vector(s->vx, 1, s->numlist);
    s->vx = NULL;
  }
  if (s->vy != NULL) {
    free_vector(s->vy, 1, s->numlist);
    s->vy = NULL;
  }
  if (s->vz != NULL) {
    free_vector(s->vz, 1, s->numlist);
    s->vz = NULL;
  }
  return;
}

void free_slice(Slice *s)
/* Free the space associated with the vectors in the given Slice */
/* Then free the Slice variable itself */
{
  free_tags(s);
  free_data(s);
  free(s);
  return;
}

/* =================================================================== */

/* Write len raw bytes from p[0..len-1] to f as a Fortran unformatted
 * sequential record bracketed by matching SIZE_OF_INT byte-count delimiters.
 * Returns 0 on success, or 1 on negative len or any fwrite failure. */
int f77write(FILE *f, void *p, int len) {
  if (fwrite(&len, SIZE_OF_INT, 1, f) != 1)
    return 1;
  if (len < 0 || fwrite(p, 1, (size_t)len, f) != (size_t)len)
    return 1;
  if (fwrite(&len, SIZE_OF_INT, 1, f) != 1)
    return 1;
  return 0;
}

/* Read a Fortran unformatted sequential record from f into caller-allocated
 * 0-based buffer p of capacity maxbytes. Checks 0 <= size <= maxbytes and
 * matching leading/trailing SIZE_OF_INT delimiters (warns if smaller than
 * maxbytes; aborts via myerror on mismatch or I/O error). Returns byte count. */
int f77read(FILE *f, void *p, int maxbytes) {
  int size, size2;
  if (fread(&size, SIZE_OF_INT, 1, f) != 1)
    myerror("f77read(): Error reading begin delimiter.");
  if (size > maxbytes)
    myerror("f77read(): Block delimiter exceeds size of storage.");
  if (size < maxbytes)
    mywarn("f77read(): Block size is smaller than size of storage.");
  if (size < 0 || fread(p, 1, (size_t)size, f) != (size_t)size)
    myerror("f77read(): Error reading data.");
  if (fread(&size2, SIZE_OF_INT, 1, f) != 1)
    myerror("f77read(): Error reading end delimiter.");
  if (size != size2)
    myerror("f77read(): Delimiters do not match.");
  return size;
}

/* =================================================================== */
/* The following are public-domain routines from Numerical Repices in C,
2nd edition, by Press, Teulkolsky, Vetterling, & Flannery, 1992, Cambridge
Univ. Press */

#define NR_END 1
#define FREE_ARG char *

#ifdef NOT_USED

/* Allocate a Numerical Recipes float vector addressable as v[nl..nh] with
 * NR_END padding; aborts via myerror on failure. Release with free_vector. */
float *vector(long nl, long nh) {
  float *v;

  v = (float *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(float)));
  if (!v)
    myerror("allocation failure in vector()");
  return v - nl + NR_END;
}

/* Allocate a Numerical Recipes int vector addressable as v[nl..nh] with
 * NR_END padding; aborts via myerror on failure. Release with free_ivector. */
int *ivector(long nl, long nh) {
  int *v;

  v = (int *)malloc((size_t)((nh - nl + 1 + NR_END) * sizeof(int)));
  if (!v)
    myerror("allocation failure in ivector()");
  return v - nl + NR_END;
}
void free_vector(float *v, long nl, long nh)
/* free a float vector allocated with vector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

void free_ivector(int *v, long nl, long nh)
/* free an int vector allocated with ivector() */
{
  free((FREE_ARG)(v + nl - NR_END));
}

#endif /* NOT_USED */

#ifdef NOT_USED
/* =================================================================== */
/* =================================================================== */

/* Everything from here on down may be expendable */

int read_header(FILE *f, Slice *s)
/* Read the header from file f.  Place information and calculated
numbers into the Slice variable, unless *s is NULL, in which case just
skip the header */
/* Return 0 if successful, non-zero otherwise */
{
  int sizeheader[2];
  float header[100];

  f77read(f, header, 400);
  f77read(f, sizeheader, 8);

  if (s == NULL)
    return 0; /* We've been instructed just to skip the
			header without recording the information */
  /* Now read the interesting information out of these arrays */
  s->numpart = sizeheader[0];
  s->numblocks = sizeheader[1];
  s->numperblock = sizeheader[0] / sizeheader[1];
  if (s->numpart != s->numblocks * (s->numperblock))
    myerror("Number of blocks not an even divisor of number of particles.");

  s->z = header[0];
  s->boxsize = header[1] * 1000.0;         /* We use kpc, not Mpc */
  s->physsize = s->boxsize / (1.0 + s->z); /* We use kpc, not Mpc */
  s->velscale = 100.0 * header[1] * sqrt(3.0 / 8.0 / PI) / (1.0 + s->z);
  /* To go from data to pec vel */
  s->omega = header[4];
  if (header[6] != 0.0)
    myerror("HDM component listed in header.");
  s->lambda = header[7];
  s->h0 = header[8];
  s->sigma8 = header[9]; /* At z=0 */

  /* Now find some computed quantities. */
  s->a = 1.0 / (1.0 + s->z);
  s->curv = 1.0 - s->omega - s->lambda;
  s->gamma = s->omega * (s->h0);
  s->specn = 1.0;
  s->hubb = 0.1 * sqrt(s->omega / CUBE(s->a) + s->curv / SQR(s->a) + s->lambda) * (s->a);

  /* The following assume Omega = 1 */
  s->masspart = RHOCRIT / s->numpart * CUBE(s->boxsize);
  s->growth = s->a;
  s->t = HTIME * (s->h0) * pow(s->a, 1.5);
  return 0;
}

/* Scale 1-based kinematic arrays in Slice s from raw file units into
 * physical analysis units: multiplies px/py/pz[1..numlist] by s->boxsize
 * (comoving h^-1 kpc) when conp != 0, and multiplies vx/vy/vz[1..numlist] by
 * s->velscale (peculiar velocity in km/s) when conv != 0. */
void normalizedata(Slice *s, int conp, int conv) {
  int j;
  float velnorm;
  if (conp) {
    for (j = 1; j <= s->numlist; j++)
      s->px[j] *= s->boxsize;
    for (j = 1; j <= s->numlist; j++)
      s->py[j] *= s->boxsize;
    for (j = 1; j <= s->numlist; j++)
      s->pz[j] *= s->boxsize;
  }

  if (conv) {
    for (j = 1; j <= s->numlist; j++)
      s->vx[j] *= s->velscale;
    for (j = 1; j <= s->numlist; j++)
      s->vy[j] *= s->velscale;
    for (j = 1; j <= s->numlist; j++)
      s->vz[j] *= s->velscale;
  }
  return;
}

/* ================================================================ */

/* Read all s->numblocks Fortran-formatted position and velocity blocks from f
 * (assuming the data header was already skipped) into 1-based Slice arrays
 * of length s->numpart. Uses a scratch buffer to skip positions (conp == 0)
 * or velocities (conv == 0), warns and ignores non-NULL s->pid, normalizes
 * stored arrays via normalizedata(), and reads the full tag file (including
 * header) via readalltags() when ftag != NULL. Always returns 0. */
int read_alldata(FILE *f, FILE *ftag, Slice *s, int conp, int conv) {
  int block;
  float *dummylist;

  dummylist = NULL;
  if (!conp || !conv)
    dummylist = vector(1, s->numperblock);
  if (s->pid != NULL)
    mywarn("Non-NULL s->pid[] passed to read_alldata().  Ignoring...");

  s->numlist = s->numpart;
  if (conp) {
    s->px = vector(1, s->numlist);
    s->py = vector(1, s->numlist);
    s->pz = vector(1, s->numlist);
  }
  if (conv) {
    s->vx = vector(1, s->numlist);
    s->vy = vector(1, s->numlist);
    s->vz = vector(1, s->numlist);
  }
  if (ftag != NULL) {
    s->ntag = ivector(1, s->numlist);
    s->ID = ivector(1, s->numlist); /* S Skory */
  }

  enzo::print("Reading data...");
  for (block = 0; block < s->numblocks; block++) {
    /* Read the three position blocks */
    if (conp) { /* Store the data */
      f77read(f, s->px + s->numperblock * block + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, s->py + s->numperblock * block + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, s->pz + s->numperblock * block + 1, s->numperblock * SIZE_OF_FLOAT);
    } else { /* Don't store the data */
      f77read(f, dummylist + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, dummylist + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, dummylist + 1, s->numperblock * SIZE_OF_FLOAT);
    }
    /* Now read the three velocity blocks */
    if (conv) { /* Store the data */
      f77read(f, s->vx + s->numperblock * block + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, s->vy + s->numperblock * block + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, s->vz + s->numperblock * block + 1, s->numperblock * SIZE_OF_FLOAT);
    } else { /* Don't store the data */
      f77read(f, dummylist + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, dummylist + 1, s->numperblock * SIZE_OF_FLOAT);
      f77read(f, dummylist + 1, s->numperblock * SIZE_OF_FLOAT);
    }
    if (block % 8 == 1) {
      enzo::print(".");
      fflush(stdout);
    }
  }
  if (dummylist != NULL)
    free_vector(dummylist, 1, s->numperblock);
  normalizedata(s, conp, conv);

  if (ftag != NULL) {
    enzo::print("tags...");
    fflush(stdout);
    readalltags(ftag, s);
  }

  enzo::print("done!");
  fflush(stdout);
  return 0;
}

/* Read one s->numperblock-particle block of Fortran-formatted positions and
 * velocities into Slice s, always storing both. Reallocates 1-based arrays
 * (and resets s->offset = 0) when absent or resized; otherwise overwrites in
 * place and advances s->offset += s->numlist. Warns and ignores non-NULL
 * s->pid, reads headerless tags via readtag() when ftag != NULL, normalizes
 * positions/velocities via normalizedata(), and returns 0. */
int read_partdata(FILE *f, FILE *ftag, Slice *s) {
  if (s->pid != NULL)
    mywarn("Non-trivial pid[] not supported with incremental reads");
  /* If we need to reallocate memory, do it.  Otherwise, just write over */
  if (s->px == NULL || s->vx == NULL || s->numlist != s->numperblock) {
    if (s->px != NULL)
      free_vector(s->px, 1, s->numlist);
    if (s->py != NULL)
      free_vector(s->py, 1, s->numlist);
    if (s->pz != NULL)
      free_vector(s->pz, 1, s->numlist);
    if (s->vx != NULL)
      free_vector(s->vx, 1, s->numlist);
    if (s->vy != NULL)
      free_vector(s->vy, 1, s->numlist);
    if (s->vz != NULL)
      free_vector(s->vz, 1, s->numlist);
    if (ftag != NULL && s->ntag != NULL) {
      free_ivector(s->ntag, 1, s->numlist);
      free_ivector(s->ID, 1, s->numlist); /* S Skory */
    }
    s->numlist = s->numperblock;
    s->px = vector(1, s->numlist);
    s->py = vector(1, s->numlist);
    s->pz = vector(1, s->numlist);
    s->vx = vector(1, s->numlist);
    s->vy = vector(1, s->numlist);
    s->vz = vector(1, s->numlist);
    if (ftag != NULL) {
      s->ntag = ivector(1, s->numlist);
      s->ID = ivector(1, s->numlist); /* S Skory */
    }
    s->offset = 0;
    /* fprintf(stderr, "Reallocating data arrays.\n"); */
  } else
    s->offset += s->numlist;

  f77read(f, s->px + 1, SIZE_OF_FLOAT * s->numlist);
  f77read(f, s->py + 1, SIZE_OF_FLOAT * s->numlist);
  f77read(f, s->pz + 1, SIZE_OF_FLOAT * s->numlist);
  f77read(f, s->vx + 1, SIZE_OF_FLOAT * s->numlist);
  f77read(f, s->vy + 1, SIZE_OF_FLOAT * s->numlist);
  f77read(f, s->vz + 1, SIZE_OF_FLOAT * s->numlist);

  if (ftag != NULL)
    readtag(ftag, s->numlist, s->ntag);
  normalizedata(s, 1, 1);
  return 0;
}

/* =============================================================== */

int readtag(FILE *f, int numread, int *ntag)
/* Read numread values from FILE f and put the values in ntag */
/* Return 0 if successful, 1 if not */
/* The storage ntag[1..numread] must exist */
/* Note: the first 8 bytes of the tag file contain the number of particles
and the number of groups.  These must be skipped before calling this routine. */
{
  if (fread(ntag + 1, SIZE_OF_INT, numread, f) != numread)
    myerror("Error in reading tag file.");
  return 0;
}

/* Read the leading two SIZE_OF_INT values (numpart, numgroups) from tag file
 * f, verify numpart matches nonzero s->numpart (aborting via myerror if not),
 * record s->numgroups, and return numgroups. */
int skiptagheader(FILE *f, Slice *s) {
  int dummy[2];
  if (fread(&dummy, SIZE_OF_INT, 2, f) != 2)
    myerror("Error in reading tag file.");
  if (s->numpart != 0 && dummy[0] != s->numpart)
    myerror("First number in tag file doesn't match expected number of particles.");
  s->numgroups = dummy[1];
  return dummy[1];
}

/* Read the two-int tag header (numpart, numgroups) and s->numpart group tags
 * from f into 1-based s->ntag[1..numpart]. Reallocates s->ntag and s->ID if
 * absent or resized (leaving s->ID unpopulated), verifies numpart matches
 * s->numpart, stores s->numgroups, and returns numgroups. */
int readalltags(FILE *f, Slice *s) {
  int dummy[2];
  if (s->ntag == NULL || s->numlist != s->numpart) {
    if (s->ntag != NULL) {
      free_ivector(s->ntag, 1, s->numlist);
      free_ivector(s->ID, 1, s->numlist); /* S Skory */
    }
    s->numlist = s->numpart;
    s->ntag = ivector(1, s->numlist);
    s->ID = ivector(1, s->numlist);
  }
  if (fread(&dummy, SIZE_OF_INT, 2, f) != 2)
    myerror("Error 1 in reading tag file.");
  if (dummy[0] != s->numpart)
    myerror("First int of tag file doesn't match numpart.");
  s->numgroups = dummy[1];

  if (fread(s->ntag + 1, SIZE_OF_INT, s->numlist, f) != s->numlist)
    myerror("Couldn't read entire tag file.");
  return dummy[1];
}

#endif

/* ===================== Warnings and Errors =========================== */

/* Print a message and die */
void myerror(const char *message) {
  enzo::print(stderr, "{}\n", message);
  exit(1);
  return;
}

/* Just print a message */
void mywarn(const char *message) {
  enzo::print(stderr, "{}\n", message);
  fflush(NULL); /* Flush everything, so we know where we are */
  return;
}
