#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include "ngbtree.h"
#include "allvars.h"

static struct NGB_NODE {
  float center[3], len; /* center and sidelength of treecubes */
  float xmin[3], xmax[3];
  int count; /* total # of particles in cell      */
  struct NGB_NODE *father, *suns[8];
  int first; /* index of first particle           */
} *nodes;

static int numnodes;  //, MaxNodes;

static int N;

static int *next; /* Link-List for particle groups */

static int *ngblist, numngb;
static float *r2list;

static float searchmin[3], searchmax[3];

/* Finds the `desngb` nearest neighbors to query coordinate `xyz[0..2]` (code length
 * units) in the octree, returning their squared search radius `h2max` along with
 * 0-based arrays `*ngblistback` (1-based particle indices) and `*r2listback`. If
 * `hguess <= 0`, estimates an initial radius from the deepest octree cell with > 200
 * particles and expands iteratively until `desngb` neighbors lie inside `sr`. */
float ngb_treefind(double xyz[3], int desngb, float hguess, int **ngblistback, float **r2listback) {
#define SECFACTOR 1.2
#ifndef PI
#define PI 3.1415927
#endif
  void ngb_treesearch(struct NGB_NODE * node);
  float selectb(unsigned long k, unsigned long n, float arr[], int ind[]);
  float sr, sr2, h2max; /* search radius */
  int i, ind, j, subnode, fak, k;
  float dx, dy, dz, r2;
  struct NGB_NODE *th, *nn;

  if (hguess > 0) {
    sr = hguess;
  } else {
    /* determine estimate of local density */
    th = nodes;
    while (th->count > 200) {
      for (j = 0, subnode = 0, fak = 1; j < 3; j++, fak <<= 1)
        if (xyz[j] > th->center[j])
          subnode += fak;

      if ((nn = th->suns[subnode])) {
        if (nn->count > 200)
          th = nn;
        else
          break;
      } else
        break;
    }

    sr = th->len * pow((3.0 / (4 * PI) * SECFACTOR) * desngb / ((float)(th->count)), 1.0 / 3);
  }

  // Expand spherical search box until at least desngb candidates are collected.
  do {
    for (k = 0; k < 3; k++) {
      searchmin[k] = xyz[k] - sr;
      searchmax[k] = xyz[k] + sr;
    }

    sr2 = sr * sr;
    numngb = 0;
    ngb_treesearch(nodes);

    if (numngb < desngb) {
      if (numngb > 5) {
        sr *= pow((2.1 * (float)desngb) / numngb, 1.0 / 3);
      } else {
        sr *= 2.0;
      }
      continue;
    }

    // Compute squared distances and select the desngb-th smallest radius via selectb.
    for (i = 0; i < numngb; i++) {
      ind = ngblist[i];
      dx = P[ind].Pos[0] - xyz[0];
      dy = P[ind].Pos[1] - xyz[1];
      dz = P[ind].Pos[2] - xyz[2];
      r2 = dx * dx + dy * dy + dz * dz;

      r2list[i] = r2;
    }

    h2max = selectb(desngb, numngb, r2list - 1, ngblist - 1);

    if (h2max <= sr2)
      break;

    sr *= 1.26; /* 3th root of 2.0 */

    continue;
  } while (1);

  *ngblistback = ngblist;
  *r2listback = r2list;

  return h2max;
}

/* Recursively traverses the neighbor octree from `node`, appending 1-based particle
 * indices within the axis-aligned box `[searchmin, searchmax]` to `ngblist[0..numngb-1]`.
 * Subtrees wholly outside the box are pruned; wholly enclosed subtrees emit their
 * linked-list particle chain directly without per-particle coordinate checks. */
void ngb_treesearch(struct NGB_NODE *node) {
  int k, p;
  struct NGB_NODE *nn;

  if (node->count == 1) {
    for (k = 0, p = node->first; k < 3; k++) {
      if (P[p].Pos[k] < searchmin[k])
        return;
      if (P[p].Pos[k] > searchmax[k])
        return;
    }
    ngblist[numngb++] = p;
  } else {
    for (k = 0; k < 3; k++) {
      if ((node->xmax[k]) < searchmin[k])
        return;
      if ((node->xmin[k]) > searchmax[k])
        return;
    }

    for (k = 0; k < 3; k++) {
      if ((node->xmax[k]) > searchmax[k])
        break;
      if ((node->xmin[k]) < searchmin[k])
        break;
    }

    if (k >= 3) /* cell lies completely inside */
    {
      p = node->first;

      for (k = 0; k < node->count; k++) {
        ngblist[numngb++] = p;
        p = next[p];
      }
    } else {
      for (k = 0; k < 8; k++)
        if ((nn = node->suns[k])) {
          ngb_treesearch(nn);
        }
    }
  }
}

/* Allocates `maxnodes` octree nodes (`nodes`) and `(npart + 1)`-element particle-chain
 * and query scratch arrays (`next`, `ngblist`, `r2list`) for neighbor searches. Exits
 * immediately on allocation failure. */
void ngb_treeallocate(int npart, int maxnodes) /* usually maxnodes=2*npart is suffiecient */
{
  int bytes;

  MaxNodes = maxnodes;
  N = npart;

  if (!(nodes =
            static_cast<struct NGB_NODE *>(malloc(bytes = MaxNodes * sizeof(struct NGB_NODE))))) {
    enzo::print(stdout, "Failed to allocate {} nodes ({} bytes).\n", MaxNodes, bytes);
    exit(0);
  }

  if (!(next = static_cast<int *>(malloc(bytes = (N + 1) * sizeof(int))))) {
    enzo::print(stdout, "Failed to allocate {} spaces for next array\n", N);
    exit(0);
  }

  if (!(ngblist = static_cast<int *>(malloc(bytes = (N + 1) * sizeof(int))))) {
    enzo::print(stdout, "Failed to allocate {} spaces for ngblist array\n", N);
    exit(0);
  }

  if (!(r2list = static_cast<float *>(malloc(bytes = (N + 1) * sizeof(float))))) {
    enzo::print(stdout, "Failed to allocate {} spaces for r2list array\n", N);
    exit(0);
  }

  /*
    printf("allocated %f Mbyte for ngbtree.\n", ((float)totbytes)/(1024.0*1024.0));
  */
}

void ngb_treefree(void) {
  free(r2list);
  free(ngblist);
  free(next);
  free(nodes);
}

/* Builds an octree over particles P[1..Npart] (code length units) for fast O(log N)
 * neighbor queries in density and subgroup finding.
 *
 * Each internal node maintains a linked list of descendant particles via `first` and
 * `next[]` so fully enclosed subtrees can be emitted in O(count) time during queries.
 *
 * Step 1: Compute global bounding cube enclosing P[1..Npart] (padded by 1.0001).
 * Step 2: Initialize the root octree node with particle 1.
 * Step 3: Insert particles 2..Npart, subdividing leaf cells and updating linked lists.
 * Step 4: Precompute axis-aligned bounding boxes [xmin, xmax] for tree pruning.
 *
 * Requires at least 2 particles and prior ngb_treeallocate; aborts via MPI_Abort if
 * Npart < 2 or if node count reaches MaxNodes. */
void ngb_treebuild(int Npart) {
  int i, j, k, subp, subi, p, ni, subnode, fak;
  float xmin[3], xmax[3], len;
  struct NGB_NODE *nfree, *th, *nn;

  /*
  printf("Begin Ngb-tree construction.\n");
  */

  if (Npart < 2) {
    enzo::print(stdout, "must be at least two particles in tree.\n");
    MPI_Abort(MPI_COMM_WORLD, 123);
    exit(0);
  }

  N = Npart;

  // Step 1: Compute global bounding cube enclosing P[1..Npart] (padded by 1.0001).
  for (j = 0; j < 3; j++)
    xmin[j] = xmax[j] = P[1].Pos[j];

  for (i = 1; i <= Npart; i++)
    for (j = 0; j < 3; j++) {
      if (P[i].Pos[j] > xmax[j])
        xmax[j] = P[i].Pos[j];
      if (P[i].Pos[j] < xmin[j])
        xmin[j] = P[i].Pos[j];
    }
  for (j = 1, len = xmax[0] - xmin[0]; j < 3; j++)
    if ((xmax[j] - xmin[j]) > len)
      len = xmax[j] - xmin[j];

  len *= 1.0001;

  // Step 2: Initialize the root octree node with particle 1.

  nfree = nodes;

  for (j = 0; j < 3; j++)
    nfree->center[j] = (xmax[j] + xmin[j]) / 2;
  nfree->len = len;

  nfree->father = 0;
  for (i = 0; i < 8; i++)
    nfree->suns[i] = 0;
  nfree->first = 1;

  nfree->count = 1;

  numnodes = 1;
  nfree++;

  next[1] = -1;

  // Step 3: Insert particles 2..Npart, subdividing leaf cells and updating linked lists.
  for (i = 2; i <= Npart; i++) {
    th = nodes;

    while (1) {
      th->count++;

      if (th->count == 2) /* cell was occupied with only one particle */
        break;

      for (j = 0, subnode = 0, fak = 1; j < 3; j++, fak <<= 1)
        if (P[i].Pos[j] > th->center[j])
          subnode += fak;

      if ((nn = th->suns[subnode]))
        th = nn;
      else
        break;
    }

    if (th->count == 2) /* cell was occcupied with one particle */
    {
      while (1) {
        p = th->first;

        for (j = 0, subp = 0, fak = 1; j < 3; j++, fak <<= 1)
          if (P[p].Pos[j] > th->center[j])
            subp += fak;

        nfree->father = th;
        for (j = 0; j < 8; j++)
          nfree->suns[j] = 0;

        nfree->len = th->len / 2;

        for (j = 0; j < 3; j++)
          nfree->center[j] = th->center[j];

        for (j = 0; j < 3; j++)
          if (P[p].Pos[j] > nfree->center[j])
            nfree->center[j] += nfree->len / 2;
          else
            nfree->center[j] -= nfree->len / 2;

        nfree->first = p;
        nfree->count = 1;

        th->suns[subp] = nfree;

        numnodes++;
        nfree++;

        if (numnodes >= MaxNodes) {
          enzo::print(stdout, "maximum node number {} in neighbour tree reached.\n", numnodes);
          MPI_Abort(MPI_COMM_WORLD, 798798);
          exit(0);
        }

        for (j = 0, subi = 0, fak = 1; j < 3; j++, fak <<= 1)
          if (P[i].Pos[j] > th->center[j])
            subi += fak;

        if (subi == subp) {
          th = nfree - 1;

          th->count++;
        } else
          break;
      }
    }

    // Determine target octant for particle i and splice i into the cell's linked list.
    for (j = 0, subi = 0, fak = 1; j < 3; j++, fak <<= 1)
      if (P[i].Pos[j] > th->center[j])
        subi += fak;

    nfree->father = th;

    p = th->first;
    for (j = 0; j < (th->count - 2); j++) {
      p = next[p];
    }

    next[i] = next[p];
    next[p] = i;

    // Initialize new leaf node for particle i and advance node pool.
    for (j = 0; j < 8; j++)
      nfree->suns[j] = 0;

    nfree->len = th->len / 2;
    for (j = 0; j < 3; j++)
      nfree->center[j] = th->center[j];

    for (j = 0; j < 3; j++)
      if (P[i].Pos[j] > nfree->center[j])
        nfree->center[j] += nfree->len / 2;
      else
        nfree->center[j] -= nfree->len / 2;

    nfree->count = 1;

    nfree->first = i;
    th->suns[subi] = nfree;

    numnodes++;
    nfree++;

    if (numnodes >= MaxNodes) {
      enzo::print(stdout, "maximum node number {} in neighbour tree reached.\n", numnodes);
      MPI_Abort(MPI_COMM_WORLD, 137);
      exit(0);
    }
  }

  // Step 4: Precompute axis-aligned bounding boxes [xmin, xmax] for tree pruning.
  for (ni = 0, th = nodes; ni < numnodes; ni++, th++) {
    for (k = 0; k < 3; k++) {
      th->xmin[k] = th->center[k] - th->len / 2;
      th->xmax[k] = th->center[k] + th->len / 2;
    }
  }

  /*
  printf("Ngb-Tree contruction finished (%d nodes).\n",numnodes);
  */
}
