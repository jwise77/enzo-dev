/* SMOOTH.C */
/* This was written by Joachim Stadel and the NASA HPCC ESS at
the University of Washington Department of Astronomy as part of
the SMOOTH program, v2.0.1.
URL: http://www-hpcc.astro.washington.edu/tools/SMOOTH */

/* DJE--I have removed unneeded subroutines, notably those having
to do with velocity field reconstructions (because they refer to
particle data that I chose not to store) and output routines
(because I wanted binary output).  Also, the density subroutine
was slightly customized to reduce memory consumption in
the case of equal mass particles. */

/* HOP Version 1.0 (12/15/97) -- Original Release */

#include <stdio.h>
//#include <malloc.h>  // Strangely, some systems need this line to run, and
#include <math.h>  // others do not. --CBH
#include <assert.h>
#include "smooth.h"
#include "kd.h"

#include "macros.h"

#define IMARK 1 /* All particles are marked to be included */

/* Allocate and initialize an SMX smoothing context for k-d tree kd using
 * nSmooth <= kd->nActive neighbors and periodic box periods fPeriod[3] (code
 * length units). Allocates the loser-tree priority queue pq, squared search
 * radii pfBall2, inclusion flags iMark, and gather lists sized
 * nSmooth + RESMOOTH_SAFE, then zeros fDensity and iHop on active particles.
 * Single-threaded initialization; returns 1 on success. */
int smInit(SMX *psmx, KD kd, int nSmooth, float *fPeriod) {
  SMX smx;
  PQ_STATIC;
  int pi, j;
  enzo::print(stderr, "nSmooth = {} kd->nActive = {}\n", nSmooth, kd->nActive);
  assert(nSmooth <= kd->nActive);
  smx = (SMX)malloc(sizeof(struct smContext));
  assert(smx != NULL);
  smx->kd = kd;
  smx->nSmooth = nSmooth;
  smx->pq = (PQ *)malloc(nSmooth * sizeof(PQ));
  assert(smx->pq != NULL);
  PQ_INIT(smx->pq, nSmooth);
  smx->pfBall2 = (float *)malloc((kd->nActive + 1) * sizeof(int));
  assert(smx->pfBall2 != NULL);
  smx->iMark = (char *)malloc(kd->nActive * sizeof(char));
  assert(smx->iMark);
  smx->nListSize = smx->nSmooth + RESMOOTH_SAFE;
  smx->fList = (float *)malloc(smx->nListSize * sizeof(float));
  assert(smx->fList != NULL);
  smx->pList = (int *)malloc(smx->nListSize * sizeof(int));
  assert(smx->pList != NULL);
  /*
	 ** Set for Periodic Boundary Conditions.
	 */
  for (j = 0; j < 3; ++j)
    smx->fPeriod[j] = fPeriod[j];
  /*
	 ** Initialize arrays for calculated quantities.--DJE
	 */
  for (pi = 0; pi < smx->kd->nActive; ++pi) {
    smx->kd->p[pi].fDensity = 0.0;
    smx->kd->p[pi].iHop = 0;
  }
  *psmx = smx;
  return (1);
}

void smFinish(SMX smx) {
  free(smx->pfBall2);
  free(smx->iMark);
  free(smx->pq);
  free(smx);
}

/* Incremental periodic k-nearest-neighbor search around position ri[3] (code
 * length units) starting from the enclosing k-d tree leaf bucket and pruning
 * sibling subtrees via INTERSECT under period smx->fPeriod. Replaces the
 * farthest entry at smx->pqHead whenever an unmarked particle (iMark == 0)
 * lies within current squared radius fBall2, shrinking fBall2 in place and
 * recording periodic image shifts (ax, ay, az). Modifies smx state serially. */
void smBallSearch(SMX smx, float fBall2, float *ri) {
  KDN *c;
  PARTICLE *p;
  int cell, cp, ct, pj;
  float fDist2, dx, dy, dz, lx, ly, lz, sx, sy, sz, x, y, z;
  PQ *pq;
  PQ_STATIC;

  c = smx->kd->kdNodes;
  p = smx->kd->p;
  pq = smx->pqHead;
  x = ri[0];
  y = ri[1];
  z = ri[2];
  lx = smx->fPeriod[0];
  ly = smx->fPeriod[1];
  lz = smx->fPeriod[2];
  cell = ROOT;
  /*
	 ** First find the "local" Bucket.
	 ** This could mearly be the closest bucket to ri[3].
	 */
  while (cell < smx->kd->nSplit) {
    if (ri[c[cell].iDim] < c[cell].fSplit)
      cell = LOWER(cell);
    else
      cell = UPPER(cell);
  }
  /*
	 ** Now start the search from the bucket given by cell!
	 */
  for (pj = c[cell].pLower; pj <= c[cell].pUpper; ++pj) {
    dx = x - p[pj].r[0];
    dy = y - p[pj].r[1];
    dz = z - p[pj].r[2];
    fDist2 = dx * dx + dy * dy + dz * dz;
    if (fDist2 < fBall2) {
      if (smx->iMark[pj])
        continue;
      smx->iMark[pq->p] = 0;
      smx->iMark[pj] = 1;
      pq->fKey = fDist2;
      pq->p = pj;
      pq->ax = 0.0;
      pq->ay = 0.0;
      pq->az = 0.0;
      PQ_REPLACE(pq);
      fBall2 = pq->fKey;
    }
  }
  while (cell != ROOT) {
    cp = SIBLING(cell);
    ct = cp;
    SETNEXT(ct);
    while (1) {
      INTERSECT(c, cp, fBall2, lx, ly, lz, x, y, z, sx, sy, sz);
      /*
			 ** We have an intersection to test.
			 */
      if (cp < smx->kd->nSplit) {
        cp = LOWER(cp);
        continue;
      } else {
        for (pj = c[cp].pLower; pj <= c[cp].pUpper; ++pj) {
          dx = sx - p[pj].r[0];
          dy = sy - p[pj].r[1];
          dz = sz - p[pj].r[2];
          fDist2 = dx * dx + dy * dy + dz * dz;
          if (fDist2 < fBall2) {
            if (smx->iMark[pj])
              continue;
            smx->iMark[pq->p] = 0;
            smx->iMark[pj] = 1;
            pq->fKey = fDist2;
            pq->p = pj;
            pq->ax = sx - x;
            pq->ay = sy - y;
            pq->az = sz - z;
            PQ_REPLACE(pq);
            fBall2 = pq->fKey;
          }
        }
      }
    GetNextCell:
      SETNEXT(cp);
      if (cp == ct)
        break;
    }
    cell = PARENT(cell);
  }
  smx->pqHead = pq;
}

/* Fixed-radius periodic ball gather around position ri[3] (code length units)
 * over squared radius fBall2. Traverses the full k-d tree from ROOT with
 * INTERSECT image shifts (sx, sy, sz), appending neighbor indices and squared
 * distances to smx->pList and smx->fList. Asserts nCnt <= smx->nListSize and
 * returns the gathered neighbor count nCnt. Serial, mutates smx scratch. */
int smBallGather(SMX smx, float fBall2, float *ri) {
  KDN *c;
  PARTICLE *p;
  int pj, nCnt, cp, nSplit;
  float dx, dy, dz, x, y, z, lx, ly, lz, sx, sy, sz, fDist2;

  c = smx->kd->kdNodes;
  p = smx->kd->p;
  nSplit = smx->kd->nSplit;
  lx = smx->fPeriod[0];
  ly = smx->fPeriod[1];
  lz = smx->fPeriod[2];
  x = ri[0];
  y = ri[1];
  z = ri[2];
  nCnt = 0;
  cp = ROOT;
  while (1) {
    INTERSECT(c, cp, fBall2, lx, ly, lz, x, y, z, sx, sy, sz);
    /*
		 ** We have an intersection to test.
		 */
    if (cp < nSplit) {
      cp = LOWER(cp);
      continue;
    } else {
      for (pj = c[cp].pLower; pj <= c[cp].pUpper; ++pj) {
        dx = sx - p[pj].r[0];
        dy = sy - p[pj].r[1];
        dz = sz - p[pj].r[2];
        fDist2 = dx * dx + dy * dy + dz * dz;
        if (fDist2 < fBall2) {
          smx->fList[nCnt] = fDist2;
          smx->pList[nCnt++] = pj;
          /* Insert debugging flag here */
          if (nCnt > smx->nListSize) {
            enzo::print(stderr, "nCnt too big.\n");
          }
        }
      }
    }
  GetNextCell:
    SETNEXT(cp);
    if (cp == ROOT)
      break;
  }
  assert(nCnt <= smx->nListSize);
  return (nCnt);
}

/* Adaptive k-nearest-neighbor smoothing driver (Stadel, SMOOTH v2.0.1) that
 * finds each active particle's nSmooth closest periodic neighbors and invokes
 * fncSmooth(smx, pi, nCnt, pList, fList) with squared distances fList (code
 * length^2).
 *
 * Uses a binary loser-tree max-priority queue (PQ_BUILD/PQ_REPLACE) bounded
 * by the farthest neighbor distance fKey = (2h)^2. After finishing particle
 * pi, the search jumps to the nearest unprocessed particle still inside the
 * queue so consecutive queries reuse nearly the same neighborhood and keep
 * periodic image offsets (ax, ay, az) aligned.
 *
 * Algorithm:
 *   Step 1: Initialize pfBall2 sentinel/unprocessed markers, clear iMark,
 *           and seed queue slots with particles 0..nSmooth-1.
 *   Step 2: For each iteration, either reload the queue from the local k-d
 *           leaf bucket of the next unprocessed particle pNext, or shift the
 *           previous particle's queue offsets and rebuild distances for pin.
 *   Step 3: Tighten the queue via smBallSearch, store pfBall2[pi] = h_max^2,
 *           pack the nSmooth-1 interior neighbors into pList/fList, pick the
 *           nearest unprocessed neighbor pin, and invoke fncSmooth.
 *
 * Serial execution; mutates smx workspace and pfBall2[0..nActive] in place. */
void smSmooth(SMX smx, void (*fncSmooth)(SMX, int, int, int *, float *)) {
  KDN *c;
  PARTICLE *p;
  PQ *pq, *pqLast;
  PQ_STATIC;
  int cell;
  int pi, pin, pj, pNext, nCnt, nSmooth;
  float dx, dy, dz, x, y, z, h2, ax, ay, az;

  /* Step 1: Mark active particles unprocessed (-1) and seed queue slots. */
  for (pi = 0; pi < smx->kd->nActive; ++pi) {
    if (IMARK)
      smx->pfBall2[pi] = -1.0;
    else
      smx->pfBall2[pi] = 1.0; /* pretend it is already done! */
  }
  smx->pfBall2[smx->kd->nActive] = -1.0; /* stop condition */
  for (pi = 0; pi < smx->kd->nActive; ++pi) {
    smx->iMark[pi] = 0;
  }
  pqLast = &smx->pq[smx->nSmooth - 1];
  c = smx->kd->kdNodes;
  p = smx->kd->p;
  nSmooth = smx->nSmooth;
  pin = 0;
  pNext = 1;
  ax = 0.0;
  ay = 0.0;
  az = 0.0;
  for (pq = smx->pq, pj = 0; pq <= pqLast; ++pq, ++pj) {
    smx->iMark[pj] = 1;
    pq->p = pj;
    pq->ax = ax;
    pq->ay = ay;
    pq->az = az;
  }
  /* Step 2: Advance to the next unprocessed particle and rebuild the PQ. */
  while (1) {
    if (smx->pfBall2[pin] >= 0) {
      /*
			 ** Find next particle which is not done, and load the
			 ** priority queue with nSmooth number of particles.
			 */
      while (smx->pfBall2[pNext] >= 0)
        ++pNext;
      /*
			 ** Check if we are really finished.
			 */
      if (pNext == smx->kd->nActive)
        break;
      pi = pNext;
      ++pNext;
      x = p[pi].r[0];
      y = p[pi].r[1];
      z = p[pi].r[2];
      /* printf("%"ISYM": %"GSYM" %"GSYM" %"GSYM"\n", pi, x, y, z); */
      /*
			 ** First find the "local" Bucket.
			 ** This could mearly be the closest bucket to ri[3].
			 */
      cell = ROOT;
      while (cell < smx->kd->nSplit) {
        if (p[pi].r[c[cell].iDim] < c[cell].fSplit)
          cell = LOWER(cell);
        else
          cell = UPPER(cell);
      }
      /*
			 ** Remove everything from the queue.
			 */
      smx->pqHead = NULL;
      for (pq = smx->pq; pq <= pqLast; ++pq)
        smx->iMark[pq->p] = 0;
      /*
			 ** Add everything from pj up to and including pj+nSmooth-1.
			 */
      pj = c[cell].pLower;
      if (pj > smx->kd->nActive - nSmooth)
        pj = smx->kd->nActive - nSmooth;
      for (pq = smx->pq; pq <= pqLast; ++pq) {
        smx->iMark[pj] = 1;
        dx = x - p[pj].r[0];
        dy = y - p[pj].r[1];
        dz = z - p[pj].r[2];
        pq->fKey = dx * dx + dy * dy + dz * dz;
        pq->p = pj++;
        pq->ax = 0.0;
        pq->ay = 0.0;
        pq->az = 0.0;
      }
      PQ_BUILD(smx->pq, nSmooth, smx->pqHead);
    } else {
      /*
			 ** Calculate the priority queue using the previous particles!
			 */
      pi = pin;
      x = p[pi].r[0];
      y = p[pi].r[1];
      z = p[pi].r[2];
      smx->pqHead = NULL;
      for (pq = smx->pq; pq <= pqLast; ++pq) {
        pq->ax -= ax;
        pq->ay -= ay;
        pq->az -= az;
        dx = x + pq->ax - p[pq->p].r[0];
        dy = y + pq->ay - p[pq->p].r[1];
        dz = z + pq->az - p[pq->p].r[2];
        pq->fKey = dx * dx + dy * dy + dz * dz;
      }
      PQ_BUILD(smx->pq, nSmooth, smx->pqHead);
      ax = 0.0;
      ay = 0.0;
      az = 0.0;
    }
    /* Step 3: Search neighbors, record pfBall2, pick pin, and smooth pi. */
    smBallSearch(smx, smx->pqHead->fKey, p[pi].r);
    smx->pfBall2[pi] = smx->pqHead->fKey;
    /* Pack fList/pList excluding pqHead and select nearest undone pin. */
    pin = pi;
    nCnt = 0;
    h2 = smx->pqHead->fKey;
    for (pq = smx->pq; pq <= pqLast; ++pq) {
      if (pq == smx->pqHead)
        continue;
      smx->pList[nCnt] = pq->p;
      smx->fList[nCnt++] = pq->fKey;
      if (smx->pfBall2[pq->p] >= 0)
        continue;
      if (pq->fKey < h2) {
        pin = pq->p;
        h2 = pq->fKey;
        ax = pq->ax;
        ay = pq->ay;
        az = pq->az;
      }
    }
    (*fncSmooth)(smx, pi, nCnt, smx->pList, smx->fList);
  }
}

/* Fixed-radius re-smoothing pass invoking fncSmooth on each active particle
 * using its precomputed squared radius smx->pfBall2[pi] via smBallGather.
 * Serial execution; requires smSmooth to have populated smx->pfBall2 first. */
void smReSmooth(SMX smx, void (*fncSmooth)(SMX, int, int, int *, float *)) {
  PARTICLE *p;
  int pi, nSmooth;

  p = smx->kd->p;
  for (pi = 0; pi < smx->kd->nActive; ++pi) {
    if (IMARK == 0)
      continue;
    /*
		 ** Do a Ball Gather at the radius of the most distant particle
		 ** which is smDensity sets in smx->pBall[pi].
		 */
    nSmooth = smBallGather(smx, smx->pfBall2[pi], p[pi].r);
    (*fncSmooth)(smx, pi, nSmooth, smx->pList, smx->fList);
  }
}

/* Gather-form 3D cubic-spline (M4) kernel density estimate for particle pi
 * from nSmooth neighbors in pList with squared distances fList (code
 * length^2). Sets h = 0.5 * sqrt(pfBall2[pi]) so ih2 = 1/h^2 and normalizes
 * by 1 / (pi * h^3), storing density (code mass / length^3) in
 * p[pi].fDensity. Uses p[pj].fMass if DIFFERENT_MASSES else shared kd->fMass. */
void smDensity(SMX smx, int pi, int nSmooth, int *pList, float *fList) {
  float ih2, r2, rs, fDensity;
  int i, pj;

  ih2 = 4.0 / smx->pfBall2[pi];
  fDensity = 0.0;
  for (i = 0; i < nSmooth; ++i) {
    pj = pList[i];
    r2 = fList[i] * ih2;
    rs = 2.0 - sqrt(r2);
    if (r2 < 1.0)
      rs = (1.0 - 0.75 * rs * r2);
    else
      rs = 0.25 * rs * rs * rs;
#ifdef DIFFERENT_MASSES
    fDensity += rs * smx->kd->p[pj].fMass;
#else
    fDensity += rs * smx->kd->fMass;
#endif
  }
  smx->kd->p[pi].fDensity = M_1_PI * sqrt(ih2) * ih2 * fDensity;
}

/* Symmetrized 3D cubic-spline (M4) kernel density accumulation matching
 * smDensity (ih2 = 4 / pfBall2[pi] = 1/h^2, half-weight 0.5 / (pi * h^3)).
 * Adds symmetric contributions (code mass / length^3) to both p[pi].fDensity
 * and each neighbor p[pj].fDensity; callers must zero fDensity before the
 * sweep and visit all active particles before reading densities. */
void smDensitySym(SMX smx, int pi, int nSmooth, int *pList, float *fList) {
  float fNorm, ih2, r2, rs;
  int i, pj;

  ih2 = 4.0 / smx->pfBall2[pi];
  fNorm = 0.5 * M_1_PI * sqrt(ih2) * ih2;
  for (i = 0; i < nSmooth; ++i) {
    pj = pList[i];
    r2 = fList[i] * ih2;
    rs = 2.0 - sqrt(r2);
    if (r2 < 1.0)
      rs = (1.0 - 0.75 * rs * r2);
    else
      rs = 0.25 * rs * rs * rs;
    rs *= fNorm;
#ifdef DIFFERENT_MASSES
    smx->kd->p[pi].fDensity += rs * smx->kd->p[pj].fMass;
    smx->kd->p[pj].fDensity += rs * smx->kd->p[pi].fMass;
#else
    smx->kd->p[pi].fDensity += rs * smx->kd->fMass;
    smx->kd->p[pj].fDensity += rs * smx->kd->fMass;
#endif
  }
}

/* I'm not using the following function, but I left it here in case someone
wants the densities outputted in Tipsy format.  But you're probably better
off just fetching the smooth() program from the HPCC web site... */

void smOutDensity(SMX smx, FILE *fp) {
  int i, iCnt;

  enzo::print(fp, "{}\n", smx->kd->nParticles);
  iCnt = 0;
  for (i = 0; i < smx->kd->nGas; ++i) {
    if (smx->kd->bGas) {
      if (IMARK)
        enzo::print(fp, "{:.8g}\n", smx->kd->p[iCnt].fDensity);
      else
        enzo::print(fp, "0\n");
      ++iCnt;
    } else
      enzo::print(fp, "0\n");
  }
  for (i = 0; i < smx->kd->nDark; ++i) {
    if (smx->kd->bDark) {
      if (IMARK)
        enzo::print(fp, "{:.8g}\n", smx->kd->p[iCnt].fDensity);
      else
        enzo::print(fp, "0\n");
      ++iCnt;
    } else
      enzo::print(fp, "0\n");
  }
  for (i = 0; i < smx->kd->nStar; ++i) {
    if (smx->kd->bStar) {
      if (IMARK)
        enzo::print(fp, "{:.8g}\n", smx->kd->p[iCnt].fDensity);
      else
        enzo::print(fp, "0\n");
      ++iCnt;
    } else
      enzo::print(fp, "0\n");
  }
}
