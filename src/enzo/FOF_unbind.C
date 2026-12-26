#ifdef USE_MPI
#include <mpi.h>
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#include "FOF_allvars.h"
#include "FOF_forcetree.h"
#include "FOF_proto.h"

/************************************************************************/

static int groupid;

/*
 * Walks the SUBFIND merger tree bottom-up/top-down and performs gravitational unbinding
 * on all candidate subhalos in the current parent FOF group.
 *
 * Allocates the Barnes-Hut gravitational force tree (`force_treeallocate`), assigns
 * initial 1-based contiguous group IDs (>= 2 in `D.NewHead`, reserving 1 for unbound
 * background particles), invokes `unbind_node` across `D.GroupTree[AnzNodes..1]`,
 * swaps `Head`/`NewHead`, and runs a final self-boundedness verification pass over all
 * remaining groups before freeing the force tree. Rank-local serial CPU routine.
 */
void walk_tree_and_unbind(FOFData &D) {
  int i, j, len, start;
  int *saveptr;

  force_treeallocate(D, 2 * D.NumInGroup + 200);

  for (i = 1; i <= D.NumInGroup; i++)
    D.NewHead[i] = 1; /* default group is the background one */

  iindexx(D.NumInGroup, D.Head, D.Index);

  for (i = 1, groupid = 2; i <= D.NumInGroup;) {
    start = i;
    len = 0;
    while (i <= D.NumInGroup) {
      if (D.Head[D.Index[i]] == D.Head[D.Index[start]]) {
        i++;
        len++;
      } else
        break;
    }  // ENDWHILE

    for (j = start; j < start + len; j++)
      D.NewHead[D.Index[j]] = groupid; /* sets default group */

    groupid++;
  }  // ENDFOR groups

  for (i = 1; i <= D.NumInGroup; i++)
    if (D.NewHead[i] == 1) {
      ENZO_FAIL("FOF: can't be!\n");
    }

  /* mark_old_subgroups();
     unbind(0, -1);
  */

  if (D.AnzNodes > 0)
    unbind_node(D, D.AnzNodes);

  /* interchange Head and NewHead */

  saveptr = D.NewHead;
  D.NewHead = D.Head;
  D.Head = saveptr;

  /* Re-check all surviving groups for self-boundedness; unassigned particles
     fall back to the background group (tagged with 1). */

  iindexx(D.NumInGroup, D.Head, D.Node);

  for (i = 2; i <= D.NumInGroup; i++)
    D.Next[D.Node[i - 1]] = D.Node[i];

  for (i = 1; i <= D.NumInGroup; i++)
    D.NewHead[i] = 1; /* default group is the background one */

  for (i = 1; i <= D.NumInGroup;) {
    start = D.Node[i];
    len = 0;
    while (i <= D.NumInGroup) {
      if (D.Head[D.Node[i]] == D.Head[start]) {
        i++;
        len++;
      } else
        break;
    }  // ENDWHILE

    groupid = D.Head[start];

    if (groupid != 1)
      unbind(D, start, len);

    if (groupid == 1) {
      ENZO_FAIL("FOF: that must be wrong\n");
    }
  }  // ENDFOR groups

  /* interchange Head and NewHead */

  saveptr = D.NewHead;
  D.NewHead = D.Head;
  D.Head = saveptr;

  force_treefree();
}

/*
 * Iteratively traverses `D.GroupTree[k..1]` from the root merger down, unbinding the
 * smaller child branch first (or both branches when sizes match) so stripped
 * particles cascade into the larger sibling/host before it is unbound.
 */
void unbind_node(FOFData &D, int k) {
  while (k >= 1) {
    if (D.GroupTree[k].leftlen < D.GroupTree[k].rightlen)
      unbind(D, D.GroupTree[k].lefthead, D.GroupTree[k].leftlen);
    else if (D.GroupTree[k].rightlen < D.GroupTree[k].leftlen)
      unbind(D, D.GroupTree[k].righthead, D.GroupTree[k].rightlen);
    else {
      unbind(D, D.GroupTree[k].righthead, D.GroupTree[k].rightlen);
      unbind(D, D.GroupTree[k].lefthead, D.GroupTree[k].leftlen);
    }

    k--;
  }  // ENDWHILE k >= 1
}

int number_of_unbound(FOFData &D, int head, int len) {
  int i, p, count;

  for (i = 0, p = head, count = 0; i < len; i++, p = D.Next[p])
    if (D.NewHead[p] == 1)
      count++;

  return count;
}

/*
 * Iteratively removes gravitationally unbound particles (`E > 0`) from a candidate
 * subhalo and assigns surviving bound cores (`>= D.DesLinkNgb`) a unique `groupid`.
 *
 * Governing physics & units:
 *   Evaluates gravitational potential via the Barnes-Hut tree (`D.Theta`, softening
 *   `D.Epsilon` in comoving kpc, self-potential correction `Mass / Epsilon`, scaled by
 *   `D.G / a` where `a = D.Time`) and computes specific kinetic energy from peculiar
 *   velocity `dv = sqrt(a) * (v - v_bulk) + H(a) * a * (x - x_minpot)` anchored at
 *   the minimum-potential particle `s`. Particles are sorted by specific energy
 *   `E = phi + 0.5 * |dv|^2` and unbound particles (`E > 0`) are stripped in batches of
 *   at most 25% per pass until <= 1% are removed or size drops below `D.DesLinkNgb`.
 *
 * Algorithm steps:
 *   Step 1: Chain candidate particles into `D.Index` (from `NewHead == 1` when
 *           `len == -1`, or `len` entries starting at `head`).
 *   Step 2: Compute bulk velocity `v`, rebuild the force tree on remaining candidates,
 *           evaluate softened potentials, and locate the minimum-potential center `s`.
 *   Step 3: Evaluate specific total energy `E`, sort with `sort2_flt_int`, strip up
 *           to 25% unbound particles per iteration, and test convergence.
 *   Step 4: Tag surviving bound particles (`num >= D.DesLinkNgb`) in `D.NewHead`.
 *
 * Residency: Rank-local serial CPU routine using 1-based `FOFData` work arrays and an
 * initialized Barnes-Hut force tree; returns 1 if the subhalo survives, 0 otherwise.
 */
int unbind(FOFData &D, int head, int len) {
  int i, j, p;
  int first, last, num;
  double s[3], dx[3], v[3], dv[3];
  double minpot;
  int minindex;
  int max_remove_per_step;
  int flag, newnum;
  Real sqa, H_of_a;
  void sort2_flt_int(unsigned long n, Real arr[], int brr[]);
  Real frac;

  sqa = sqrt(D.Time);

  H_of_a = D.H0 * sqrt(D.Omega / (D.Time * D.Time * D.Time) +
                       (1 - D.Omega - D.OmegaLambda) / (D.Time * D.Time) + D.OmegaLambda);

  // Step 1: Chain candidate particles into temporary D.Index linked list.
  first = 0;
  num = 0;

  if (len == -1) {
    for (p = 1; p <= D.NumInGroup; p++) {
      if (D.NewHead[p] == 1) {
        if (first == 0)
          first = p;
        else
          D.Index[last] = p;

        last = p;
        num++;
      }  // ENDIF NewHead[p] == 1
    }  // ENDFOR groups
  }  // ENDIF len == -1
  else {
    for (i = 0, p = head; i < len; i++, p = D.Next[p]) {
      if (first == 0)
        first = p;
      else
        D.Index[last] = p;

      last = p;
      num++;
    }  // ENDFOR
  }  // ENDELSE

  if (num <= 0) {
    return 0;
  }

  do {
    if (num <= 0) {
      break;
    }
    // Step 2: Compute bulk velocity, build force tree, evaluate potentials, and find min.
    for (i = 0, p = first, s[0] = s[1] = s[2] = v[0] = v[1] = v[2] = 0; i < num;
         i++, p = D.Index[p]) {
      for (j = 0; j < 3; j++)
        v[j] += D.P[p].Vel[j];
    }  // ENDFOR

    for (j = 0; j < 3; j++)
      v[j] /= num;

    force_treebuild(D, first, num, D.Theta);

    // Step 3: Evaluate total specific energy (phi + 0.5*|dv|^2) and sort ascending.
    for (i = 0, p = first; i < num; i++, p = D.Index[p]) {
      force_treeevaluate_potential(&D.P[p].Pos[0], &D.Potential[p], D.Epsilon);

      D.Potential[p] += D.P[p].Mass / D.Epsilon; /* add self-energy */

      D.Potential[p] *= D.G / D.Time;
    }  // ENDFOR

    for (i = 0, p = minindex = first, minpot = D.Potential[minindex]; i < num; i++, p = D.Index[p])
      if (D.Potential[p] < minpot) {
        minpot = D.Potential[p];
        minindex = p;
      }  // ENDIF

    for (j = 0; j < 3; j++)
      s[j] = D.P[minindex].Pos[j]; /* position of minimum potential */

    // Step 3: Evaluate total specific energy (phi + 0.5*|dv|^2) and sort ascending.
    for (i = 0, p = first; i < num; i++, p = D.Index[p]) {
      for (j = 0; j < 3; j++) {
        dv[j] = sqa * (D.P[p].Vel[j] - v[j]);
        dx[j] = D.Time * (D.P[p].Pos[j] - s[j]);
        dv[j] += H_of_a * dx[j];
      }

      D.Potential[p] += 0.5 * (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
    }  // ENDFOR

    for (i = 1, p = first; i <= num; i++, p = D.Index[p]) {
      D.Energy[i] = D.Potential[p];
      D.SortId[i] = p;
    }

    sort2_flt_int(num, D.Energy, D.SortId);

    /* Remove at most 25% of particles per iteration to preserve potential stability. */
    max_remove_per_step = 0.25 * num;

    first = 0;
    newnum = 0;

    for (i = 1; i <= num; i++) {
      if (D.Energy[i] > 0 && newnum >= num - max_remove_per_step)
        break;

      p = D.SortId[i];

      if (first == 0)
        first = p;
      else
        D.Index[last] = p;

      last = p;
      newnum++;
    }  // ENDFOR i

    if (newnum < num) {
      frac = (num - newnum) / ((Real)num);
      if (frac > 0.01 && newnum >= D.DesLinkNgb)
        flag = 1;
      else
        flag = 0;
    }  // ENDIF newnum < num
    else
      flag = 0;

    num = newnum;

  } while (flag);

  // Step 4: Tag surviving bound subhalo (`num >= DesLinkNgb`) with a new groupid.
  if (num >= D.DesLinkNgb) { /* sets the minimum size */
    for (i = 0, p = first; i < num; i++, p = D.Index[p])
      D.NewHead[p] = groupid;
    groupid++;
  }  // ENDIF

  if (num >= D.DesLinkNgb)

    return 1;

  return 0;
}
