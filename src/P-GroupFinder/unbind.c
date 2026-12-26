#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "allvars.h"
#include "forcetree.h"
#include "proto.h"

static int groupid;

// Executes two-pass hierarchical gravitational unbinding over the Subfind candidate tree
// (Springel et al. 2001). Assigns every particle a non-background starting ID (groupid >= 2,
// reserving 1 as the unbound background sentinel), unbinds the smaller branch (or both on a
// tie) at each GroupTree split in reverse order via unbind_node, swaps Head/NewHead, then
// re-runs unbind on each surviving subgroup for final self-consistency. Strictly rank-local;
// shares one force_tree allocation across both passes and aborts if invariant ID 1 appears.
void walk_tree_and_unbind(void) {
  int i, j, len, start;
  int *saveptr;

  force_treeallocate(2.0 * NumInGroup + 200);

  for (i = 1; i <= NumInGroup; i++)
    NewHead[i] = 1; /* default group is the background one */

  iindexx(NumInGroup, Head, (unsigned int *)Index);

  for (i = 1, groupid = 2; i <= NumInGroup;) {
    start = i;
    len = 0;
    while (i <= NumInGroup) {
      if (Head[Index[i]] == Head[Index[start]]) {
        i++;
        len++;
      } else
        break;
    }

    for (j = start; j < (start + len); j++)
      NewHead[Index[j]] = groupid; /* sets default group */

    groupid++;
  }

  for (i = 1; i <= NumInGroup; i++) {
    if (NewHead[i] == 1) {
      enzo::print("can't be!\n");
      MPI_Abort(MPI_COMM_WORLD, 66);
      exit(0);
    }
  }

  /* mark_old_subgroups(); 
     unbind(0, -1);  
  */

  if (AnzNodes > 0)
    unbind_node(AnzNodes);

  /* interchange Head and NewHead */

  saveptr = NewHead;
  NewHead = Head;
  Head = saveptr;

  /*** now we check again all groups for self-boundedness */
  /*** let's consider all the subgroups, 
       all particles that have not yet been
       assigned to a group -> backround group (tagged with 1)*/

  iindexx(NumInGroup, Head, (unsigned int *)Node);

  for (i = 2; i <= NumInGroup; i++)
    Next[Node[i - 1]] = Node[i];

  for (i = 1; i <= NumInGroup; i++)
    NewHead[i] = 1; /* default group is the background one */

  for (i = 1; i <= NumInGroup;) {
    start = Node[i];
    len = 0;
    while (i <= NumInGroup) {
      if (Head[Node[i]] == Head[start]) {
        i++;
        len++;
      } else
        break;
    }

    groupid = Head[start];

    if (groupid != 1) {
      unbind(start, len);
    }

    if (groupid == 1) {
      enzo::print("that must be wrong\n");
      MPI_Abort(MPI_COMM_WORLD, 777);
      exit(0);
    }
  }

  /* interchange Head and NewHead */

  saveptr = NewHead;
  NewHead = Head;
  Head = saveptr;

  force_treefree();
}

// Walks GroupTree[k .. 1] in reverse order, calling unbind on the smaller child branch at
// each saddle split (or both branches when leftlen == rightlen) so the larger branch retains
// surviving particles for the subsequent full-group unbinding pass.
void unbind_node(int k) {
  while (k >= 1) {
    if (GroupTree[k].leftlen < GroupTree[k].rightlen) {
      unbind(GroupTree[k].lefthead, GroupTree[k].leftlen);
    } else if (GroupTree[k].rightlen < GroupTree[k].leftlen) {
      unbind(GroupTree[k].righthead, GroupTree[k].rightlen);
    } else {
      unbind(GroupTree[k].righthead, GroupTree[k].rightlen);
      unbind(GroupTree[k].lefthead, GroupTree[k].leftlen);
    }

    k--;
  }
}

int number_of_unbound(int head, int len) {
  int i, p, count;

  for (i = 0, p = head, count = 0; i < len; i++, p = Next[p])
    if (NewHead[p] == 1)
      count++;

  return count;
}

// Iteratively unbinds gravitationally unbound particles from a candidate subgroup rooted at
// head (len particles), or from all NewHead[p] == 1 particles when len == -1.
//
// Physics & stopping criterion:
//   Evaluates softened gravitational potential via Barnes-Hut octree (opening angle Theta),
//   adds P[p].Mass / Epsilon to remove the negative self-potential, scales by G / Time to
//   physical specific potential, centers position on the potential minimum s and velocity on
//   the mean peculiar velocity v, and forms E = Phi + 0.5 * |dv|^2 with Hubble-flow term
//   dv = sqrt(a) * (Vel - v) + H(a) * a * (Pos - s). Drops E > 0 particles up to 0.25 * num
//   per iteration until <= 1% are removed or fewer than DesLinkNgb remain.
//
// Algorithm steps:
//   Step 1: Chain candidate particles through Index[] as a singly linked list.
//   Step 2: Compute mean peculiar velocity, build octree, and evaluate specific potential.
//   Step 3: Find potential minimum, add peculiar + Hubble-flow kinetic energy, and sort E.
//   Step 4: Remove unbound (E > 0) tail up to max_remove_per_step and test convergence.
//   Step 5: Assign NewHead[p] = groupid and advance groupid if num >= DesLinkNgb.
//
// Residency & invariants:
//   Strictly rank-local; caller owns the force_tree allocation. Overwrites Index[],
//   Potential[], Energy[], and SortId[]. Returns 1 if the subgroup survives, 0 otherwise.
int unbind(int head, int len) {
  int i, j, p;
  int first, last = 0, num;
  double s[3], dx[3], v[3], dv[3];
  double minpot;
  int minindex;
  int max_remove_per_step;
  int flag, newnum;
  float sqa, H_of_a;
  void sort2_flt_int(unsigned long n, float arr[], int brr[]);
  float frac;

  sqa = sqrt(Time);

  H_of_a = H0 * sqrt(Omega / (Time * Time * Time) + (1 - Omega - OmegaLambda) / (Time * Time) +
                     OmegaLambda);

  // Step 1: Collect candidate particles into an Index[]-chained singly linked list.

  first = 0;
  num = 0;

  if (len == -1) {
    for (p = 1; p <= NumInGroup; p++) {
      if (NewHead[p] == 1) {
        if (first == 0)
          first = p;
        else
          Index[last] = p;

        last = p;
        num++;
      }
    }
  } else {
    for (i = 0, p = head; i < len; i++, p = Next[p]) {
      if (first == 0)
        first = p;
      else
        Index[last] = p;

      last = p;
      num++;
    }
  }

  do {
    // Step 2: Compute mean velocity, build octree, and evaluate physical specific potential.
    for (i = 0, p = first, s[0] = s[1] = s[2] = v[0] = v[1] = v[2] = 0; i < num;
         i++, p = Index[p]) {
      for (j = 0; j < 3; j++) {
        v[j] += P[p].Vel[j];
      }
    }

    for (j = 0; j < 3; j++) {
      v[j] /= num;
    }

    force_treebuild(first, num, Theta);

    for (i = 0, p = first; i < num; i++, p = Index[p]) {
      force_treeevaluate_potential(&P[p].Pos[0], &Potential[p], Epsilon);

      Potential[p] += P[p].Mass / Epsilon; /* add self-energy */

      Potential[p] *= G / Time;
    }

    for (i = 0, p = minindex = first, minpot = Potential[minindex]; i < num; i++, p = Index[p]) {
      if (Potential[p] < minpot) {
        minpot = Potential[p];
        minindex = p;
      }
    }

    // Step 3: Locate potential minimum, add kinetic + Hubble-flow energy, and sort ascending.
    for (j = 0; j < 3; j++) {
      s[j] = P[minindex].Pos[j]; /* position of minimum potential */
    }

    for (i = 0, p = first; i < num; i++, p = Index[p]) {
      for (j = 0; j < 3; j++) {
        dv[j] = sqa * (P[p].Vel[j] - v[j]);
        dx[j] = Time * (P[p].Pos[j] - s[j]);
        dv[j] += H_of_a * dx[j];
      }

      Potential[p] += 0.5 * (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
    }

    for (i = 1, p = first; i <= num; i++, p = Index[p]) {
      Energy[i] = Potential[p];
      SortId[i] = p;
    }

    sort2_flt_int(num, Energy, SortId);

    // Step 4: Drop unbound (Energy > 0) particles up to 25% per pass and check convergence.
    max_remove_per_step =
        0.25 * num; /* remove at most some fraction of the particles in each iteration */

    /* now omit unbound particles,  but at most max_remove_per_step */

    first = 0;
    newnum = 0;

    for (i = 1; i <= num; i++) {
      if (Energy[i] > 0 && newnum >= (num - max_remove_per_step))
        break;

      p = SortId[i];

      if (first == 0)
        first = p;
      else
        Index[last] = p;

      last = p;
      newnum++;
    }

    if (newnum < num) {
      frac = (num - newnum) / ((float)num);
      if (frac > 0.01 && newnum >= DesLinkNgb)
        flag = 1;
      else
        flag = 0;
    } else
      flag = 0;

    num = newnum;

  } while (flag);

  // Step 5: Commit surviving members to NewHead[] and advance groupid if >= DesLinkNgb.
  if (num >= DesLinkNgb) /* sets the minimum size */
  {
    for (i = 0, p = first; i < num; i++, p = Index[p]) {
      NewHead[p] = groupid;
    }
    groupid++;
  }

  if (num >= DesLinkNgb)
    return 1;

  return 0;
}
