#ifndef __FOF_NGBTREE_H
#define __FOF_NGBTREE_H

#include "FOF_allvars.h"

void ngb_treebuild(FOFData &D, Eint Npart);
void ngb_treefree(void);

/* usually maxnodes=2*npart is suffiecient */
void ngb_treeallocate(FOFData &D, Eint npart, Eint maxnodes);

Real ngb_treefind(FOF_particle_data *P, double xyz[3], Eint desngb, Real hguess, 
		   Eint **ngblistback, Real **r2listback);

struct NODE 
{ 
  Real	 center[3], len;	/* center and sidelength of treecubes */
  Real	 xmin[3], xmax[3];
  Eint    count;			/* total # of particles in cell      */
  NODE	*father, *suns[8];
  Eint    first;			/* index of first particle           */
};

struct ngb_t
{
  NODE	*nodes;
  Eint    numnodes;
  Eint    N;
  Eint   *next;			/* Link-List for particle groups */
  Eint   *ngblist, numngb;
  Real *r2list;
  Real	 searchmin[3], searchmax[3];
};

#endif
