#ifndef __FOF_FORCETREE_H
#define __FOF_FORCETREE_H

void force_treeallocate(FOFData &D, Eint maxnodes);
void force_treefree(void);
Eint  force_treebuild(FOFData &D, Eint first, Eint len, Real thetamax);
void force_treeevaluate_potential(double *pos, Real *pot, Real epsilon);
void force_setkernel(void);

struct FNODE 
{ 
  Real center[3],len;                /* center and sidelength of treecubes */
  Real mass,oc;                      /* mass and variable for opening criter*/
  Real s[3];                         /* center of mass */
  FNODE *next,*sibling,*father,*suns[8];
  Eint    partind;
};

struct force_t
{
  FNODE	*nodes, *last;
  Eint	 numnodestotal;		/* total number of nodes */
  Real	 xmin[3], xmax[3],len;
  Eint	 N;
  Eint    First;
  Real  knlrad[KERNEL_TABLE+1], knlpot[KERNEL_TABLE+1];
};

#endif
