#ifndef __FOF_ALLVARS_H
#define __FOF_ALLVARS_H

/************************************************************************
  CONSTANTS
************************************************************************/

#include "EnzoPhysConstants.h"

#define KERNEL_TABLE 10000
#ifndef PI
#define PI enzo::phys::pi
#endif
#define GRAVITY enzo::phys::GravConst
#define SOLAR_MASS enzo::phys::SolarMass
#define SOLAR_LUM enzo::phys::SolarLuminosity
#define RAD_CONST enzo::phys::rad_const
#define AVOGADRO enzo::phys::avogadro
#define BOLTZMANN enzo::phys::kboltz
#define GAS_CONST enzo::phys::gas_const

#define PLANCK enzo::phys::h_planck
#define CM_PER_MPC enzo::phys::Mpc_cm
#define PROTONMASS enzo::phys::mh
#define ELECTRONMASS enzo::phys::me
#define THOMPSON enzo::phys::sigma_thompson

#define HUBBLE enzo::phys::hubble_100_s /* in h/sec */

#define SEC_PER_MEGAYEAR enzo::phys::Myr_s
#define SEC_PER_YEAR enzo::phys::yr_s

#ifndef __GAMMA_DEFINED_
#define __GAMMA_DEFINED_
#define GAMMA (5.0 / 3)
#define GAMMA_MINUS1 (GAMMA - 1)
#endif

/************************************************************************
   STRUCTURES
************************************************************************/

struct gr_data {
  int Len, Tag;
};

struct FOF_particle_data {
  double Pos[3];
  Real Vel[3];
  char Type;
  PINT ID;
  PINT MinID;
  std::int32_t GrLen;
  Real Mass;
  Real Attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  Real Energy;
  Real Rho;
  PINT PartID;
  std::int32_t slab;
  //int           level;
  //int           GridID;
};

struct id_data {
  PINT ID;
  PINT index;
};

struct idmin_data {
  PINT minID;
  PINT index;
  int len;
};

struct grouptree_data {
  int lefthead, leftlen;
  int righthead, rightlen;
  int left, right;
};

/************************************************************************
  HALO FINDER VARIABLES
  -- Previously everything was global in the standalone version.  Put 
     most variables inside this structure.
*************************************************************************/

struct FOFData {
  double LinkLength;
  int GroupMinLen;
  int MaxPlacement;
  int Grid;

  double RhoCritical0;
  double Time;
  double BoxSize;

  double SearchRadius;

  PINT NumPart; /* total particle number */

  PINT *Nslab, *Nshadow;
  PINT Nlocal, *Noffset;
  PINT Nlocal_in_file;
  PINT *NtoLeft, *NtoRight;

  int Ncontrib, *ContribID, *ContribHead;

  int NLinkAcross;

  double GridExtension, GridCorner[3];
  int ***GridFirst, ***GridLast, ***GridFlag;
  int *GridNext;
  int *Head, *Next; /* for link-lists of groups */
  int *Tail, *Len;
  int Ngroups, NgroupsAll, *NgroupsList;

  int Nx, Ny, Nz;

  gr_data *GroupDat, *GroupDatAll;

  FOF_particle_data *P;
  FOF_particle_data *Pbase;

  /************************* UNITS *************************/

  double UnitLength_in_cm, UnitMass_in_g, UnitVelocity_in_cm_per_s, UnitTime_in_s,
      UnitTime_in_Megayears, UnitDensity_in_cgs, UnitPressure_in_cgs, UnitCoolingRate_in_cgs,
      UnitEnergy_in_cgs, G, Hubble, EnzoMassUnit, EnzoVelocityUnit, EnzoTimeUnit;

  /************************* SUBFIND VARIABLES *************************/

  int DesDensityNgb;
  int DesLinkNgb;
  Real Theta;

  double Omega;
  double OmegaLambda;
  double H0;
  Real Epsilon;

  grouptree_data *GroupTree;

  int NumInGroup;
  int NSubGroups, NSubGroupsAll;

  int AnzNodes;
  int MaxNodes;

  int *Id;
  int *SubGroupLen, *SubGroupTag;
  int *Index;
  int *NewHead;
  int *Node;
  int *SortId;
  Real *Density;
  Real *Potential;
  Real *Energy;

  /* tabulated smoothing kernel */

  double Kernel[KERNEL_TABLE + 1], KernelDer[KERNEL_TABLE + 1], KernelRad[KERNEL_TABLE + 1];
};

#include "FOF_nrutil.h"
#include "FOF_ngbtree.h"

#endif
