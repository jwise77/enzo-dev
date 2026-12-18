#include "EnzoTypes.h"
#include "EnzoTraits.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "EnzoPhysConstants.h"

using PINT = enzo::ParticleID;

#include "nrsrc/nrutil.h"
#include "ngbtree.h"

#define KERNEL_TABLE 10000
#define PI enzo::phys::pi
#define GRAVITY enzo::phys::GravConst
#define SOLAR_MASS enzo::phys::SolarMass
#define SOLAR_LUM enzo::phys::SolarLuminosity
#define RAD_CONST enzo::phys::rad_const
#define AVOGADRO enzo::phys::avogadro
#define BOLTZMANN enzo::phys::kboltz
#define GAS_CONST enzo::phys::gas_const
#define C enzo::phys::clight
#define PLANCK enzo::phys::h_planck
#define CM_PER_MPC enzo::phys::Mpc_cm
#define PROTONMASS enzo::phys::mh
#define ELECTRONMASS enzo::phys::me
#define THOMPSON enzo::phys::sigma_thompson

#define HUBBLE enzo::phys::hubble_100_s /* in h/sec */

#define SEC_PER_MEGAYEAR enzo::phys::Myr_s
#define SEC_PER_YEAR enzo::phys::yr_s

#define GAMMA (5.0 / 3)
#define GAMMA_MINUS1 (GAMMA - 1)

#define GADGET 0
#define ENZO 1

extern int ThisTask, NTask, CycleNumber;

extern double Time;
extern double RhoCritical0;
extern double BoxSize;
extern double leftEdge[3], rightEdge[3];

extern double SearchRadius;

extern PINT NumPart; /* total particle number */
extern int *NpartInGrids;

extern int *Nslab, *Nshadow;
extern int Nlocal, *Noffset;
extern int Nlocal_in_file;
extern int *NtoLeft, *NtoRight;
extern int *Nslab_local, *NtoLeft_local, *NtoRight_local;

extern int Ncontrib, *ContribID, *ContribHead;

extern int NLinkAccross;

extern double GridExtension, GridCorner[3];
extern int ***GridFirst, ***GridLast, ***GridFlag;
extern int *GridNext;
extern int *Head, *Next; /* for link-lists of groups */
extern int *Tail, *Len;
extern int Ngroups, NgroupsAll, *NgroupsList;

extern struct gr_data {
  int Len, Tag;
} *GroupDat, *GroupDatAll;

extern int Nx, Ny, Nz;
extern int ParticleTypeInFile;

/* Quantities for all particles */

extern struct particle_data {
  double Pos[3];
  float Vel[3];
  int Type;
  PINT ID;
  PINT MinID;
  int GrLen;
  float Mass;
  float Mfs, Mclouds, Sfr;
  float Energy;
  float Rho;
  PINT PartID;
  int slab;
} *P, *Pbuf_local;

struct id_data {
  PINT ID;
  PINT index;
};

struct idmin_data {
  PINT minID;
  PINT index;
  int len;
};

extern double UnitLength_in_cm, UnitMass_in_g, UnitVelocity_in_cm_per_s, UnitTime_in_s,
    UnitTime_in_Megayears, UnitDensity_in_cgs, UnitPressure_in_cgs, UnitCoolingRate_in_cgs,
    UnitEnergy_in_cgs, G, Hubble, EnzoMassUnit, EnzoVelocityUnit, EnzoTimeUnit;

/* ----------------------------------------------------------
 *
 *  Variables for subfind
 *
 */

extern int DesDensityNgb;
extern int DesLinkNgb;
extern float Theta;

extern double Omega;
extern double OmegaLambda;
extern double H0;
extern float Epsilon;

extern struct grouptree_data {
  int lefthead, leftlen;
  int righthead, rightlen;
  int left, right;
} *GroupTree;

extern int NumInGroup;
extern int NSubGroups, NSubGroupsAll;

extern int AnzNodes;
extern int MaxNodes;

extern int *Id;
extern int *SubGroupLen, *SubGroupTag;
extern int *GroupTag, *NextFinal;
extern int *Index;
extern int *NewHead;
extern int *Node;
extern int *SortId;
extern float *Density;
extern float *Potential;
extern float *Energy;

/* tabulated smoothing kernel */

extern double Kernel[KERNEL_TABLE + 1], KernelDer[KERNEL_TABLE + 1], KernelRad[KERNEL_TABLE + 1];
