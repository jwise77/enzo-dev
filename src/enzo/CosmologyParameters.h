/* Cosmology Parameters */

#ifdef DEFINE_STORAGE
#define EXTERN
#else /* DEFINE_STORAGE */
#define EXTERN extern
#endif

/* The Hubble constant at z=0 (now) in units of 100 km/s/Mpc. */

EXTERN Real HubbleConstantNow;

/* The value of Omega due to non-relativistic particles at z=0. */

EXTERN Real OmegaMatterNow;

/* The value of Omega due to non-relativistic collisionless particles at z=0. */

EXTERN Real OmegaDarkMatterNow;

/* The value of Omega due to lamba (the cosmological constant) at z=0. */

EXTERN Real OmegaLambdaNow;

/* The value of Omega due to relativistic particles at z=0.
   rad = photon + neutrino; neutrinos are considered relativistic here.
   At z>~100, all neutrinos are close to relativistic, and later their
   impact on the Friedmann equation diminishes.                         */

EXTERN Real OmegaRadiationNow;

/* The comoving size of the simulation box (along the x-dir) in h^{-1} Mpc. */

EXTERN Real ComovingBoxSize;

/* The maximum allowed fractional increase of the expansion. */

EXTERN Real MaxExpansionRate;

/* The time in code units at the initial redshift. */

EXTERN FLOAT InitialTimeInCodeUnits;

/* The initial redshift. */

EXTERN FLOAT InitialRedshift;

/* The final redshift. */

EXTERN FLOAT FinalRedshift;

/* Redshift output information: */

EXTERN FLOAT CosmologyOutputRedshift[MAX_NUMBER_OF_OUTPUT_REDSHIFTS];
EXTERN char *CosmologyOutputRedshiftName[MAX_NUMBER_OF_OUTPUT_REDSHIFTS];
EXTERN FLOAT CosmologyOutputRedshiftTime[MAX_NUMBER_OF_OUTPUT_REDSHIFTS];

/* Tabulated a(t). */

EXTERN Eint CosmologyTableNumberOfBins;
EXTERN FLOAT CosmologyTableLogaInitial;
EXTERN FLOAT CosmologyTableLogaFinal;
EXTERN FLOAT *CosmologyTableLoga;
EXTERN FLOAT *CosmologyTableLogt;
EXTERN Eint CosmologyTableLogtIndex;

#if defined(__cplusplus) && !defined(ENZO_COSMOLOGY_PROTOS_DEFINED_)
#define ENZO_COSMOLOGY_PROTOS_DEFINED_
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
#endif
