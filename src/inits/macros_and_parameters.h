/***********************************************************************
/  
/ MACRO DEFINITIONS AND PARAMETERS
/
************************************************************************/

#include "EnzoTypes.h"
#include "EnzoTraits.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"

using enzo::Real;
using Eint  = enzo::Int;
using Euint = enzo::UInt;
using FLOAT = enzo::Real;

/* Modifiable Parameters */

#define MAX_LINE_LENGTH          512

#define VERSION                  2.0  /* current version number */

#define MAX_SPECIES               10

#define MAX_PS_NAMES               2

#define MAX_LEVELS                10 /* Used by AutomaticSubgridGeneration */

#define NO_SHIFT_FOR_LARS

#define MAX_DIMENSION              3  /* don't change this */

#define PARTICLE_TYPE_GAS          0
#define PARTICLE_TYPE_DARK_MATTER  1
#define PARTICLE_TYPE_STAR         2
#define PARTICLE_TYPE_TRACER       3
#define PARTICLE_TYPE_MUST_REFINE  4

/* Fortran name generator */

#if defined(SUN_OLD)
#define FORTRAN_NAME(NAME) NAME/**/_
#endif

#if defined(IRIS4) || defined(CONVEX) || defined(COMPAQ) || defined(SUN) || defined(LINUX) || defined(IA64) || defined(CRAYX1) || defined(XT3)
#define FORTRAN_NAME(NAME) NAME##_
#endif

#if defined(SPP) || defined(SP2)
#define FORTRAN_NAME(NAME) NAME
#endif

/* Standard definitions (well, fairly standard) */

#ifndef NULL
#define NULL      0
#endif

#ifdef FAIL
#undef FAIL
#endif
#define FAIL      0
#define SUCCESS   1

#ifndef FALSE
#define FALSE     0
#define TRUE      1
#endif

/* Not-so standard definitions */

#define HDF_FAIL -1

#define FLOAT_UNDEFINED  -99999.0
#define INT_UNDEFINED    -99999

/* Definitions for FastFourierTransform and related routines */

#define FFT_FORWARD  +1
#define FFT_INVERSE  -1
#define REAL_TO_COMPLEX    0
#define COMPLEX_TO_COMPLEX 1

/* RH debug */

#define RH_D TRUE

/* RH memory trace */

#define RH_M TRUE

/* RH flow trace */

#define RH_F TRUE

#ifndef OLD_HDF5
#  define hssize_t hsize_t
#endif

