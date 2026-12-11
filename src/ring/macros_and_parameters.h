/***********************************************************************
/
/ MACRO DEFINITIONS AND PARAMETERS
/
************************************************************************/

#include "EnzoTypes.h"
#include "EnzoTraits.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"

using Eint  = enzo::Int;
using Euint = enzo::UInt;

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

#ifndef OLD_HDF5 /* prior to HDF5-1.6.5 */
#define hssize_t hsize_t
#endif
