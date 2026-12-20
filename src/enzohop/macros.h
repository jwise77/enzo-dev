#include "EnzoTypes.h"
#include "EnzoTraits.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"

using PINT = enzo::ParticleID;

#define SIZE_OF_FLOAT sizeof(float)
#define SIZE_OF_INT sizeof(int)
#define MAX_LINE_LENGTH 256

/* return calls */
#define SUCCESS 1
#define FAILURE 0

#define hssize_t hsize_t
