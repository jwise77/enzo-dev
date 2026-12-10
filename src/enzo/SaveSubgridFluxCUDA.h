#ifndef _SAVESUBGRIDFLUX_H_
#define _SAVESUBGRIDFLUX_H_

#include "EnzoTypes.h"
using enzo::Real;

void SaveSubgridFluxCUDA(Real *LeftFlux, Real *RightFlux, Real *Flux,
                         Real *Tmp1, Real *Tmp2,
                         const int dimx, const int dimy, const int dimz,
                         const int fistart, const int fiend,
                         const int fjstart, const int fjend,
                         const int lface, const int rface, const int dir);

#endif
