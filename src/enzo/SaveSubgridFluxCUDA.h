#ifndef _SAVESUBGRIDFLUX_H_
#define _SAVESUBGRIDFLUX_H_

#include "EnzoTypes.h"
using enzo::Real;

void SaveSubgridFluxCUDA(Real *LeftFlux, Real *RightFlux, Real *Flux,
                         Real *Tmp1, Real *Tmp2,
                         const Eint dimx, const Eint dimy, const Eint dimz,
                         const Eint fistart, const Eint fiend,
                         const Eint fjstart, const Eint fjend,
                         const Eint lface, const Eint rface, const Eint dir);

#endif
