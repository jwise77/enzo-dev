/* foflib.h
   Mark Krumholz, 3/20/00
   Modified by Mark Krumholz, 8/22/00
   Modfiied by Nathan Goldbaum, December 2011, to include in enzo
   Header file to accompany foflib.c */

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

Eint FofVar(Eint, FLOAT *, FLOAT *, Eint *, Eint **);
Eint FofVarList(Eint, FLOAT *, FLOAT *, Eint *, Eint **, Eint ***);
Eint Fof(Eint, FLOAT *, FLOAT, Eint *, Eint **);
Eint FofList(Eint, FLOAT *, FLOAT, Eint *, Eint **, Eint ***);
Eint FofPrune(Eint, Eint, Eint *, Eint **, Eint);
Eint FofListPrune(Eint, Eint, Eint *, Eint **, Eint ***, Eint);
void NearNeighbor(Eint, FLOAT *, Eint, Eint *);
void NearNeighborPartial(Eint, FLOAT *, Eint, Eint, Eint *, Eint *);
void FindNeighbor(Eint, FLOAT *, FLOAT, Eint ***, Eint *);
void FindNeighborPartial(Eint, FLOAT *, Eint, Eint *, FLOAT *, Eint ***, Eint *);
