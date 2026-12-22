/***********************************************************************
/
/  DETERMINES WHETHER THE STAR PARTICLE IS RADIATIVE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

bool Star::IsARadiationSource(FLOAT Time) {
  const bool rule0 = (FeedbackFlag == NO_FEEDBACK || FeedbackFlag == CONT_SUPERNOVA ||
                      FeedbackFlag == MBH_THERMAL || FeedbackFlag == MBH_JETS);
  const bool rule1 = (Time >= BirthTime && Time <= BirthTime + LifeTime && type > 0);
  const bool rule2 =
      ((type == BlackHole || type == MBH) && naccretions > 0 && accretion_rate != NULL)
          ? (accretion_rate[0] > tiny_number)
          : true;
  const bool rule3 = (Mass > tiny_number);
  return rule0 && rule1 && rule2 && rule3;
}
