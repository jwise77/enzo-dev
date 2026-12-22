/***********************************************************************
/
/  CALCULATE FEEDBACK SPHERE PARAMETERS
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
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

bool Star::ApplyFeedbackTrue([[maybe_unused]] Real dt) {
  const bool rule0 = (FeedbackFlag != NO_FEEDBACK);
  const bool rule1 = !(FeedbackFlag == STROEMGREN && RadiativeTransfer);
  return rule0 && rule1;
}
