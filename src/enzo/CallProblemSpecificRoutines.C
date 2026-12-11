
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

//variables  for RandomForcing

Eint CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, Eint GridNum,
                                 Real *norm, Real TopGridTimeStep, Eint level,
                                 Eint LevelCycleCount[]) {
  /* Add RandomForcing fields to velocities after the copying of current
     fields to old. I also update the total energy accordingly here.
     It makes no sense to force on the very first time step. */

  if (MetaData->CycleNumber > 0)
    ThisGrid->GridData->AddRandomForcing(norm, TopGridTimeStep);

  //dcc cut stop Forcing

  if (ProblemType == 24)
    ThisGrid->GridData->SphericalInfallGetProfile(level, 1);
  if (ProblemType == 30)
    ThisGrid->GridData->AnalyzeTrackPeaks(level, 0);
  if (ProblemType == 27 && debug) {
    if (ThisGrid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Real AM[3], MeanVelocity[3], DMVelocity[3];
      FLOAT Center[] = {0, 0, 0}, CenterOfMass[3], DMCofM[3];
      ThisGrid->GridData->CalculateAngularMomentum(Center, AM, MeanVelocity, DMVelocity,
                                                   CenterOfMass, DMCofM);
      enzo::print(stdout,
                  "level = {} {} {}  Vel {:f} {:f} {:f}  DMVel {:f} {:f} {:f}  CofM {:f} {:f} {:f} "
                  " DMCofM {:f} {:f} {:f}\n",
                  level, LevelCycleCount[level], GridNum, MeanVelocity[0], MeanVelocity[1],
                  MeanVelocity[2], DMVelocity[0], DMVelocity[1], DMVelocity[2], -CenterOfMass[0],
                  -CenterOfMass[1], -CenterOfMass[2], DMCofM[0], DMCofM[1], DMCofM[2]);
    }
    if (StellarWindSpeed > 0)
      ThisGrid->GridData->AddStellarWind();
  }

  /* Solve analytical free-fall */
  if (ProblemType == 63) {
    ThisGrid->GridData->SolveOneZoneFreefall();
  }

  /* Add radio-mode jet feedback */
  if (ClusterSMBHFeedback == TRUE)
    ThisGrid->GridData->ClusterSMBHFeedback(level);
  /* Add Feedback from evolved stars */
  if (OldStarFeedbackAlpha > 0.0)
    ThisGrid->GridData->OldStarFeedback();

  return SUCCESS;
}
