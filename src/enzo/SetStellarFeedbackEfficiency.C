/*------------------------------------------------------------------------
  SET EVOLVING STELLAR MASS THRESHOLD
  By Brian O'Shea

  History:
     23 April 2019 : BWO -- Created

  Note:
     StarFeedbackThermalEfficiencyRamp = 0 is off
     StarFeedbackThermalEfficiencyRamp = 1 is linear evolution of efficiency in time
     StarFeedbackThermalEfficiencyRamp = 2 is linear evolution of efficiency in redshift
     StarFeedbackThermalEfficiencyRamp = 3 is exponential evolution of efficiency in time
     StarFeedbackThermalEfficiencyRamp = 4 is exponential evolution of efficiency in redshift
     StarFeedbackTheramlEfficiencyRamp = 5 is tanh evolution of efficieny in time
     Logically value 6 would be tanh evolution efficienty in redshift but I ain't got time for that.

  If StarFeedbackThermalEfficiencyRamp > 0, all values of the ramp parameters (starting and
  ending times and efficiencies) are set in ReadParameterFile.C, and tests are made there 
  to ensure that the user has set them.

------------------------------------------------------------------------*/

#include <stdlib.h>
#include <stdio.h>
#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "StarParticleData.h"

void my_exit(int status);

// Updates global StarEnergyToThermalFeedback (dimensionless fraction of m_star c^2)
// at code time when StarFeedbackThermalEfficiencyRamp is 1..5. Modes 1/3/5 evolve in
// code time (linear, log10-exponential, or stretched tanh across [-3, +3]); modes 2/4
// convert comoving time to redshift via CosmologyComputeExpansionFactor and evolve
// linearly or exponentially in z, clamping outside [StartTime, EndTime].
int SetStellarFeedbackEfficiency(FLOAT time) {
  FLOAT a, dadt, redshift = 0.0;
  FLOAT fb_avg, tdiff;  // for option 5 to make the code more legible
  Real early_fbeff, late_fbeff, current_fbeff, float_time = 0.0, float_redshift = 0.0;

  /* Return if not used */
  if (StarFeedbackThermalEfficiencyRamp == 0)
    return SUCCESS;

  /* Calculate redshift */
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(time, &a, &dadt);
    redshift = (1 + InitialRedshift) / a - 1;
  }

  /* recast redshift and time to be the same precision as everything else; only important if
     the two different floating-point precisions are different. */
  float_redshift = (Real)redshift;
  float_time = (Real)time;

  if (StarFeedbackThermalEfficiencyRamp == 1 || StarFeedbackThermalEfficiencyRamp == 3 ||
      StarFeedbackThermalEfficiencyRamp == 5) {  // interpolation in time

    /* Set early and late efficiencies in linear or log */
    if (StarFeedbackThermalEfficiencyRamp == 1) {
      early_fbeff = StarFeedbackThermalEfficiencyRampStartValue;
      late_fbeff = StarFeedbackThermalEfficiencyRampEndValue;
    } else {
      early_fbeff = log10(StarFeedbackThermalEfficiencyRampStartValue);
      late_fbeff = log10(StarFeedbackThermalEfficiencyRampEndValue);
    }

    // Clamp outside [StartTime, EndTime] or interpolate in code time.
    if (float_time <= StarFeedbackThermalEfficiencyRampStartTime) {
      current_fbeff = early_fbeff;
    } else if (float_time >= StarFeedbackThermalEfficiencyRampEndTime) {
      current_fbeff = late_fbeff;
    } else if (StarFeedbackThermalEfficiencyRamp <
               5) {  // linearly interpolate between start and end
      current_fbeff = early_fbeff + (float_time - StarFeedbackThermalEfficiencyRampStartTime) *
                                        (late_fbeff - early_fbeff) /
                                        (StarFeedbackThermalEfficiencyRampEndTime -
                                         StarFeedbackThermalEfficiencyRampStartTime);
    } else {  // tanh party time. Stretched using x=+/-3 as the start and end of the transition
      fb_avg = (late_fbeff - early_fbeff) / 2;
      tdiff =
          (StarFeedbackThermalEfficiencyRampEndTime - StarFeedbackThermalEfficiencyRampStartTime);
      current_fbeff =
          early_fbeff + fb_avg +
          fb_avg * tanh(6 / tdiff *
                        (float_time - tdiff / 2 + StarFeedbackThermalEfficiencyRampStartTime));
    }

    /* set StarEnergyToThermalFeedback correctly */
    if (StarFeedbackThermalEfficiencyRamp == 1) {
      StarEnergyToThermalFeedback = current_fbeff;
    } else {
      StarEnergyToThermalFeedback = enzo::pow(10.0, current_fbeff);
    }

  } else if (StarFeedbackThermalEfficiencyRamp == 2 ||
             StarFeedbackThermalEfficiencyRamp == 4) {  // interpolation in redshift

    /* set early and late efficiencies in linear or log */
    if (StarFeedbackThermalEfficiencyRamp == 2) {  // linear in redshift
      early_fbeff = StarFeedbackThermalEfficiencyRampStartValue;
      late_fbeff = StarFeedbackThermalEfficiencyRampEndValue;
    } else {  // exponential in redshift
      early_fbeff = log10(StarFeedbackThermalEfficiencyRampStartValue);
      late_fbeff = log10(StarFeedbackThermalEfficiencyRampEndValue);
    }

    // Clamp outside [StartTime, EndTime] or interpolate in descending redshift.
    if (float_redshift >= StarFeedbackThermalEfficiencyRampStartTime) {
      current_fbeff = early_fbeff;
    } else if (float_redshift <= StarFeedbackThermalEfficiencyRampEndTime) {
      current_fbeff = late_fbeff;
    } else {  // otherwise, linearly interpolate between start and end
      current_fbeff = early_fbeff + (float_redshift - StarFeedbackThermalEfficiencyRampStartTime) *
                                        (late_fbeff - early_fbeff) /
                                        (StarFeedbackThermalEfficiencyRampEndTime -
                                         StarFeedbackThermalEfficiencyRampStartTime);
    }

    /* set StarEnergyToThermalFeedback correctly */
    if (StarFeedbackThermalEfficiencyRamp == 2) {
      StarEnergyToThermalFeedback = current_fbeff;
    } else {
      StarEnergyToThermalFeedback = enzo::pow(10.0, current_fbeff);
    }

  } else {  // user has made a poor choice
    enzo::print(
        stderr,
        "SetStellarFeedbackEfficiency:  StarFeedbackThermalEfficiencyRamp improperly set!\n");
    my_exit(EXIT_FAILURE);
  }

  if (debug) {
    enzo::print(
        "SetStellarFeedbackEfficiency:  StarEnergyToThermalFeedback set to {:f} at time {:f} "
        "(redshift {:f})\n",
        StarEnergyToThermalFeedback, time, redshift);
  }

  return SUCCESS;
}
