/***********************************************************************
/
/  GLOBAL DATA DECLARATIONS FOR THE WAVE POOL PROBLEM
/
/  written by: Greg Bryan
/  date:       February, 1994
/  modified1:
/
/  PURPOSE:
/    This is global data that pertains only to the Wave Pool test problem.
/
************************************************************************/

#ifdef DEFINE_STORAGE
# define WPEXTERN
#else /* DEFINE_STORAGE */
# define WPEXTERN extern
#endif /* DEFINE_STORAGE */

/* Angle of the vector of propogation with respect to the x-axis.  */

WPEXTERN Real WavePoolAngle;

/* Amplitude of the wave, in terms of maximal density perturbation. */

WPEXTERN Real WavePoolAmplitude;

/* Wavelength of one complete wave in problem units. */

WPEXTERN Real WavePoolWavelength;

/* Number of full waves to enter */

WPEXTERN Real WavePoolNumberOfWaves;

/* Density, pressure and initial velocity of the wave pool. */

WPEXTERN Real WavePoolDensity;
WPEXTERN Real WavePoolPressure;
WPEXTERN Real WavePoolVelocity[MAX_DIMENSION];

