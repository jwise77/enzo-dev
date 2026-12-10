/***********************************************************************
/
/  GLOBAL DATA DECLARATIONS FOR THE IMPLOSION PROBLEM
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Alexei Kritsuk, December 2004
/
/  PURPOSE:
/    This is global data that pertains only to the Implosion test problem.
/
************************************************************************/

#ifdef DEFINE_STORAGE
# define IMPLOSION_EXTERN
#else /* DEFINE_STORAGE */
# define IMPLOSION_EXTERN extern
#endif /* DEFINE_STORAGE */

/* Density, pressure and velocity of the surrounding state. */

IMPLOSION_EXTERN Real ImplosionDensity;
IMPLOSION_EXTERN Real ImplosionTotalEnergy;

/* Density and pressure of the "diamond" state. */

IMPLOSION_EXTERN Real ImplosionDiamondDensity;
IMPLOSION_EXTERN Real ImplosionDiamondTotalEnergy;

 
