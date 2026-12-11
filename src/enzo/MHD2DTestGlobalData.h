/***********************************************************************
/
/  GLOBAL DATA DECLARATIONS FOR THE 2D MHD TESTS 
/
/   Needed for the Wengen Coliding flow problem to specify inflow boundaries
/
/  written by: Tom Abel
/  date:       Oct 2010
/  modified1:
/
/  PURPOSE:
/    This is global data that pertains only to the Wengen Coliding flow test problem.
/
************************************************************************/

#ifdef DEFINE_STORAGE
# define MHD2DEXTERN
#else /* DEFINE_STORAGE */
# define MHD2DEXTERN extern
#endif /* DEFINE_STORAGE */

/* Smoothing width  */

MHD2DEXTERN Real RampWidth;

MHD2DEXTERN Real LowerDensity;
MHD2DEXTERN Real UpperDensity;
MHD2DEXTERN Real LowerVelocityX;
MHD2DEXTERN Real UpperVelocityX;
MHD2DEXTERN Real LowerVelocityY;
MHD2DEXTERN Real UpperVelocityY;
MHD2DEXTERN Real LowerPressure; 
MHD2DEXTERN Real UpperPressure;
MHD2DEXTERN Real LowerBx; 
MHD2DEXTERN Real UpperBx;
MHD2DEXTERN Real LowerBy;
MHD2DEXTERN Real UpperBy;
MHD2DEXTERN Eint UseColour;
