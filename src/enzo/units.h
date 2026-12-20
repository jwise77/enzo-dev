/* Define units in CGS */

#ifndef UNITS_DEFINED__
#define UNITS_DEFINED__

#ifdef DEFINE_STORAGE
#define EXTERN
#else /* DEFINE_STORAGE */
#define EXTERN extern
#endif

/* Units of length is centimetres */

EXTERN Real GlobalLengthUnits;

/* Units of mass in grams */

EXTERN double GlobalMassUnits;

/* Units of density in g/cm^3 */

EXTERN Real GlobalDensityUnits;

/* Units of time in seconds */

EXTERN Real GlobalTimeUnits;

#ifdef __cplusplus
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyGetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits,
                      Real *TimeUnits, Real *VelocityUnits, FLOAT Time);
#endif

#endif
