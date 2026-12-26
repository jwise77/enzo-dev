/***********************************************************************
/
/ Calculate the SED energy bins for POPIII & SMS particles based on particle
/ mass and age
/ Author: John Regan
/ Date: Mid 2017
/
************************************************************************/
#include "ActiveParticle_SmartStar.h"
#include "phys_constants.h"
#include "EnzoSubgridKernels.h"
#include "StarTypeDescriptors.h"

Real SMSEnergyBins[NUMRADIATIONBINS] = {2.0, 12.8, 14.0, 25.0, 200.0};
Real SMSSEDFracBins[NUMRADIATIONBINS] = {0.9992, 0.0008, 0.0, 0.0, 0.0};
Real BHEnergyBins[NUMRADIATIONBINS] = {2.0, 12.8, 19.1, 217.3, 5190.0};
#define RAMPAGE 1e5
#define STELLAR 0
/* BHArray is the photonspersecond, IR Radiation, LW Radiation, Ionising Radiation, Soft X-ray, Hard X-ray */
/* 
 * The array covers black hole masses from 1 Msolar to 1e9 Msolar 
 * and accretion rates from 1e-6 to 1e3 Msolar/yr 
 */
double BHArray[100][6] = {
    {8.536889e+47, 1.444555e-04, 3.879133e-05, 2.669210e-03, 1.796218e-01, 7.815097e-01},
    {6.886130e+48, 4.986472e-05, 1.346838e-05, 9.516688e-04, 1.563754e-01, 7.995463e-01},
    {5.960135e+49, 1.890098e-05, 5.121741e-06, 3.673078e-04, 1.541222e-01, 7.943261e-01},
    {5.303473e+50, 7.825415e-06, 2.124380e-06, 1.536224e-04, 1.622892e-01, 7.764801e-01},
    {4.794634e+51, 3.611429e-06, 9.814051e-07, 7.130109e-05, 1.749921e-01, 7.494527e-01},
    {4.446445e+52, 1.970246e-06, 5.357218e-07, 3.902338e-05, 1.868796e-01, 7.186502e-01},
    {4.251238e+53, 1.315918e-06, 3.579219e-07, 2.611038e-05, 1.947393e-01, 6.941544e-01},
    {4.151599e+54, 1.035488e-06, 2.816977e-07, 2.056684e-05, 1.991070e-01, 6.790028e-01},
    {4.100720e+55, 9.039782e-07, 2.459464e-07, 1.796498e-05, 2.014349e-01, 6.704891e-01},
    {4.074003e+56, 8.377752e-07, 2.279476e-07, 1.665463e-05, 2.026844e-01, 6.658005e-01},
    {1.984489e+48, 1.464404e-03, 3.819372e-04, 2.300907e-02, 3.401724e-01, 5.979580e-01},
    {1.213797e+49, 4.550169e-04, 1.209228e-04, 7.934018e-03, 2.403197e-01, 7.184667e-01},
    {8.536889e+49, 1.444555e-04, 3.879133e-05, 2.669210e-03, 1.796218e-01, 7.815097e-01},
    {6.886130e+50, 4.986472e-05, 1.346838e-05, 9.516688e-04, 1.563754e-01, 7.995463e-01},
    {5.960135e+51, 1.890098e-05, 5.121741e-06, 3.673078e-04, 1.541222e-01, 7.943261e-01},
    {5.303473e+52, 7.825415e-06, 2.124380e-06, 1.536224e-04, 1.622892e-01, 7.764801e-01},
    {4.794634e+53, 3.611429e-06, 9.814051e-07, 7.130109e-05, 1.749921e-01, 7.494527e-01},
    {4.446445e+54, 1.970246e-06, 5.357218e-07, 3.902338e-05, 1.868796e-01, 7.186502e-01},
    {4.251238e+55, 1.315918e-06, 3.579219e-07, 2.611038e-05, 1.947393e-01, 6.941544e-01},
    {4.151599e+56, 1.035488e-06, 2.816977e-07, 2.056684e-05, 1.991070e-01, 6.790028e-01},
    {5.966964e+48, 1.353020e-02, 3.202910e-03, 1.284992e-01, 5.197274e-01, 2.700725e-01},
    {3.416695e+49, 4.562143e-03, 1.149944e-03, 5.953758e-02, 4.466020e-01, 4.399171e-01},
    {1.984489e+50, 1.464404e-03, 3.819372e-04, 2.300907e-02, 3.401724e-01, 5.979580e-01},
    {1.213797e+51, 4.550169e-04, 1.209228e-04, 7.934018e-03, 2.403197e-01, 7.184667e-01},
    {8.536889e+51, 1.444555e-04, 3.879133e-05, 2.669210e-03, 1.796218e-01, 7.815097e-01},
    {6.886130e+52, 4.986472e-05, 1.346838e-05, 9.516688e-04, 1.563754e-01, 7.995463e-01},
    {5.960135e+53, 1.890098e-05, 5.121741e-06, 3.673078e-04, 1.541222e-01, 7.943261e-01},
    {5.303473e+54, 7.825415e-06, 2.124380e-06, 1.536224e-04, 1.622892e-01, 7.764801e-01},
    {4.794634e+55, 3.611429e-06, 9.814051e-07, 7.130109e-05, 1.749921e-01, 7.494527e-01},
    {4.446445e+56, 1.970246e-06, 5.357218e-07, 3.902338e-05, 1.868796e-01, 7.186502e-01},
    {1.855450e+49, 9.198589e-02, 1.572652e-02, 2.954364e-01, 4.654125e-01, 3.036475e-02},
    {1.050058e+50, 3.734607e-02, 7.870513e-03, 2.185504e-01, 5.319855e-01, 1.209364e-01},
    {5.966964e+50, 1.353020e-02, 3.202910e-03, 1.284992e-01, 5.197274e-01, 2.700725e-01},
    {3.416695e+51, 4.562143e-03, 1.149944e-03, 5.953758e-02, 4.466020e-01, 4.399171e-01},
    {1.984489e+52, 1.464404e-03, 3.819372e-04, 2.300907e-02, 3.401724e-01, 5.979580e-01},
    {1.213797e+53, 4.550169e-04, 1.209228e-04, 7.934018e-03, 2.403197e-01, 7.184667e-01},
    {8.536889e+53, 1.444555e-04, 3.879133e-05, 2.669210e-03, 1.796218e-01, 7.815097e-01},
    {6.886130e+54, 4.986472e-05, 1.346838e-05, 9.516688e-04, 1.563754e-01, 7.995463e-01},
    {5.960135e+55, 1.890098e-05, 5.121741e-06, 3.673078e-04, 1.541222e-01, 7.943261e-01},
    {5.303473e+56, 7.825415e-06, 2.124380e-06, 1.536224e-04, 1.622892e-01, 7.764801e-01},
    {5.799910e+49, 3.298557e-01, 2.808534e-02, 3.445588e-01, 1.643551e-01, 8.516466e-04},
    {3.283307e+50, 1.915271e-01, 2.361579e-02, 3.387841e-01, 3.232404e-01, 3.448759e-03},
    {1.855450e+51, 9.198589e-02, 1.572652e-02, 2.954364e-01, 4.654125e-01, 3.036475e-02},
    {1.050058e+52, 3.734607e-02, 7.870513e-03, 2.185504e-01, 5.319855e-01, 1.209364e-01},
    {5.966964e+52, 1.353020e-02, 3.202910e-03, 1.284992e-01, 5.197274e-01, 2.700725e-01},
    {3.416695e+53, 4.562143e-03, 1.149944e-03, 5.953758e-02, 4.466020e-01, 4.399171e-01},
    {1.984489e+54, 1.464404e-03, 3.819372e-04, 2.300907e-02, 3.401724e-01, 5.979580e-01},
    {1.213797e+55, 4.550169e-04, 1.209228e-04, 7.934018e-03, 2.403197e-01, 7.184667e-01},
    {8.536889e+55, 1.444555e-04, 3.879133e-05, 2.669210e-03, 1.796218e-01, 7.815097e-01},
    {6.886130e+56, 4.986472e-05, 1.346838e-05, 9.516688e-04, 1.563754e-01, 7.995463e-01},
    {1.746463e+50, 6.558310e-01, 2.931956e-02, 1.960125e-01, 6.487986e-03, 2.781257e-04},
    {1.016622e+51, 4.899245e-01, 3.021142e-02, 2.987737e-01, 5.118229e-02, 4.777958e-04},
    {5.799910e+51, 3.298557e-01, 2.808534e-02, 3.445588e-01, 1.643551e-01, 8.516466e-04},
    {3.283307e+52, 1.915271e-01, 2.361579e-02, 3.387841e-01, 3.232404e-01, 3.448759e-03},
    {1.855450e+53, 9.198589e-02, 1.572652e-02, 2.954364e-01, 4.654125e-01, 3.036475e-02},
    {1.050058e+54, 3.734607e-02, 7.870513e-03, 2.185504e-01, 5.319855e-01, 1.209364e-01},
    {5.966964e+54, 1.353020e-02, 3.202910e-03, 1.284992e-01, 5.197274e-01, 2.700725e-01},
    {3.416695e+55, 4.562143e-03, 1.149944e-03, 5.953758e-02, 4.466020e-01, 4.399171e-01},
    {1.984489e+56, 1.464404e-03, 3.819372e-04, 2.300907e-02, 3.401724e-01, 5.979580e-01},
    {1.213797e+57, 4.550169e-04, 1.209228e-04, 7.934018e-03, 2.403197e-01, 7.184667e-01},
    {4.503815e+50, 9.186506e-01, 1.054325e-02, 1.742493e-02, 1.826442e-04, 1.078499e-04},
    {2.883229e+51, 8.072469e-01, 2.280500e-02, 8.348202e-02, 4.014262e-04, 1.684695e-04},
    {1.746463e+52, 6.558310e-01, 2.931956e-02, 1.960125e-01, 6.487986e-03, 2.781257e-04},
    {1.016622e+53, 4.899245e-01, 3.021142e-02, 2.987737e-01, 5.118229e-02, 4.777958e-04},
    {5.799910e+53, 3.298557e-01, 2.808534e-02, 3.445588e-01, 1.643551e-01, 8.516466e-04},
    {3.283307e+54, 1.915271e-01, 2.361579e-02, 3.387841e-01, 3.232404e-01, 3.448759e-03},
    {1.855450e+55, 9.198589e-02, 1.572652e-02, 2.954364e-01, 4.654125e-01, 3.036475e-02},
    {1.050058e+56, 3.734607e-02, 7.870513e-03, 2.185504e-01, 5.319855e-01, 1.209364e-01},
    {5.966964e+56, 1.353020e-02, 3.202910e-03, 1.284992e-01, 5.197274e-01, 2.700725e-01},
    {3.416695e+57, 4.562143e-03, 1.149944e-03, 5.953758e-02, 4.466020e-01, 4.399171e-01},
    {9.418773e+50, 9.943227e-01, 2.228705e-05, 2.769577e-06, 8.729875e-05, 5.157107e-05},
    {6.675205e+51, 9.739611e-01, 1.522367e-03, 8.618425e-04, 1.231793e-04, 7.276722e-05},
    {4.503815e+52, 9.186506e-01, 1.054325e-02, 1.742493e-02, 1.826442e-04, 1.078499e-04},
    {2.883229e+53, 8.072469e-01, 2.280500e-02, 8.348202e-02, 4.014262e-04, 1.684695e-04},
    {1.746463e+54, 6.558310e-01, 2.931956e-02, 1.960125e-01, 6.487986e-03, 2.781257e-04},
    {1.016622e+55, 4.899245e-01, 3.021142e-02, 2.987737e-01, 5.118229e-02, 4.777958e-04},
    {5.799910e+55, 3.298557e-01, 2.808534e-02, 3.445588e-01, 1.643551e-01, 8.516466e-04},
    {3.283307e+56, 1.915271e-01, 2.361579e-02, 3.387841e-01, 3.232404e-01, 3.448759e-03},
    {1.855450e+57, 9.198589e-02, 1.572652e-02, 2.954364e-01, 4.654125e-01, 3.036475e-02},
    {1.050058e+58, 3.734607e-02, 7.870513e-03, 2.185504e-01, 5.319855e-01, 1.209364e-01},
    {1.576133e+51, 9.999111e-01, 1.828011e-16, 3.751418e-20, 5.216863e-05, 3.081822e-05},
    {1.257048e+52, 9.996359e-01, 2.584732e-09, 2.590961e-11, 6.541093e-05, 3.864101e-05},
    {9.418773e+52, 9.943227e-01, 2.228705e-05, 2.769577e-06, 8.729875e-05, 5.157107e-05},
    {6.675205e+53, 9.739611e-01, 1.522367e-03, 8.618425e-04, 1.231793e-04, 7.276722e-05},
    {4.503815e+54, 9.186506e-01, 1.054325e-02, 1.742493e-02, 1.826442e-04, 1.078499e-04},
    {2.883229e+55, 8.072469e-01, 2.280500e-02, 8.348202e-02, 4.014262e-04, 1.684695e-04},
    {1.746463e+56, 6.558310e-01, 2.931956e-02, 1.960125e-01, 6.487986e-03, 2.781257e-04},
    {1.016622e+57, 4.899245e-01, 3.021142e-02, 2.987737e-01, 5.118229e-02, 4.777958e-04},
    {5.799910e+57, 3.298557e-01, 2.808534e-02, 3.445588e-01, 1.643551e-01, 8.516466e-04},
    {3.283307e+58, 1.915271e-01, 2.361579e-02, 3.387841e-01, 3.232404e-01, 3.448759e-03},
    {2.059903e+51, 9.999323e-01, 4.256455e-53, 3.174986e-65, 3.991679e-05, 2.358054e-05},
    {1.853253e+52, 9.999247e-01, 1.737968e-29, 3.372028e-36, 4.436777e-05, 2.620992e-05},
    {1.576133e+53, 9.999111e-01, 1.828011e-16, 3.751418e-20, 5.216863e-05, 3.081822e-05},
    {1.257048e+54, 9.996359e-01, 2.584732e-09, 2.590961e-11, 6.541093e-05, 3.864101e-05},
    {9.418773e+54, 9.943227e-01, 2.228705e-05, 2.769577e-06, 8.729875e-05, 5.157107e-05},
    {6.675205e+55, 9.739611e-01, 1.522367e-03, 8.618425e-04, 1.231793e-04, 7.276722e-05},
    {4.503815e+56, 9.186506e-01, 1.054325e-02, 1.742493e-02, 1.826442e-04, 1.078499e-04},
    {2.883229e+57, 8.072469e-01, 2.280500e-02, 8.348202e-02, 4.014262e-04, 1.684695e-04},
    {1.746463e+58, 6.558310e-01, 2.931956e-02, 1.960125e-01, 6.487986e-03, 2.781257e-04},
    {1.016622e+59, 4.899245e-01, 3.021142e-02, 2.987737e-01, 5.118229e-02, 4.777958e-04}};

static int CalculateArrayIndex(Real Mass, Real AccRate);
extern "C" void FORTRAN_NAME(stellar)(Real *smdot, Real *dt_enzo, Real *slum, Real *rad);

/*
 * ActiveParticleType_SmartStar::DetermineSEDParameters
 *
 * Purpose & pipeline role:
 *   Computes the 5-bin radiation energy boundaries (`RadiationEnergyBins` in
 *   eV), normalized SED bin fractions (`RadiationSED`), and specific photon
 *   luminosity (`LuminosityPerSolarMass` in photons s^-1 Msun^-1) for a
 *   SmartStar active particle at simulation `Time` and cell width `dx` (code
 *   units).
 *
 * Physical models & references:
 *   - `STELLAR` build mode: evaluates protostellar luminosity via Fortran
 *     `stellar` using physical accretion rate and timestep.
 *   - `POPIII`: interpolates Schaerer (2002) Table 4 ionizing (`HI`, `HeI`,
 *     `HeII`) and Lyman-Werner (`LW`) photon rates via
 *     `ComputePopIIISchaererRatesForMass`.
 *   - `POPII`: scales `StarClusterIonizingLuminosity` with fixed `LW`/`HeI`/
 *     `HeII` energy ratios.
 *   - `SMS`: assigns a 6000 K blackbody SED (`SMSEnergyBins`/`SMSSEDFracBins`)
 *     at `1.4e51 / 500` photons s^-1 Msun^-1.
 *   - `BH`: indexes a 10x10 multi-color disk + power-law corona table
 *     (`BHArray`) over `[1, 1e9] Msun` and `[1e-6, 1e3] Msun/yr`, applying
 *     optional super-Eddington Madau (1988) clamping (`MadauFit`) and linear /
 *     inverse-square temporal ramping (`RAMPAGE = 1e5` yr).
 *
 * Algorithm steps:
 *   Step 1: Zero SED outputs if radiative feedback is disabled; otherwise convert
 *           particle mass to `Msun` at `Time`.
 *   Step 2: Populate SED bins and `LuminosityPerSolarMass` for `POPIII`, `POPII`,
 *           or `SMS`.
 *   Step 3: For `BH`, look up `BHArray`, apply optional super-Eddington and
 *           startup/low-accretion ramping, and assign `BHEnergyBins`.
 *
 * Unit invariants:
 *   `ReturnMass()` and `CurrentAccretionRate()` are converted from code units
 *   using `DensityUnits * LengthUnits^3` (`dx^3` mass factor) and `TimeUnits`.
 */
int ActiveParticleType_SmartStar::DetermineSEDParameters(FLOAT Time, FLOAT dx) {
  // Step 1: Zero outputs if radiative feedback is off; compute CGS/Msun units.
  if ((SmartStarBHRadiativeFeedback == FALSE) && (SmartStarStellarRadiativeFeedback == FALSE)) {
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationEnergyBins[bin] = 0.0;
      this->RadiationSED[bin] = 0.0;
    }
    this->LuminosityPerSolarMass = 0.0;
    return SUCCESS;
  }
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  double MassUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  const double MassConversion =
      static_cast<double>(dx * dx * dx) * MassUnits;                         // g per code density
  const double mass_msun = this->ReturnMass() * MassConversion / SolarMass;  // Msun

#if STELLAR
  FLOAT ptime = this->LastStellarEvalTime;
  if (this->ParticleClass == POPIII || this->ParticleClass == SMS) {
    this->RadiationLifetime = 1e6 * yr_s / TimeUnits;   // Code Time
    this->LuminosityPerSolarMass = 6.696798e49 / 40.0;  // In physical units

    Real smdot = this->CurrentAccretionRate() * MassUnits / TimeUnits;
    Real dt_enzo = static_cast<Real>(Time - ptime);
    Real slum = 0.0, rad = 0.0;
    if (ptime > 0.0 && mass_msun > 0.0) {
      FORTRAN_NAME(stellar)(&smdot, &dt_enzo, &slum, &rad);
      this->LuminosityPerSolarMass = slum / mass_msun;
    } else {
      this->LuminosityPerSolarMass = 1e10;
    }
  }
  this->LastStellarEvalTime = Time;
  return SUCCESS;
#endif

  // Step 2: Populate 5-bin energy edges, normalized SED weights, and specific
  // photon luminosity (photons/s/Msun) for POPIII (Schaerer 2002 Table 4,
  // extended above 500 Msun at constant specific Q), POPII, or 6000 K SMS.
  if (this->ParticleClass == POPIII) {
    const Real E[NUMRADIATIONBINS] = {2.0, 12.8, 28.0, 30.0, 58.0};
    double Q[NUMRADIATIONBINS] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationEnergyBins[bin] = E[bin];
    }

    double q_schaerer[4] = {0.0, 0.0, 0.0, 0.0};  // [HI, HeI, HeII, LW]
    enzo::star::ComputePopIIISchaererRatesForMass(mass_msun, q_schaerer);
    Q[0] = 0.0;                                           // IR
    Q[1] = q_schaerer[3];                                 // LW
    Q[2] = q_schaerer[0];                                 // HI
    Q[3] = q_schaerer[1];                                 // HeI
    Q[4] = PopIIIHeliumIonization ? q_schaerer[2] : 0.0;  // HeII

    double QTotal = 0.0;
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++)
      QTotal += Q[bin];
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationSED[bin] = (QTotal > 0.0) ? static_cast<Real>(Q[bin] / QTotal) : Real(0.0);
    }
    this->LuminosityPerSolarMass = (mass_msun > 0.0) ? (QTotal / mass_msun) : 0.0;
  } else if (this->ParticleClass == POPII) {
    const double EnergyFractionLW = 1.288;
    const double EnergyFractionHeI = 0.2951;
    const double EnergyFractionHeII = 2.818e-4;

    const Real E[NUMRADIATIONBINS] = {2.0, 12.8, 21.62, 30.0, 60.0};
    double Q[NUMRADIATIONBINS] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationEnergyBins[bin] = E[bin];
    }

    // Scale Pop II cluster ionizing + LW photon rates (split HeI/HeII if on).
    const double Qbase = StarClusterIonizingLuminosity * mass_msun;
    Q[0] = 0.0;                       // IR
    Q[1] = EnergyFractionLW * Qbase;  // LW
    if (StarClusterHeliumIonization) {
      Q[2] = Qbase * (1.0 - EnergyFractionHeI - EnergyFractionHeII);  // HI
      Q[3] = EnergyFractionHeI * Qbase;                               // HeI
      Q[4] = EnergyFractionHeII * Qbase;                              // HeII
    } else {
      Q[2] = Qbase;  // HI
      Q[3] = 0.0;
      Q[4] = 0.0;
    }

    double QTotal = 0.0;
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++)
      QTotal += Q[bin];
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationSED[bin] = (QTotal > 0.0) ? static_cast<Real>(Q[bin] / QTotal) : Real(0.0);
    }
    this->LuminosityPerSolarMass = (mass_msun > 0.0) ? (QTotal / mass_msun) : 0.0;
  }
  /*
   * For the SMS spectrum assume a blackbody with an effective temperature of 6000 K.
   * Luminosity is in photons/s/Msun.
   */
  else if (this->ParticleClass == SMS) {
    this->LuminosityPerSolarMass = 1.4e51 / 500.0;
    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationEnergyBins[bin] = SMSEnergyBins[bin];
      this->RadiationSED[bin] = SMSSEDFracBins[bin];
    }
  }
  // Step 3: For BH particles, look up the 10x10 disk + corona SED table
  // ([1, 1e9] Msun, [1e-6, 1e3] Msun/yr), apply optional super-Eddington
  // Madau scaling and temporal ramping, and populate BHEnergyBins.
  else if (this->ParticleClass == BH && SmartStarBHRadiativeFeedback == TRUE) {
    double accrate =
        (this->CurrentAccretionRate() * (MassUnits / SolarMass) / TimeUnits) * yr_s;  // Msolar/yr
    double BHMass = mass_msun;
    if (BHMass <= 0.0) {
      this->LuminosityPerSolarMass = 0.0;
      return SUCCESS;
    }
    BHMass = enzo::min(enzo::max(BHMass, 1.0), 1e9);
    Real epsilon = this->eta_disk;
    double eddrate = enzo::subgrid::ComputeEddingtonAccretionRateCGS(BHMass * SolarMass, epsilon);
    eddrate = eddrate * yr_s / SolarMass;  // in Msolar/yr
    accrate = enzo::min(enzo::max(accrate, 1e-6), 1e3);
    int arrayindex = CalculateArrayIndex(BHMass, accrate);
    this->LuminosityPerSolarMass = BHArray[arrayindex][0] / BHMass;  // photons/s/Msun

    if (SmartStarSuperEddingtonAdjustment == TRUE) {
      if (accrate > eddrate) {
        Real mue = 1.22, a = 0.5;
        double Ledd =
            4 * M_PI * GravConst * BHMass * SolarMass * mh * mue * clight / sigma_thompson;  // cgs
        double medddot = 16.0 * Ledd / (clight * clight);                                    // cgs
        double accrate_cgs = accrate * SolarMass / yr_s;
        double LSuperEdd = Ledd * MadauFit(a, accrate_cgs, medddot);
        double mean_e_ev = 0.0;
        for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
          mean_e_ev += BHEnergyBins[bin] * BHArray[arrayindex][bin + 1];
        }
        const double mean_e_erg = enzo::max(mean_e_ev, 1.0) * eV_erg;
        this->LuminosityPerSolarMass = (LSuperEdd / mean_e_erg) / BHMass;  // photons/s/Msun
      }
    }

    /* Count recent low-accretion steps safely across the dynamic history vector. */
    int zero_accrates = 0;
    const int hist_size = static_cast<int>(this->AccretionRate.size());
    const int start_idx = enzo::min(this->TimeIndex - 1, hist_size - 1);
    for (int idx = start_idx; idx >= 0 && idx > this->TimeIndex - 11; idx--) {
      const double prev_accrate = (this->AccretionRate[static_cast<std::size_t>(idx)] *
                                   (MassUnits / SolarMass) / TimeUnits) *
                                  yr_s;
      if (prev_accrate < 1e-6) {
        zero_accrates++;
      }
    }

    /* Employ ramping to prevent sudden radiative transients. */
    Real Age = (Time - this->ReturnBirthTime()) * TimeUnits / yr_s;
    if (Age < RAMPAGE) {
      Real ramp = enzo::max(Age / static_cast<Real>(RAMPAGE), Real(0.0));
      this->LuminosityPerSolarMass *= ramp;
    } else if (zero_accrates > 0) {
      Real ramp = Real(1.0) / static_cast<Real>(zero_accrates * zero_accrates);
      this->LuminosityPerSolarMass *= ramp;
    }

    for (int bin = 0; bin < NUMRADIATIONBINS; bin++) {
      this->RadiationEnergyBins[bin] = BHEnergyBins[bin];
      this->RadiationSED[bin] = BHArray[arrayindex][bin + 1];
    }
  } else {
    if (debug) {
      enzo::print(stderr, "{}: Particle Class = {} but no Radiative Feedback\n", __FUNCTION__,
                  this->ParticleClass);
    }
    this->LuminosityPerSolarMass = 0.0;
    return SUCCESS;
  }

  return SUCCESS;
}

/*
 * Using the Black Hole Mass and Accretion Rate
 * calculate the index of the SED array we need.
 * Note the array is assumed to run from 1e0 -> 1e9 in Mass
 * and 1e-6 to 1e3 in msolar/yr
 * The matrix is set to be 10x10 for simplicity as it makes the 
 * indexing very easy. 
 */
static int CalculateArrayIndex(Real Mass, Real AccRate) {
  Real logmass = log10(Mass), logaccrate = log10(AccRate);
  int rowlength = 10;
  int accrate_offset = 5;
  int column = enzo::min(
      enzo::max(static_cast<int>(floor(logaccrate)) + accrate_offset + 1, int(0)), rowlength - 1);
  int row = enzo::min(enzo::max(static_cast<int>(floor(logmass)), int(0)), rowlength - 1);
  int index = rowlength * row + column;
  //printf("%s: Row: %" ISYM " Column: %" ISYM " Index: %" ISYM "\n", __FUNCTION__, row, column, index);
  return index;
}

// Evaluates the Madau (1988) slim-disk super-Eddington luminosity ratio L/L_Edd
// for BH spin parameter a and CGS accretion rate mdot normalized to
// medddot = 16 * L_Edd / c^2.
Real MadauFit(Real a, Real mdot, Real medddot) {
  Real A = 0.0, B = 0.0, C = 0.0;

  A = enzo::pow(0.9663 - 0.9292 * a, -0.5639);
  B = enzo::pow(4.627 - 4.445 * a, -0.5524);
  C = enzo::pow(827.3 - 718.1 * a, -0.7060);
  Real m_ratio = medddot / mdot;
  Real L = A * (0.985 / (m_ratio + B) + 0.015 / (m_ratio + C));

  return L;
}
