/***********************************************************************
/
/  GLOBAL DATA DECLARATIONS FOR THE STAR PARTICLES
/
/  written by: Greg Bryan
/  date:       February, 1997
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#ifndef STAR_PARTICLE_DATA_DEFINED__
#define STAR_PARTICLE_DATA_DEFINED__

#ifdef DEFINE_STORAGE
#define SPEXTERN
#else /* DEFINE_STORAGE */
#define SPEXTERN extern
#endif /* DEFINE_STORAGE */

#define STAR_PARTICLE_NUMBER_START 1000000000

/* #include "macros_and_parameters.h" */

struct ParticleEntry {
  FLOAT Position[3];
  Real Mass;
  Real Velocity[3];
  Real Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  PINT Number;
  int Type;
};

/* Number of Star particles. */

SPEXTERN PINT NumberOfStarParticles;
SPEXTERN int NumberOfActiveParticles;
SPEXTERN int NumberOfDeletedParticles;
SPEXTERN PINT NumberOfOtherParticles;  //all the particles other than type=2
SPEXTERN PINT NextActiveParticleID;
SPEXTERN PINT NextParticleID;
SPEXTERN int G_TotalNumberOfStars;
SPEXTERN int StarParticleTrueDeletion;
SPEXTERN int StarOverlapMode;
SPEXTERN int ParticleIOFormat;
SPEXTERN int ParticleMortonSort;

/* Star particle parameters. */

SPEXTERN int StarFeedbackType;
SPEXTERN int StarMakerTypeIaSNe;
SPEXTERN int StarMakerTypeIISNeMetalField;
SPEXTERN int StarMakerPlanetaryNebulae;
SPEXTERN int StarMakerTimeIndependentFormation;
SPEXTERN Real StarMakerOverDensityThreshold;
SPEXTERN int StarMakerUseOverDensityThreshold;
SPEXTERN Real StarMakerMaximumFractionCell;
SPEXTERN Real StarMakerSHDensityThreshold;
SPEXTERN Real StarMakerMassEfficiency;
SPEXTERN Real StarMakerMinimumMass;
SPEXTERN Real StarMakerMinimumDynamicalTime;
SPEXTERN Real StarMassEjectionFraction;
SPEXTERN Real StarMetalYield;
SPEXTERN Real StarEnergyToThermalFeedback;
SPEXTERN Real StarEnergyFeedbackRate;
SPEXTERN Real StarEnergyToStellarUV;
SPEXTERN Real StarEnergyToQuasarUV;
SPEXTERN int StarFeedbackDistRadius;
SPEXTERN int StarFeedbackDistCellStep;
SPEXTERN int StarFeedbackDistTotalCells;
SPEXTERN Real StarFeedbackKineticFraction;
SPEXTERN Real StarMakerExplosionDelayTime;
SPEXTERN int StarMakerUseJeansMass;
SPEXTERN int StarMakerVelDivCrit;
SPEXTERN int StarMakerSelfBoundCrit;
SPEXTERN int StarMakerThermalCrit;
SPEXTERN int StarMakerH2Crit;
SPEXTERN int StarMakerStochasticStarFormation;
SPEXTERN Real StarMakerTemperatureThreshold;

SPEXTERN Real PopIIIStarMass;
SPEXTERN int PopIIIInitialMassFunction;
SPEXTERN int PopIIIInitialMassFunctionSeed;
SPEXTERN int PopIIIInitialMassFunctionCalls;
SPEXTERN Real PopIIILowerMassCutoff;
SPEXTERN Real PopIIIUpperMassCutoff;
SPEXTERN Real PopIIIInitialMassFunctionSlope;
SPEXTERN int PopIIIBlackHoles;
SPEXTERN Real PopIIIBHLuminosityEfficiency;
SPEXTERN Real PopIIIOverDensityThreshold;
SPEXTERN Real PopIIIH2CriticalFraction;
SPEXTERN Real PopIIIMetalCriticalFraction;
SPEXTERN int PopIIIHeliumIonization;
SPEXTERN Real PopIIISupernovaRadius;
SPEXTERN int PopIIISupernovaUseColour;
SPEXTERN int PopIIISupernovaMustRefine;
SPEXTERN int PopIIISupernovaMustRefineResolution;
SPEXTERN Real PopIIIColorDensityThreshold;
SPEXTERN Real PopIIIColorMass;
SPEXTERN int PopIIIUseHypernova;
SPEXTERN int PopIIISupernovaExplosions;
SPEXTERN int PopIIIOutputOnFeedback;

SPEXTERN int StarClusterUseMetalField;
SPEXTERN int StarClusterHeliumIonization;
SPEXTERN Real StarClusterMinDynamicalTime;
SPEXTERN double StarClusterIonizingLuminosity;
SPEXTERN double StarClusterSNEnergy;
SPEXTERN Real StarClusterSNRadius;
SPEXTERN Real StarClusterFormEfficiency;
SPEXTERN Real StarClusterMinimumMass;
SPEXTERN Real StarClusterCombineRadius;
SPEXTERN int StarClusterUnresolvedModel;
SPEXTERN Real StarClusterRegionLeftEdge[3];
SPEXTERN Real StarClusterRegionRightEdge[3];

SPEXTERN Real MBHMinDynamicalTime;
SPEXTERN Real MBHMinimumMass;
SPEXTERN int MBHAccretion;
SPEXTERN Real MBHAccretionRadius;
SPEXTERN Real MBHAccretingMassRatio;
SPEXTERN Real MBHAccretionFixedTemperature;
SPEXTERN Real MBHAccretionFixedRate;
SPEXTERN int MBHTurnOffStarFormation;
SPEXTERN Real MBHCombineRadius;

SPEXTERN Real UnfulfilledStarFormationMass;

SPEXTERN int MBHFeedback;
SPEXTERN Real MBHFeedbackRadiativeEfficiency;
SPEXTERN Real MBHFeedbackEnergyCoupling;
SPEXTERN Real MBHFeedbackMassEjectionFraction;
SPEXTERN Real MBHFeedbackMetalYield;
SPEXTERN Real MBHFeedbackThermalRadius;
SPEXTERN Real MBHFeedbackJetsThresholdMass;

SPEXTERN Real H2StarMakerEfficiency;
SPEXTERN Real H2StarMakerNumberDensityThreshold;
SPEXTERN Real H2StarMakerMinimumMass;
SPEXTERN Real H2StarMakerMinimumH2FractionForStarFormation;
SPEXTERN int H2StarMakerStochastic;
SPEXTERN int H2StarMakerUseSobolevColumn;
SPEXTERN Real H2StarMakerSigmaOverR;
SPEXTERN int H2StarMakerAssumeColdWarmPressureBalance;
SPEXTERN Real H2StarMakerH2DissociationFlux_MW;
SPEXTERN Real H2StarMakerH2FloorInColdGas;
SPEXTERN Real H2StarMakerColdGasTemperature;

SPEXTERN int AccretingParticleRadiation;
SPEXTERN double AccretingParticleLuminosity;

SPEXTERN Real minStarLifetime;
SPEXTERN FLOAT LastSupernovaTime;
SPEXTERN Real *IMFData;
SPEXTERN int ActiveParticlesIMFSeed;

/* for star particle minimum mass ramp */
SPEXTERN int StarMakerMinimumMassRamp;
SPEXTERN Real StarMakerMinimumMassRampStartTime;
SPEXTERN Real StarMakerMinimumMassRampStartMass;
SPEXTERN Real StarMakerMinimumMassRampEndTime;
SPEXTERN Real StarMakerMinimumMassRampEndMass;

SPEXTERN int StarFeedbackThermalEfficiencyRamp;
SPEXTERN Real StarFeedbackThermalEfficiencyRampStartTime;
SPEXTERN Real StarFeedbackThermalEfficiencyRampStartValue;
SPEXTERN Real StarFeedbackThermalEfficiencyRampEndTime;
SPEXTERN Real StarFeedbackThermalEfficiencyRampEndValue;

#endif
