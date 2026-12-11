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
# define SPEXTERN
#else /* DEFINE_STORAGE */
# define SPEXTERN extern
#endif /* DEFINE_STORAGE */

#define STAR_PARTICLE_NUMBER_START 1000000000

/* #include "macros_and_parameters.h" */

struct ParticleEntry {
  FLOAT Position[3];
  Real Mass;
  Real Velocity[3];
  Real Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  PINT Number;
  Eint Type;
};


/* Number of Star particles. */

SPEXTERN Eint NumberOfStarParticles;
SPEXTERN Eint NumberOfActiveParticles;
SPEXTERN Eint NumberOfDeletedParticles;
SPEXTERN PINT NumberOfOtherParticles; //all the particles other than type=2
SPEXTERN PINT NextActiveParticleID;
SPEXTERN Eint G_TotalNumberOfStars;

/* Star particle parameters. */

SPEXTERN Eint StarFeedbackType;
SPEXTERN Eint StarMakerTypeIaSNe;
SPEXTERN Eint StarMakerTypeIISNeMetalField;
SPEXTERN Eint StarMakerPlanetaryNebulae;
SPEXTERN Eint StarMakerTimeIndependentFormation;
SPEXTERN Real StarMakerOverDensityThreshold;
SPEXTERN Eint StarMakerUseOverDensityThreshold;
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
SPEXTERN Eint StarFeedbackDistRadius;
SPEXTERN Eint StarFeedbackDistCellStep;
SPEXTERN Eint StarFeedbackDistTotalCells;
SPEXTERN Real StarFeedbackKineticFraction;
SPEXTERN Real StarMakerExplosionDelayTime;
SPEXTERN Eint   StarMakerUseJeansMass;
SPEXTERN Eint   StarMakerVelDivCrit;
SPEXTERN Eint   StarMakerSelfBoundCrit;
SPEXTERN Eint   StarMakerThermalCrit;
SPEXTERN Eint   StarMakerH2Crit;
SPEXTERN Eint   StarMakerStochasticStarFormation;
SPEXTERN Real StarMakerTemperatureThreshold;

SPEXTERN Real PopIIIStarMass;
SPEXTERN Eint   PopIIIInitialMassFunction;
SPEXTERN Eint   PopIIIInitialMassFunctionSeed;
SPEXTERN Eint   PopIIIInitialMassFunctionCalls;
SPEXTERN Real PopIIILowerMassCutoff;
SPEXTERN Real PopIIIUpperMassCutoff;
SPEXTERN Real PopIIIInitialMassFunctionSlope;
SPEXTERN Eint   PopIIIBlackHoles;
SPEXTERN Real PopIIIBHLuminosityEfficiency;
SPEXTERN Real PopIIIOverDensityThreshold;
SPEXTERN Real PopIIIH2CriticalFraction;
SPEXTERN Real PopIIIMetalCriticalFraction;
SPEXTERN Eint   PopIIIHeliumIonization;
SPEXTERN Real PopIIISupernovaRadius;
SPEXTERN Eint   PopIIISupernovaUseColour;
SPEXTERN Eint   PopIIISupernovaMustRefine;
SPEXTERN Eint   PopIIISupernovaMustRefineResolution;
SPEXTERN Real PopIIIColorDensityThreshold;
SPEXTERN Real PopIIIColorMass;
SPEXTERN Eint   PopIIIUseHypernova;
SPEXTERN Eint   PopIIISupernovaExplosions;
SPEXTERN Eint   PopIIIOutputOnFeedback;

SPEXTERN Eint    StarClusterUseMetalField;
SPEXTERN Eint    StarClusterHeliumIonization;
SPEXTERN Real  StarClusterMinDynamicalTime;
SPEXTERN double StarClusterIonizingLuminosity;
SPEXTERN double StarClusterSNEnergy;
SPEXTERN Real  StarClusterSNRadius;
SPEXTERN Real  StarClusterFormEfficiency;
SPEXTERN Real  StarClusterMinimumMass;
SPEXTERN Real  StarClusterCombineRadius;
SPEXTERN Eint    StarClusterUnresolvedModel;
SPEXTERN Real  StarClusterRegionLeftEdge[3];
SPEXTERN Real  StarClusterRegionRightEdge[3];

SPEXTERN Real  MBHMinDynamicalTime;
SPEXTERN Real  MBHMinimumMass;
SPEXTERN Eint    MBHAccretion;
SPEXTERN Real  MBHAccretionRadius;
SPEXTERN Real  MBHAccretingMassRatio;
SPEXTERN Real  MBHAccretionFixedTemperature;
SPEXTERN Real  MBHAccretionFixedRate;
SPEXTERN Eint    MBHTurnOffStarFormation;
SPEXTERN Real  MBHCombineRadius;

SPEXTERN Real UnfulfilledStarFormationMass;

SPEXTERN Eint    MBHFeedback;
SPEXTERN Real  MBHFeedbackRadiativeEfficiency;
SPEXTERN Real  MBHFeedbackEnergyCoupling;
SPEXTERN Real  MBHFeedbackMassEjectionFraction;
SPEXTERN Real  MBHFeedbackMetalYield;
SPEXTERN Real  MBHFeedbackThermalRadius;
SPEXTERN Real  MBHFeedbackJetsThresholdMass;

SPEXTERN Real  H2StarMakerEfficiency;
SPEXTERN Real  H2StarMakerNumberDensityThreshold;
SPEXTERN Real  H2StarMakerMinimumMass;
SPEXTERN Real  H2StarMakerMinimumH2FractionForStarFormation;
SPEXTERN Eint    H2StarMakerStochastic;
SPEXTERN Eint    H2StarMakerUseSobolevColumn;
SPEXTERN Real  H2StarMakerSigmaOverR;
SPEXTERN Eint    H2StarMakerAssumeColdWarmPressureBalance;
SPEXTERN Real  H2StarMakerH2DissociationFlux_MW;
SPEXTERN Real  H2StarMakerH2FloorInColdGas;
SPEXTERN Real  H2StarMakerColdGasTemperature;

SPEXTERN Eint AccretingParticleRadiation;
SPEXTERN double AccretingParticleLuminosity;

SPEXTERN Real minStarLifetime;
SPEXTERN FLOAT LastSupernovaTime;
SPEXTERN Real *IMFData;

/* for star particle minimum mass ramp */
SPEXTERN Eint StarMakerMinimumMassRamp;
SPEXTERN Real StarMakerMinimumMassRampStartTime;
SPEXTERN Real StarMakerMinimumMassRampStartMass;
SPEXTERN Real StarMakerMinimumMassRampEndTime;
SPEXTERN Real StarMakerMinimumMassRampEndMass;

SPEXTERN Eint StarFeedbackThermalEfficiencyRamp;
SPEXTERN Real StarFeedbackThermalEfficiencyRampStartTime;
SPEXTERN Real StarFeedbackThermalEfficiencyRampStartValue;
SPEXTERN Real StarFeedbackThermalEfficiencyRampEndTime;
SPEXTERN Real StarFeedbackThermalEfficiencyRampEndValue;

#endif
