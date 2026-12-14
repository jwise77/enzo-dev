/***********************************************************************
/
/ Accreting Particle
/
************************************************************************/

#include "ActiveParticle_AccretingParticle.h"
#include "ActiveParticle.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class AccretingParticleGrid : private grid {
  friend class ActiveParticleType_AccretingParticle;
};

/* Note that we only refer to AccretingParticleGrid here.
 * Given a grid object, we static cast to get this:
 *
 *    AccretingParticleGrid *thisgrid =
 *      static_cast<AccretingParticleGrid *>(thisgrid_orig); */

Real ActiveParticleType_AccretingParticle::OverflowFactor = FLOAT_UNDEFINED;
Eint ActiveParticleType_AccretingParticle::AccretionRadius = INT_UNDEFINED;
Eint ActiveParticleType_AccretingParticle::LinkingLength = INT_UNDEFINED;
Eint ActiveParticleType_AccretingParticle::RadiationParticle = INT_UNDEFINED;
double ActiveParticleType_AccretingParticle::LuminosityPerSolarMass = FLOAT_UNDEFINED;
Eint ActiveParticleType_AccretingParticle::RadiationSEDNumberOfBins = INT_UNDEFINED;
Real *ActiveParticleType_AccretingParticle::RadiationEnergyBins = NULL;
Real *ActiveParticleType_AccretingParticle::RadiationSED = NULL;
Real ActiveParticleType_AccretingParticle::RadiationLifetime = FLOAT_UNDEFINED;

Eint ActiveParticleType_AccretingParticle::InitializeParticleType() {
  // Leaving these defaults hardcoded for testing. NJG

  OverflowFactor = 1.01;
  LinkingLength = 4;
  AccretionRadius = 4;
  RadiationParticle = AccretingParticleRadiation;
  LuminosityPerSolarMass = AccretingParticleLuminosity;
  RadiationSEDNumberOfBins = 1;
  RadiationEnergyBins = new Real[RadiationSEDNumberOfBins];
  RadiationSED = new Real[RadiationSEDNumberOfBins];
  RadiationEnergyBins[0] = 21.0;
  RadiationSED[0] = 1.0;
  RadiationLifetime = 1000;

  /* Error check parameters */

  if (AccretingParticleRadiation) {
    if (RadiativeTransfer == FALSE)
      ENZO_FAIL("RadiativeTransfer must be turned with AccretingParticleRadiation.");
    if (MultiSpecies == FALSE)
      ENZO_FAIL("Multispecies must be turned with AccretingParticleRadiation.");
  }

  // Need to turn on particle mass flagging if it isn't already turned on.

  bool TurnOnParticleMassRefinement = true;
  Eint method;
  for (method = 0; method < MAX_FLAGGING_METHODS; method++)
    if (CellFlaggingMethod[method] == 8 || CellFlaggingMethod[method] == 4) {
      TurnOnParticleMassRefinement = false;
      break;
    }

  if (TurnOnParticleMassRefinement) {
    method = 0;
    while (CellFlaggingMethod[method] != INT_UNDEFINED)
      method++;
    CellFlaggingMethod[method] = 4;
  }

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_AccretingParticle ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  ah.push_back(new Handler<ap, Real, &ap::AccretionRate>("AccretionRate"));

  return SUCCESS;
}

Eint ActiveParticleType_AccretingParticle::EvaluateFormation(grid *thisgrid_orig,
                                                             ActiveParticleFormationData &data) {
  // No need to do the rest if we're not on the maximum refinement level.
  if (data.level != MaximumRefinementLevel)
    return SUCCESS;

  AccretingParticleGrid *thisGrid = static_cast<AccretingParticleGrid *>(thisgrid_orig);

  Eint i, j, k, index, method;

  Real *density = thisGrid->BaryonField[data.DensNum];

  Real *velx = thisGrid->BaryonField[data.Vel1Num];
  Real *vely = thisGrid->BaryonField[data.Vel2Num];
  Real *velz = thisGrid->BaryonField[data.Vel3Num];

  Real JeansDensityUnitConversion = (Gamma * pi * kboltz) / (Mu * mh * GravConst);
  Real CellTemperature = 0;
  Real JeansDensity = 0;
  Real DensityThreshold = huge_number;
  Real ExtraDensity = 0;

  Eint GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                           thisGrid->GridDimension[2]};

  FLOAT dx = thisGrid->CellWidth[0][0];

  bool HasMetalField = (data.MetalNum != -1 || data.ColourNum != -1);
  bool JeansRefinement = false;

  const Eint offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  // determine refinement criteria
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 2) {
    }
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }

  for (k = thisGrid->GridStartIndex[2]; k <= thisGrid->GridEndIndex[2]; k++) {
    for (j = thisGrid->GridStartIndex[1]; j <= thisGrid->GridEndIndex[1]; j++) {
      for (i = thisGrid->GridStartIndex[0]; i <= thisGrid->GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);

        // If no more room for particles, throw an ENZO_FAIL
        if (data.NumberOfNewParticles >= data.MaxNumberOfNewParticles)
          return FAIL;

        // Does this cell violate the Jeans condition?
        DensityThreshold = huge_number;
        if (JeansRefinement) {
          CellTemperature = (JeansRefinementColdTemperature > 0) ? JeansRefinementColdTemperature
                                                                 : data.Temperature[index];
          JeansDensity = JeansDensityUnitConversion * OverflowFactor * CellTemperature /
                         enzo::pow(data.LengthUnits * dx * 4.0, 2);
          JeansDensity /= data.DensityUnits;
          DensityThreshold = enzo::min(DensityThreshold, JeansDensity);
        }
        if (DensityThreshold == huge_number)
          ENZO_VFAIL(
              "Error in Accreting Particles: DensityThreshold = huge_number! \nJeansDensity = {} "
              "\ndata.DensityUnits = {} \nCellTemperature = {} \n",
              enzo::full_prec(JeansDensity), enzo::full_prec(data.DensityUnits),
              enzo::full_prec(CellTemperature));

        if (density[index] <= DensityThreshold)
          continue;

        // Passed creation tests, create sink particle

        ActiveParticleType_AccretingParticle *np = new ActiveParticleType_AccretingParticle();
        data.NumberOfNewParticles++;
        data.NewParticles.insert(*np);

        ExtraDensity = density[index] - DensityThreshold;
        np->Mass = ExtraDensity;  // Particle 'masses' are actually densities
        np->type = np->GetEnabledParticleID();
        np->BirthTime = thisGrid->ReturnTime();

        np->level = data.level;
        np->GridID = data.GridID;
        np->CurrentGrid = thisGrid;

        np->pos[0] = thisGrid->CellLeftEdge[0][i] + 0.5 * thisGrid->CellWidth[0][i];
        np->pos[1] = thisGrid->CellLeftEdge[1][j] + 0.5 * thisGrid->CellWidth[1][j];
        np->pos[2] = thisGrid->CellLeftEdge[2][k] + 0.5 * thisGrid->CellWidth[2][k];

        if (HydroMethod == PPM_DirectEuler) {
          np->vel[0] = velx[index];
          np->vel[1] = vely[index];
          np->vel[2] = velz[index];
        } else if (HydroMethod == Zeus_Hydro) {
          np->vel[0] = 0.5 * (velx[index] + velx[index + offset[0]]);
          np->vel[1] = 0.5 * (vely[index] + vely[index + offset[1]]);
          np->vel[2] = 0.5 * (velz[index] + velz[index + offset[2]]);
        } else {
          ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");
        }

        if (HasMetalField)
          np->Metallicity = data.TotalMetals[index];
        else
          np->Metallicity = 0.0;

        np->AccretionRate = 0.0;

        // Remove mass from grid

        density[index] = DensityThreshold;

      }  // i
    }  // j
  }  // k

  return SUCCESS;
}

Eint ActiveParticleType_AccretingParticle::EvaluateFeedback(grid *thisgrid_orig,
                                                            ActiveParticleFormationData &data) {
  AccretingParticleGrid *thisGrid = static_cast<AccretingParticleGrid *>(thisgrid_orig);

  Eint npart = thisGrid->NumberOfActiveParticles;

  for (Eint n = 0; n < npart; n++) {
    ActiveParticleType_AccretingParticle *ThisParticle =
        static_cast<ActiveParticleType_AccretingParticle *>(thisGrid->ActiveParticles[n]);

    ThisParticle->level = data.level;
  }

  return SUCCESS;
}

void ActiveParticleType_AccretingParticle::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.Temperature = true;
  flags.MetalField = true;
}

template <class active_particle_class>
Eint ActiveParticleType_AccretingParticle::BeforeEvolveLevel(
    HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel, bool CallEvolvePhotons,
    Eint TotalStarParticleCountPrevious[], Eint AccretingParticleID) {
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Eint nParticles = 0;
  ActiveParticleList<ActiveParticleType> AccretingParticleList;
  if (CallEvolvePhotons)
    ActiveParticleFindAll(LevelArray, &nParticles, AccretingParticleID, AccretingParticleList);

  /* Create radiation sources from particles */

  // Calculate conversion factor to solar masses

#ifdef TRANSFER
  if (CallEvolvePhotons) {
    Eint j, ipart;
    RadiationSourceEntry *source;
    double dx;
    Real MassConversion;
    const double LConv = (double)TimeUnits / pow(LengthUnits, 3);
    const double mfactor = double(DensityUnits) / SolarMass;

    ActiveParticleType_AccretingParticle *ThisParticle = NULL;
    for (ipart = 0; ipart < nParticles; ipart++) {
      if (AccretingParticleList[ipart]->IsARadiationSource(Time)) {
        ThisParticle =
            static_cast<ActiveParticleType_AccretingParticle *>(AccretingParticleList[ipart]);
        source = ThisParticle->RadiationSourceInitialize();
        dx = LengthUnits * LevelArray[ThisParticle->level]->GridData->GetCellWidth(0, 0);
        MassConversion = (Real)(dx * dx * dx * mfactor);
        source->LifeTime = RadiationLifetime;
        source->Luminosity =
            (LuminosityPerSolarMass * LConv) * (ThisParticle->Mass * MassConversion);
        source->EnergyBins = RadiationSEDNumberOfBins;
        source->Energy = new Real[RadiationSEDNumberOfBins];
        source->SED = new Real[RadiationSEDNumberOfBins];
        for (j = 0; j < RadiationSEDNumberOfBins; j++) {
          source->Energy[j] = RadiationEnergyBins[j];
          source->SED[j] = RadiationSED[j];
        }
        //	printf("SRC Luminosity: L=%lg Lcode=%g M=%g Mcode=%g\n",
        //	       LuminosityPerSolarMass * ThisParticle->Mass * MassConversion,
        //	       source->Luminosity, ThisParticle->Mass * MassConversion,
        //	       ThisParticle->Mass);
        if (GlobalRadiationSources->NextSource != NULL)
          GlobalRadiationSources->NextSource->PreviousSource = source;
        GlobalRadiationSources->NextSource = source;
      }
    }
  }  // ENDIF CallEvolvePhotons
#endif /* TRANSFER */

  return SUCCESS;
}

grid *ConstructFeedbackZone(ActiveParticleType *ThisParticle, Eint FeedbackRadius, FLOAT dx,
                            HierarchyEntry **Grids, Eint NumberOfGrids, Eint SendField);

Eint DistributeFeedbackZone(grid *FeedbackZone, HierarchyEntry **Grids, Eint NumberOfGrids,
                            Eint SendField);

Eint ActiveParticleType_AccretingParticle::Accrete(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, Eint AccretionRadius,
    FLOAT dx, LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  /* Skip accretion if we're not on the maximum refinement level.
     This should only ever happen right after creation and then
     only in pathological cases where sink creation is happening at
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;

  /* For each particle, loop over all of the grids and do accretion
     if the grid overlaps with the accretion zone                   */

  Eint i, NumberOfGrids;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  for (i = 0; i < nParticles; i++) {
    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], AccretionRadius, dx, Grids,
                                               NumberOfGrids, ALL_FIELDS);

    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      Real AccretionRate = 0;

      if (FeedbackZone->AccreteOntoAccretingParticle(ParticleList[i], AccretionRadius * dx,
                                                     &AccretionRate) == FAIL)
        return FAIL;

      // No need to communicate the accretion rate to the other CPUs since this particle is already local.
      static_cast<ActiveParticleType_AccretingParticle *>(ParticleList[i])->AccretionRate =
          AccretionRate;
    }

    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, ALL_FIELDS);

    delete FeedbackZone;
  }

  if (AssignActiveParticlesToGrids(ParticleList, nParticles, LevelArray) == FAIL)
    return FAIL;

  delete[] Grids;
  return SUCCESS;
}

Eint ActiveParticleType_AccretingParticle::SetFlaggingField(LevelHierarchyEntry *LevelArray[],
                                                            Eint level, Eint TopGridDims[],
                                                            Eint AccretingParticleID) {
  /* Generate a list of all sink particles in the simulation box */
  Eint i, nParticles;
  FLOAT *pos = NULL, dx = 0;
  ActiveParticleList<ActiveParticleType> AccretingParticleList;
  LevelHierarchyEntry *Temp = NULL;

  ActiveParticleFindAll(LevelArray, &nParticles, AccretingParticleID, AccretingParticleList);

  /* Calculate CellWidth on maximum refinement level */

  dx = (DomainRightEdge[0] - DomainLeftEdge[0]) /
       (TopGridDims[0] * enzo::pow(FLOAT(RefineBy), FLOAT(MaximumRefinementLevel)));

  for (i = 0; i < nParticles; i++) {
    pos = AccretingParticleList[i]->ReturnPosition();
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->DepositRefinementZone(level, pos, AccretionRadius * dx) == FAIL) {
        ENZO_FAIL("Error in grid->DepositRefinementZone.\n")
      }
  }

  return SUCCESS;
}

/* 
 * This function can be used to reset the particle acceleration if required.
 * For example if a massless particle needs to be fixed in space. 
 * See ActiveParticle_RadiationParticle.C for details. 
 */
Eint ActiveParticleType_AccretingParticle::ResetAcceleration(Real *ActiveParticleAcceleration) {
  return SUCCESS;
}

/*
 * For brute force creation of a particle. Useful for converting from 
 * star objects to active particles.
 */
Eint ActiveParticleType_AccretingParticle::CreateParticle(grid *thisgrid_orig,
                                                          ActiveParticleFormationData &supp_data,
                                                          Eint particle_index) {
  return SUCCESS;
}

bool ActiveParticleType_AccretingParticle::IsARadiationSource(FLOAT Time) {
  return (RadiationParticle == TRUE) ? true : false;
}

ActiveParticleType_info *RegisterActiveParticle_AccretingParticle() {
  static ActiveParticleType_info *info =
      register_ptype<ActiveParticleType_AccretingParticle>("AccretingParticle");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_AccretingParticle::AttributeHandlers;
