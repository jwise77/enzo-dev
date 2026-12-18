/***********************************************************************
/
/ Smart Star Particle
/ Author: John Regan
/         Based on previous active particle code from many authors
/ Date: Early 2017
/
************************************************************************/

#include "ActiveParticle_SmartStar.h"
#include "phys_constants.h"
#include "ActiveParticle.h"
#include "StarTypeDescriptors.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif
#define SSDEBUG 0
#define SSDEBUG_TOTALMASS 0

#define DYNAMIC_ACCRETION_RADIUS 0
#define BONDIHOYLERADIUS 0
#define MINIMUMPOTENTIAL 0
#define CALCDIRECTPOTENTIAL 0
#define JEANSREFINEMENT 1
#define MASSTHRESHOLDCHECK 1
#define JEANSLENGTHCALC 1
#define MASSTHRESHOLD 30  //Msolar in grid
#define COOLING_TIME 0

Eint DetermineSEDParameters(ActiveParticleType_SmartStar *SS, FLOAT Time, FLOAT dx);

/* We need to make sure that we can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type. */

class SmartStarGrid : private grid {
  friend class ActiveParticleType_SmartStar;
};

/* Note that we only refer to SmartStarGrid here.
 * Given a grid object, we static cast to get this:
 *
 *    SmartStarGrid *thisgrid =
 *      static_cast<SmartStarGrid *>(thisgrid_orig); */
Real ActiveParticleType_SmartStar::EjectedMassThreshold = FLOAT_UNDEFINED;
double ActiveParticleType_SmartStar::LuminosityPerSolarMass = FLOAT_UNDEFINED;
Eint ActiveParticleType_SmartStar::RadiationSEDNumberOfBins = INT_UNDEFINED;
Real *ActiveParticleType_SmartStar::RadiationEnergyBins = NULL;
Real *ActiveParticleType_SmartStar::RadiationSED = NULL;
Eint ActiveParticleType_SmartStar::FeedbackDistRadius = INT_UNDEFINED;
Eint ActiveParticleType_SmartStar::FeedbackDistTotalCells = INT_UNDEFINED;
Eint ActiveParticleType_SmartStar::FeedbackDistCellStep = INT_UNDEFINED;
Real GetStellarRadius(Real cmass, Real accrate);
Eint SmartStarPopIII_IMFInitialize(void);
Eint ActiveParticleType_SmartStar::InitializeParticleType() {
  EjectedMassThreshold = 1.0;
  RadiationSEDNumberOfBins = NUMRADIATIONBINS;
  RadiationEnergyBins = new Real[RadiationSEDNumberOfBins];
  RadiationSED = new Real[RadiationSEDNumberOfBins];
  FeedbackDistRadius = StarFeedbackDistRadius;
  FeedbackDistCellStep = StarFeedbackDistCellStep;

#if SSDEBUG
  enzo::print("{}: Initialising SmartStar\n", __FUNCTION__);
#endif

  // Need to turn on particle mass flagging if it isn't already turned on.
  ActiveParticleType::EnableParticleMassRefinement();

  /* Add on the Particle Array Handlers */
  typedef ActiveParticleType_SmartStar ap;
  AttributeVector &ah = ap::AttributeHandlers;
  ActiveParticleType::SetupBaseParticleAttributes(ah);

  ah.push_back(new Handler<ap, FLOAT, &ap::AccretionRadius>("AccretionRadius"));
  ah.push_back(new Handler<ap, Eint, &ap::ParticleClass>("ParticleClass"));
  ah.push_back(new Handler<ap, double, &ap::RadiationLifetime>("RadiationLifetime"));
  ah.push_back(new Handler<ap, double, &ap::StellarAge>("StellarAge"));
  ah.push_back(new Handler<ap, Real, &ap::NotEjectedMass>("NotEjectedMass"));
  ah.push_back(new Handler<ap, Real, &ap::MassToBeEjected>("MassToBeEjected"));
  ah.push_back(new Handler<ap, Real, &ap::eta_disk>("eta_disk"));
  ah.push_back(new Handler<ap, Real, &ap::beta_jet>("beta_jet"));
  ah.push_back(new Handler<ap, Real, &ap::InfluenceRadius>("InfluenceRadius"));
  ah.push_back(new Handler<ap, Real, &ap::epsilon_deltat>("epsilon_deltat"));
  ah.push_back(new Handler<ap, Real, &ap::mass_in_accretion_sphere>("mass_in_accretion_sphere"));
  ah.push_back(
      new ArrayHandler<ap, Real, MAX_DIMENSION, &ap::Accreted_angmom>("Accreted_angmom", 0));
  ah.push_back(new VectorHandler<ap, Real, &ap::AccretionRate>("AccretionRate", 0));
  ah.push_back(new VectorHandler<ap, Real, &ap::AccretionRateTime>("AccretionRateTime", 0));
  ah.push_back(new Handler<ap, Eint, &ap::TimeIndex>("TimeIndex"));
  ah.push_back(new Handler<ap, Real, &ap::oldmass>("oldmass"));

  if (PopIIIInitialMassFunction)
    SmartStarPopIII_IMFInitialize();

  if (debug) {
    enzo::print("SmartStar Initialisation complete\n");
    fflush(stdout);
  }
  return SUCCESS;
}

Eint ActiveParticleType_SmartStar::EvaluateFormation(grid *thisgrid_orig,
                                                     ActiveParticleFormationData &data) {
  // No need to do the rest if we're not on the maximum refinement level.
  if (data.level != MaximumRefinementLevel)
    return SUCCESS;

  SmartStarGrid *thisGrid = static_cast<SmartStarGrid *>(thisgrid_orig);

  Eint i, j, k, index, method;

  Real *density = thisGrid->BaryonField[data.DensNum];

  Real *velx = thisGrid->BaryonField[data.Vel1Num];
  Real *vely = thisGrid->BaryonField[data.Vel2Num];
  Real *velz = thisGrid->BaryonField[data.Vel3Num];
  Real divx = 0.0, divy = 0.0, divz = 0.0;
  Real JeansDensityUnitConversion = (Gamma * pi * kboltz) / (Mu * mh * GravConst);
  Real CellTemperature = 0;
  Real JeansDensity = 0;
  Real DensityThreshold =
      ActiveParticleDensityThreshold * mh / data.DensityUnits;  //in code density
  Real ExtraDensity = 0;
  Real TotalMass = 0.0;
  Eint GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                           thisGrid->GridDimension[2]};
  Real ConverttoSolar = data.DensityUnits * enzo::pow(data.LengthUnits, 3.0) / SolarMass;
  FLOAT dx = thisGrid->CellWidth[0][0];

  bool HasMetalField = (data.MetalNum != -1 || data.ColourNum != -1);
  bool JeansRefinement = false;
#if CACLDIRECTPOTENTIAL
  Real *PotentialField = NULL;
#else
#endif

  const Eint offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  // determine refinement criteria
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 2) {
    }
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }
#if SSDEBUG
  enzo::print(stdout, "{}: Right half thinking of creating a SmartSink particle\n", __FUNCTION__);
  fflush(stdout);
#endif
#if MASSTHRESHOLDCHECK
  thisGrid->CalculateJeansMass(data.DensNum, data.Temperature, data.DensityUnits);  //In Msolar
#endif

  for (k = thisGrid->GridStartIndex[2]; k <= thisGrid->GridEndIndex[2]; k++) {
    for (j = thisGrid->GridStartIndex[1]; j <= thisGrid->GridEndIndex[1]; j++) {
      for (i = thisGrid->GridStartIndex[0]; i <= thisGrid->GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        DensityThreshold = ActiveParticleDensityThreshold * mh / data.DensityUnits;
        // If no more room for particles, throw an ENZO_FAIL
        if (data.NumberOfNewParticles >= data.MaxNumberOfNewParticles)
          return FAIL;
        // 1. Check we're on the maximum refinement level - already done at start of function

        // 2. Does this cell violate the Jeans condition or overdensity threshold
        // Fedderath condition #1
#if JEANSREFINEMENT
        if (JeansRefinement) {
          CellTemperature = (JeansRefinementColdTemperature > 0) ? JeansRefinementColdTemperature
                                                                 : data.Temperature[index];
          JeansDensity = JeansDensityUnitConversion * 1.01 * CellTemperature /
                         enzo::pow(data.LengthUnits * dx * RefineByJeansLengthSafetyFactor, 2);

          JeansDensity /= data.DensityUnits;
          DensityThreshold = enzo::min(DensityThreshold, JeansDensity);
        }
        if (DensityThreshold == huge_number)
          ENZO_VFAIL(
              "Error in Accreting Particles: DensityThreshold = huge_number! \nJeansDensity = {} "
              "\ndata.DensityUnits = {} \nCellTemperature = {} \n",
              enzo::full_prec(JeansDensity), enzo::full_prec(data.DensityUnits),
              enzo::full_prec(CellTemperature));
#endif

        if (density[index] <= DensityThreshold)
          continue;
#if SSDEBUG
        enzo::print("Density = {:g}\t DensityThreshold = {:g}\n",
                    density[index] * data.DensityUnits / mh,
                    DensityThreshold * data.DensityUnits / mh);
        enzo::print("JeansDensity = {:g}\t APThreshold = {:g}\n",
                    JeansDensity * data.DensityUnits / mh, ActiveParticleDensityThreshold);
#endif

#if SSDEBUG
        //fprintf(stdout, "%s: Excellent! Density threshold exceeeded - density = %g cm^-3\n",
        //		__FUNCTION__, density[index]*data.DensityUnits/mh);
#endif
        /* 3. Negative divergence: For ZEUS, the velocities are
	   face-centered, and all of the other routines have
	   cell-centered velocities. */

        if (HydroMethod == Zeus_Hydro) {
          divx = velx[index + offset[0]] - velx[index];
          divy = vely[index + offset[1]] - vely[index];
          divz = velz[index + offset[2]] - velz[index];
        } else {
          divx = velx[index + offset[0]] - velx[index - offset[0]];
          divy = vely[index + offset[1]] - vely[index - offset[1]];
          divz = velz[index + offset[2]] - velz[index - offset[2]];
        }
        /* All three components must be negative to pass the test */
        if (divx > 0.0 || divy > 0.0 || divz > 0.0)
          continue;
        /* We now need to define a control volume - this is the region within 
	   an accretion radius of the cell identified */

#if COOLING_TIME
        // 4. t_cool < t_freefall (skip if T > 11000 K)
        dtot = (density[index] + data.DarkMatterDensity[index]) * data.DensityUnits;
        tdyn = sqrt(3.0 * M_PI / 32.0 / GravConst / dtot) / data.TimeUnits;
        if (tdyn < data.CoolingTime[index] && data.Temperature[index] > 1.1e4)
          continue;
#endif
#if MASSTHRESHOLDCHECK
        TotalMass = thisGrid->FindMassinGrid(data.DensNum);
        /* Mass Threshold check */
        /* The control region should contain a mass greater than the mass threshold */
        if (TotalMass * ConverttoSolar < (double)MASSTHRESHOLD) {
          continue;
        }
#if SSDEBUG_TOTALMASS
        enzo::print("{}: Total Mass in Accretion Region = {:g} Msolar (Threshold = {:g})\n",
                    __FUNCTION__, TotalMass * ConverttoSolar, (double)MASSTHRESHOLD);
#endif
#endif
#if MINIMUMPOTENTIAL
#if CALCDIRECTPOTENTIAL
        if (PotentialField == NULL) {
          PotentialField = new Real[size];
          thisGrid->CalculatePotentialField(PotentialField, data.DensNum, data.DensityUnits,
                                            data.TimeUnits, data.LengthUnits);
        }
#endif
        /* 4. Gravitational Minimum Check */
        /* 
	 * Find the minimum of the potential over a Jeans Length. 
	 */
        double JLength =
            JeansLength(CellTemperature, density[index], data.DensityUnits) / data.LengthUnits;
        GravitationalMinimum =
            thisGrid->FindMinimumPotential(centralpos, JLength * 64.0, PotentialField);
        if (PotentialField[index] > GravitationalMinimum) {
#if SSDEBUG
          printf(
              "FAILURE: GravitationalMinimum = %g\t "
              "PotentialField[index] = %g\n\n",
              GravitationalMinimum, PotentialField[index]);
#endif
          continue;
        }

#endif
#ifdef GRAVENERGY
        static Eint mincount = 0;
        /* 5. Jeans Instability Check */

        /* This is the internal energy of the gas */
        ThermalEnergy =
            thisGrid->FindTotalThermalEnergy(centralpos, LinkingLength * dx, data.GENum);
        /* This is the internal energy plus the kinetic energy */
        CalcTotalEnergy = thisGrid->FindTotalEnergy(centralpos, LinkingLength * dx, data.TENum);

        GravitationalEnergy += gpot[index];

        if (fabs(GravitationalEnergy) <= 2 * ThermalEnergy)
          continue;

        /* 6. Bound state check */
        KineticEnergy = thisGrid->FindTotalKineticEnergy(
            centralpos, LinkingLength * dx, data.DensNum, data.Vel1Num, data.Vel2Num, data.Vel3Num);
        if (KineticEnergy + ThermalEnergy + GravitationalEnergy >= 0.0)
          continue;

#endif

        ActiveParticleType_SmartStar *np = new ActiveParticleType_SmartStar();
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
          ENZO_FAIL("SmartStar does not support RK Hydro or RK MHD");
        }

        if (HasMetalField)
          np->Metallicity = data.TotalMetals[index];
        else
          np->Metallicity = 0.0;
        np->oldmass = np->Mass;
        np->AccretionRate.clear();
        np->AccretionRateTime.clear();
        np->PushAccretionSample(Real(-36.0), np->BirthTime);

        np->AccretionRadius = dx * ACCRETIONRADIUS;
        np->InfluenceRadius = dx * ACCRETIONRADIUS;
        /* What kind of object did we just form?
	 * This depends only on the accretion rate for metal free systems 
	 * For simplicity we assume the star is initially a super-massive
	 * protostar. If the accretion rate drops below a critical value
	 * (0.04 Msun/yr) for longer than 1000 yrs then the spectrum needs
	 * to change to a bluer spectrum.
	 */
#if SSDEBUG
        enzo::print("Forming a SMS - H2Fraction (Threshold) = {:e} ({:e}) \n",
                    data.H2Fraction[index], PopIIIH2CriticalFraction);
#endif
        np->ParticleClass = SMS;  //1
        np->RadiationLifetime = SmartStarSMSLifetime * yr_s / data.TimeUnits;
        np->NotEjectedMass = 0.0;
        density[index] = DensityThreshold;
        //printf("%s: Particle Created!\n", __FUNCTION__);
        //printf("%s: Total Mass in Accretion Region = %g Msolar (Threshold = %g)\n", __FUNCTION__,
        //     TotalMass*ConverttoSolar, (double)MASSTHRESHOLD);
      }  // i
    }  // j
  }  // k
  if (data.NumberOfNewParticles > 0) {
    enzo::print("Particles ({}) Created and done in Evaulate Formation\n",
                data.NumberOfNewParticles);
    fflush(stdout);
  }

#if CALCDIRECTPOTENTIAL
  delete[] PotentialField;
#endif
  return SUCCESS;
}

/*
 * This routine handles the stellar feedback including the 
 * accretion luminosity and supernova feedback. 
 * The jet feedback and thermal feedback are
 * calculated in SmartStarParticleFeedback and called from AfterEvolveLevel
 * The radiative feedback is called from BeforeEvolveLevel
 */
Eint ActiveParticleType_SmartStar::EvaluateFeedback(grid *thisgrid_orig,
                                                    ActiveParticleFormationData &data) {
  SmartStarGrid *thisGrid = static_cast<SmartStarGrid *>(thisgrid_orig);

  Real *density = thisGrid->BaryonField[data.DensNum];
  Real *totalenergy = thisGrid->BaryonField[data.TENum];
  Real *gasenergy = thisGrid->BaryonField[data.GENum];
  FLOAT Time = thisGrid->ReturnTime();
  Real dt = thisGrid->dtFixed;
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  double MassUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  Eint npart = thisGrid->NumberOfActiveParticles;
  FLOAT dx = thisGrid->CellWidth[0][0];
  const double LumConvert = enzo::pow(LengthUnits, 2) / enzo::pow(TimeUnits, 3);
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  double MassConversion = ((double)dx * dx * dx * MassUnits);  //convert to g
  /* 
   * This routine needs to be called here. Do not return before 
   * this point!
   */
  for (Eint n = 0; n < npart; n++) {
    ActiveParticleType_SmartStar *ThisParticle =
        static_cast<ActiveParticleType_SmartStar *>(thisGrid->ActiveParticles[n]);

    ThisParticle->level = data.level;
  }

  if (SmartStarFeedback == FALSE)
    return SUCCESS;
  for (Eint n = 0; n < npart; n++) {
    ActiveParticleType_SmartStar *ThisParticle =
        static_cast<ActiveParticleType_SmartStar *>(thisGrid->ActiveParticles[n]);

    if (BH == ThisParticle->ParticleClass)
      continue;
    /* The first form of feedback is accretion luminosity 
     * This is given by L = G M_acc M_* / R_*
     */
    /* StarMass in units of Msolar */
    Real StarMass = ThisParticle->Mass * MassConversion / SolarMass;
    /* Accretion Rate in units of Msolar/s */
    Real AccretionRate = ThisParticle->CurrentAccretionRate() * MassUnits / (SolarMass * TimeUnits);
    if (AccretionRate * yr_s < 1e-30) /* Takes care of any negative accretion rates */
      AccretionRate = 1e-30 / yr_s;
    /* Star Radius in units of Rsolar */
    Real StarRadius = GetStellarRadius(StarMass, AccretionRate);
    Real LThisTimestep = 0.0, sn_nrg_thistimestep = 0.0;
    if ((POPIII == ThisParticle->ParticleClass) || (SMS == ThisParticle->ParticleClass)) {
      /* Calculate SpecificL [ergs s^-1 g^-1] */
      Real SpecificL = GravConst * AccretionRate * SolarMass / (StarRadius * SolarRadius);
      SpecificL = SpecificL / LumConvert; /* Convert (specific) Luminosity to code units */
#if SSDEBUG
      enzo::print("{}: dx = {:e}\t MassConversion = {:e}\n", __FUNCTION__, dx, MassConversion);
      enzo::print("{}: AccretionRate = {:e} Msolar/yr (Code = {:e})\n", __FUNCTION__,
                  AccretionRate * yr_s, ThisParticle->AccretionRate[ThisParticle->TimeIndex]);
      enzo::print("{}: Mass = {:e} Msolar\n", __FUNCTION__, StarMass);
      enzo::print("{}: Radius = {:e} Rsolar\n", __FUNCTION__, StarRadius);
      enzo::print("{}: SpecificL Total = {:e} Lsolar\n", __FUNCTION__,
                  SpecificL * LumConvert * StarMass * SolarMass / SolarLuminosity);
#endif
      /* Now calculate the energy over the timestep */
      LThisTimestep = SpecificL * dt / Real(StarFeedbackDistTotalCells);
#if SSDEBUG
      enzo::print("{}: StarFeedbackDistTotalCells = {:f}\n", __FUNCTION__,
                  Real(StarFeedbackDistTotalCells));
      enzo::print("{}: dt = {:e} yrs\n", __FUNCTION__, dt * TimeUnits / yr_s);
      enzo::print("{}: L Total = {:e} Lsolar [ergs]\n", __FUNCTION__,
                  LThisTimestep * (StarMass * SolarMass));
#endif

      Real Age = Time - ThisParticle->BirthTime;
#if SSDEBUG
      enzo::print("{}: Star Age = {:e} yrs\n", __FUNCTION__, Age * TimeUnits / yr_s);
      enzo::print("{}: Radiation Lifetime =  {:e} yrs\n", __FUNCTION__,
                  ThisParticle->RadiationLifetime * TimeUnits / yr_s);
      enzo::print("{}: Particle Class = {}\t POPIII = {}\n", __FUNCTION__,
                  ThisParticle->ParticleClass, POPIII);
#endif
      /* Check for star death and transition to BH */
      if (ThisParticle->RadiationLifetime < Age) { /* Star needs to go supernovae and change type */
#ifdef SNEFEEDBACK
        /* Based on the stellar mass calculate the SN energy and ejecta mass.
       Fitted from Heger & Woosley (2002) */
        if (POPIII == ThisParticle->ParticleClass) {
          sn_nrg_thistimestep = enzo::star::ComputePISNEnergyErgs(StarMass);  // ergs
          enzo::print("{}: Supernova Energy = {:e} [ergs]\n", __FUNCTION__, sn_nrg_thistimestep);
          fflush(stdout);
          //code energy (specific units)
          //sn_nrg_thistimestep /= (TimeUnits*LumConvert*ThisParticle->Mass; //specific energy
          sn_nrg_thistimestep /= (TimeUnits * LumConvert * StarMass * SolarMass);
        }
#endif
        enzo::print("{}: !!!!!!!!!!!!!!!Transition from {} particle to BH (Particle Type = {})\n",
                    __FUNCTION__, ThisParticle->ParticleClass, BH);
        fflush(stdout);
        enzo::print("{}: Star Age = {:e} yrs\n", __FUNCTION__, Age * TimeUnits / yr_s);
        enzo::print("{}: Radiation Lifetime =  {:e} yrs\n", __FUNCTION__,
                    ThisParticle->RadiationLifetime * TimeUnits / yr_s);
        ThisParticle->ParticleClass = BH;
      }
    }

    // Calculate 3D grid indices
    FLOAT xstart = thisGrid->CellLeftEdge[0][0];
    FLOAT ystart = thisGrid->CellLeftEdge[1][0];
    FLOAT zstart = thisGrid->CellLeftEdge[2][0];
    Eint GridXSize = thisGrid->GridDimension[0];
    Eint GridYSize = thisGrid->GridDimension[1];
    Eint GridZSize = thisGrid->GridDimension[2];
    Eint GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                             thisGrid->GridDimension[2]};
    Eint i = Eint((ThisParticle->pos[0] - xstart) / thisGrid->CellWidth[0][0]);
    Eint j = Eint((ThisParticle->pos[1] - ystart) / thisGrid->CellWidth[1][0]);
    Eint k = Eint((ThisParticle->pos[2] - zstart) / thisGrid->CellWidth[2][0]);
    // Check bounds - if star particle is outside of this grid then give a warning and continue
    //printf("%s: GridDimension = %" ISYM " %" ISYM " %" ISYM "\n", __FUNCTION__, GridDimension[0], GridDimension[1], GridDimension[2]);
    if (i < 0 || i > GridXSize - 1 || j < 0 || j > GridYSize - 1 || k < 0 || k > GridZSize - 1) {
      enzo::print(stdout, "Particle out of grid; xind, yind, zind = {}, {}, {}\n", i, j, k);
      continue;
    }
    // Calculate serial index

    // If using distributed feedback, check if particle is too close
    // to the boundary and adjust indices accordingly

    if (FeedbackDistRadius > 0) {
      i = enzo::max(NumberOfGhostZones + FeedbackDistRadius,
                    enzo::min(GridXSize - NumberOfGhostZones - FeedbackDistRadius - 1, i));
      j = enzo::max(NumberOfGhostZones + FeedbackDistRadius,
                    enzo::min(GridYSize - NumberOfGhostZones - FeedbackDistRadius - 1, j));
      k = enzo::max(NumberOfGhostZones + FeedbackDistRadius,
                    enzo::min(GridZSize - NumberOfGhostZones - FeedbackDistRadius - 1, k));
    }
    // Add energy to the energy field
    for (Eint kc = k - FeedbackDistRadius; kc <= k + FeedbackDistRadius; kc++) {
      Eint stepk = enzo::abs(kc - k);
      for (Eint jc = j - FeedbackDistRadius; jc <= j + FeedbackDistRadius; jc++) {
        Eint stepj = stepk + enzo::abs(jc - j);
        for (Eint ic = i - FeedbackDistRadius; ic <= i + FeedbackDistRadius; ic++) {
          Eint cellstep = stepj + enzo::abs(ic - i);
          Eint DistIndex = GRIDINDEX_NOGHOST(ic, jc, kc);
          if (cellstep <= FeedbackDistCellStep) {
            totalenergy[DistIndex] = ((totalenergy[DistIndex] * density[DistIndex]) +
                                      LThisTimestep + sn_nrg_thistimestep) /
                                     density[DistIndex];
            //printf("%s: Accretion Energy added = %e [code energy]\n", __FUNCTION__, LThisTimestep*(StarMass*SolarMass));
            //printf("%s: Supernova Energy added = %e [code energy]\n", __FUNCTION__, sn_nrg_thistimestep*(StarMass*SolarMass));
            //printf("%s: Fractional Energy increase = %e\n", __FUNCTION__,
            // (totalenergy[DistIndex] - energybefore)/energybefore);
            if (DualEnergyFormalism == 1) {
              gasenergy[DistIndex] = ((gasenergy[DistIndex] * density[DistIndex]) + LThisTimestep +
                                      sn_nrg_thistimestep) /
                                     density[DistIndex];
              //printf("%s: Fractional Gas Energy increase = %e\n", __FUNCTION__,
              //   (gasenergy[DistIndex] - energybefore)/energybefore);
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}

void ActiveParticleType_SmartStar::DescribeSupplementalData(
    ActiveParticleFormationDataFlags &flags) {
  flags.DarkMatterDensity = true;
  flags.Temperature = true;
  flags.MetalField = true;
  if (MultiSpecies > 1)
    flags.H2Fraction = true;
#if COOLING_TIME
  flags.CoolingTime = true;
#else
  flags.CoolingTime = false;
#endif
}

/*
 * Do feedback before evolving the level forward 
 */
template <class active_particle_class>
Eint ActiveParticleType_SmartStar::BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData,
                                                     Eint NumberOfGrids,
                                                     LevelHierarchyEntry *LevelArray[],
                                                     Eint ThisLevel, bool CallEvolvePhotons,
                                                     Eint TotalStarParticleCountPrevious[],
                                                     Eint SmartStarID) {
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  Eint nParticles = 0;
  ActiveParticleList<ActiveParticleType> SmartStarList;
  if (SmartStarFeedback == FALSE)
    return SUCCESS;
  if (SmartStarBHRadiativeFeedback == FALSE && SmartStarStellarRadiativeFeedback == FALSE)
    return SUCCESS;
  if (CallEvolvePhotons)
    ActiveParticleFindAll(LevelArray, &nParticles, SmartStarID, SmartStarList);

#ifdef TRANSFER
  if (CallEvolvePhotons) {
    Eint j, ipart;
    RadiationSourceEntry *source;
    double dx;
    double MassConversion;
    const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
    const double LConv = (double)TimeUnits / pow(LengthUnits, 3);
    const double mfactor = double(MassUnits) / SolarMass;

    ActiveParticleType_SmartStar *ThisParticle = NULL;
    for (ipart = 0; ipart < nParticles; ipart++) {
      if (SmartStarList[ipart]->IsARadiationSource(Time)) {
        ThisParticle = static_cast<ActiveParticleType_SmartStar *>(SmartStarList[ipart]);

        if (ThisParticle->ParticleClass == BH && SmartStarBHRadiativeFeedback == FALSE)
          continue;  //No BH radiative feedback
        if ((ThisParticle->ParticleClass == POPIII || ThisParticle->ParticleClass == SMS) &&
            SmartStarStellarRadiativeFeedback == FALSE)
          continue;  //No stellar radiative feedback

        source = ThisParticle->RadiationSourceInitialize();
        dx = LevelArray[ThisParticle->level]->GridData->GetCellWidth(0, 0);
        MassConversion = (Real)(dx * dx * dx * mfactor);  //Converts to Solar Masses
        /* Call Function to return SED parameters */
        if (DetermineSEDParameters(ThisParticle, Time, dx) == FAIL)
          return FAIL;
        source->LifeTime = ThisParticle->RadiationLifetime;
        source->Luminosity =
            (ThisParticle->LuminosityPerSolarMass * LConv) * (ThisParticle->Mass * MassConversion);
        source->EnergyBins = RadiationSEDNumberOfBins;
        source->Energy = new Real[RadiationSEDNumberOfBins];
        source->SED = new Real[RadiationSEDNumberOfBins];
        for (j = 0; j < RadiationSEDNumberOfBins; j++) {
          source->Energy[j] = ThisParticle->RadiationEnergyBins[j];
          source->SED[j] = ThisParticle->RadiationSED[j];
        }
#if SSDEBUG
        if (ThisParticle->ParticleClass == BH) {
          enzo::print(
              "{}: !!!!!!!!!!!!!!!!!!!!!!!!SRC Luminosity: L={:g} Lcode={:g} M={:g} Mcode={:g}\n",
              __FUNCTION__,
              ThisParticle->LuminosityPerSolarMass * ThisParticle->Mass * MassConversion,
              source->Luminosity, ThisParticle->Mass * MassConversion, ThisParticle->Mass);
          enzo::print("TimeIndex = {}\n", ThisParticle->TimeIndex);
          enzo::print(
              "{}: BH Mass = {:e} Msolar AccretionRate = {:e} Msolar/yr\n", __FUNCTION__,
              ThisParticle->Mass * MassConversion,
              (ThisParticle->AccretionRate[ThisParticle->TimeIndex] * MassConversion / TimeUnits) *
                  yr_s);
          enzo::print("{}: ParticleClass = {}\t SEDs = [{:f}, {:f}, {:f}, {:f}, {:f}]\n",
                      __FUNCTION__, ThisParticle->ParticleClass, ThisParticle->RadiationSED[0],
                      ThisParticle->RadiationSED[1], ThisParticle->RadiationSED[2],
                      ThisParticle->RadiationSED[3], ThisParticle->RadiationSED[4]);
        }
#endif
        ActiveParticleHelpers::InsertGlobalRadiationSource(source);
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

Eint ActiveParticleType_SmartStar::Accrete(Eint nParticles,
                                           ActiveParticleList<ActiveParticleType> &ParticleList,
                                           FLOAT AccretionRadius, FLOAT dx,
                                           LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  /* Skip accretion if we're not on the maximum refinement level.
     This should only ever happen right after creation and then
     only in pathological cases where sink creation is happening at
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  /* For each particle, loop over all of the grids and do accretion
     if the grid overlaps with the accretion zone     
  */

  Eint i, NumberOfGrids;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  for (i = 0; i < nParticles; i++) {
    AccretionRadius = static_cast<ActiveParticleType_SmartStar *>(ParticleList[i])->AccretionRadius;

    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], Eint(AccretionRadius / dx), dx,
                                               Grids, NumberOfGrids, ALL_FIELDS);
    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      Real AccretionRate = 0;

      if (FeedbackZone->AccreteOntoSmartStarParticle(ParticleList[i], AccretionRadius,
                                                     &AccretionRate) == FAIL)
        return FAIL;

#if BONDIHOYLERADIUS
      /* Check what the Bondi-Hoyle radius - we should accrete out to that if required */
      Real mparticle = ParticleList[i]->ReturnMass() * dx * dx * dx;
      Real *vparticle = new Real[3];
      vparticle = ParticleList[i]->ReturnVelocity();
      Eint size = APGrid->GetGridSize();
      Real *Temperature = new Real[size]();

      APGrid->ComputeTemperatureField(Temperature);
      FLOAT BondiHoyleRadius = APGrid->CalculateBondiHoyleRadius(mparticle, vparticle, Temperature);
      if (static_cast<ActiveParticleType_SmartStar *>(ParticleList[i])->AccretionRadius <
          BondiHoyleRadius) {
        static_cast<ActiveParticleType_SmartStar *>(ParticleList[i])->AccretionRadius =
            BondiHoyleRadius;
        enzo::print(
            "{}: Updating accretion radius to Bondi-Hoyle radius = {:e} pc ({:f} cells)\n",
            __FUNCTION__,
            static_cast<ActiveParticleType_SmartStar *>(ParticleList[i])->AccretionRadius *
                LengthUnits / pc,
            static_cast<ActiveParticleType_SmartStar *>(ParticleList[i])->AccretionRadius / dx);
      }
#endif
      // No need to communicate the accretion rate to the other CPUs since this particle is already local.
      /* Need to decide how often I update the accretion history */
    }
    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, ALL_FIELDS);

    delete FeedbackZone;
  }

  if (AssignActiveParticlesToGrids(ParticleList, nParticles, LevelArray) == FAIL)
    return FAIL;

  delete[] Grids;
  return SUCCESS;
}

Eint ActiveParticleType_SmartStar::SetFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level,
                                                    Eint TopGridDims[], Eint SmartStarID) {
  /* Generate a list of all sink particles in the simulation box */
  Eint i, nParticles;
  FLOAT *pos = NULL;
  ActiveParticleList<ActiveParticleType> SmartStarList;
  LevelHierarchyEntry *Temp = NULL;

  ActiveParticleFindAll(LevelArray, &nParticles, SmartStarID, SmartStarList);

  for (i = 0; i < nParticles; i++) {
    pos = SmartStarList[i]->ReturnPosition();
    FLOAT accrad = static_cast<ActiveParticleType_SmartStar *>(SmartStarList[i])->AccretionRadius;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->DepositRefinementZone(level, pos, accrad) == FAIL) {
        ENZO_FAIL("Error in grid->DepositRefinementZone.\n")
      }
  }

  return SUCCESS;
}

Eint ActiveParticleType_SmartStar::SmartStarParticleFeedback(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  /* Skip if we're not on the maximum refinement level. 
     This should only ever happen right after creation and then
     only in pathological cases where creation is happening at 
     the edges of two regions at the maximum refinement level */

  if (ThisLevel < MaximumRefinementLevel || SmartStarFeedback == FALSE)
    return SUCCESS;

  /* For each particle, loop over all of the grids and do feedback 
     if the grid overlaps with the feedback zone                   */

  Eint i, NumberOfGrids;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);

  for (i = 0; i < nParticles; i++) {
    FLOAT AccretionRadius =
        static_cast<ActiveParticleType_SmartStar *>(ParticleList[i])->AccretionRadius;
    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], Eint(AccretionRadius / dx), dx,
                                               Grids, NumberOfGrids, ALL_FIELDS);
    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      if (FeedbackZone->ApplySmartStarParticleFeedback(&ParticleList[i]) == FAIL)
        return FAIL;
    }

    DistributeFeedbackZone(FeedbackZone, Grids, NumberOfGrids, ALL_FIELDS);

    delete FeedbackZone;
  }

  delete[] Grids;
  return SUCCESS;
}

bool ActiveParticleType_SmartStar::IsARadiationSource(FLOAT Time) {
  if (BH == ParticleClass)
    return (SmartStarBHRadiativeFeedback == TRUE) ? true : false;
  if (POPIII == ParticleClass || SMS == ParticleClass || POPII == ParticleClass)
    return (SmartStarStellarRadiativeFeedback == TRUE) ? true : false;
  return false;
}

Eint ActiveParticleType_SmartStar::UpdateAccretionRateStats(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  double MassUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  double MassConversion = (double)(dx * dx * dx * double(MassUnits));  //convert to g
  MassConversion = MassConversion / SolarMass;
  Real ctime = LevelArray[ThisLevel]->GridData->ReturnTime();
  for (Eint i = 0; i < nParticles; i++) {
    grid *APGrid = ParticleList[i]->ReturnCurrentGrid();

    if (MyProcessorNumber == APGrid->ReturnProcessorNumber()) {
      ActiveParticleType_SmartStar *SS;
      SS = static_cast<ActiveParticleType_SmartStar *>(ParticleList[i]);
      const Real prev_time = SS->CurrentAccretionRateTime();
#if SSDEBUG
      enzo::print("{}: deltatime = {:f} years\t TIMEGAP = {} timesteps\n", __FUNCTION__,
                  (ctime - prev_time) * TimeUnits / yr_s, static_cast<Eint>(TIMEGAP));
#endif
      // Update when the time between stored rates exceeds TIMEGAP timesteps (or first sample)
      if ((ctime - prev_time > (TIMEGAP * APGrid->ReturnTimeStep())) || SS->TimeIndex <= 0) {
        Real omass = SS->oldmass;
        Real cmass = ParticleList[i]->ReturnMass();
        if (cmass < Real(1e-10)) {
          SS->WillDelete = TRUE;
          continue;
        }
        if (cmass - omass < Real(-1e-10)) {  // Can happen after a restart due to rounding
          SS->Mass = omass;
          cmass = omass;
        }

        Real otime = prev_time;
        if (otime < Real(0.0) && !SS->AccretionRateTime.empty()) {
          otime = SS->AccretionRateTime[0];
        }
        Real deltatime = ctime - otime;
        Real accrate = (deltatime > Real(0.0)) ? (cmass - omass) / deltatime : Real(0.0);

        SS->PushAccretionSample(accrate * dx * dx * dx, ctime);
        SS->oldmass = cmass;
        const Real latest_rate_msun_yr =
            (SS->CurrentAccretionRate() * MassUnits / TimeUnits) * yr_s / SolarMass;
        if (debug) {
          enzo::print(stdout, "old_mass = {:e} Msolar\t cmass = {:e} Msolar\n",
                      omass * MassConversion, cmass * MassConversion);
          enzo::print(stdout,
                      "accrate = {:e} Msolar/yr\t accratetime = {:e} yrs \t deltatime = {:f} yrs\t "
                      "index = {}\t Particle Mass = {:e} Msolar\t Class = {}\n",
                      latest_rate_msun_yr, (SS->CurrentAccretionRateTime() * TimeUnits) / yr_s,
                      deltatime * TimeUnits / yr_s, SS->TimeIndex,
                      SS->ReturnMass() * MassConversion, SS->ParticleClass);
        }
        if (SS->ParticleClass < BH) {
          if (latest_rate_msun_yr > CRITICAL_ACCRETION_RATE) {
            SS->ParticleClass = SMS;
          } else {
            Real Age = Time - SS->BirthTime;
            if (Age * TimeUnits / yr_s > 1e4 && SS->ParticleClass == SMS) {
              enzo::print(
                  "{}: WARNING: ParticleClass switching from SMS to POPIII (deltatime = {:f} "
                  "kyrs)\n",
                  __FUNCTION__, deltatime * TimeUnits / (yr_s * 1e3));
              enzo::print(
                  "{}: WARNING: Accretion Rate = {:f} Msolar/yr. Critical rate = {:f} Msolar/yr\n",
                  __FUNCTION__, latest_rate_msun_yr, CRITICAL_ACCRETION_RATE);
              SS->ParticleClass = POPIII;
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}

/*
 * Update stellar lifetimes at each step to account for accretion and mergers
 */
Eint ActiveParticleType_SmartStar::UpdateRadiationLifetimes(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  const double MassConversion = static_cast<double>(dx * dx * dx) * MassUnits / SolarMass;

  for (Eint i = 0; i < nParticles; i++) {
    grid *APGrid = ParticleList[i]->ReturnCurrentGrid();
    if (MyProcessorNumber == APGrid->ReturnProcessorNumber()) {
      ActiveParticleType_SmartStar *SS =
          static_cast<ActiveParticleType_SmartStar *>(ParticleList[i]);
      const Real cmass = SS->ReturnMass();
      if (cmass < Real(1e-10)) {
        SS->WillDelete = TRUE;
        continue;
      }
      if (POPIII == SS->ParticleClass) {
        const double StellarMass = SS->Mass * MassConversion;  // Msolar
        const Real logm = std::log10(static_cast<Real>(StellarMass));
        // Schaerer (2002) lifetime in years converted to code units
        SS->RadiationLifetime = enzo::pow(10.0, (9.785 - 3.759 * logm + 1.413 * logm * logm -
                                                 0.186 * logm * logm * logm)) /
                                (TimeUnits / yr_s);
        SS->StellarAge = SS->RadiationLifetime;
      } else if (SMS == SS->ParticleClass) {
        SS->RadiationLifetime = SmartStarSMSLifetime * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
      }
    }
  }

  return SUCCESS;
}

/* Find the stellar radius of the sink particle using the SAM from Smith et al. (2011) */
Real GetStellarRadius(Real cmass, Real accrate) {
  Real p1 = 0, p2 = 0;
  Real A1 = 1.0, A2 = 1.0;
  Real stellar_radius = 0.0;
  Real R_ms = 0.28 * enzo::pow(cmass, 0.61);
  p1 = 5.0 * enzo::pow(accrate, 0.27);  //in mass units
  p2 = 7.0 * enzo::pow(accrate, 0.27);  //in mass units

  if (cmass <= p1) {
    stellar_radius = 26.0 * enzo::pow(cmass, 0.27) * enzo::pow(accrate / 1e-3, 0.41);
  } else if (cmass > p1 && cmass < p2) {
    stellar_radius = A1 * enzo::pow(cmass, 3.0);
  } else
    stellar_radius = enzo::max(A2 * enzo::pow(cmass, -2.0), R_ms);

  return stellar_radius;  //in solar radii
}

ActiveParticleType_info *RegisterActiveParticle_SmartStar() {
  static ActiveParticleType_info *info = register_ptype<ActiveParticleType_SmartStar>("SmartStar");
  return info;
}

std::vector<ParticleAttributeHandler *> ActiveParticleType_SmartStar::AttributeHandlers;
