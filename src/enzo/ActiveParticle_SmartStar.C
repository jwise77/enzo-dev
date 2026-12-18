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
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"
#include "StarTypeDescriptors.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif
#define SSDEBUG 0
#define SSDEBUG_TOTALMASS 0

#define DYNAMIC_ACCRETION_RADIUS 0
#define BONDIHOYLERADIUS 0
#define MINIMUMPOTENTIAL 1
#define CALCDIRECTPOTENTIAL 0
#define JEANSREFINEMENT 1
#define GRAVENERGY 0
#define MASSTHRESHOLDCHECK 1
#define JEANSLENGTHCALC 1
#define MASSTHRESHOLD 0.1  // Msolar in grid
#define COOLING_TIME 0
#define JEANS_FACTOR 2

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
  thisGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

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
      ActiveParticleDensityThreshold * mh / data.DensityUnits;  // in code density
  Real ExtraDensity = 0;
  Real TotalMass = 0.0;
  Eint GridDimension[3] = {thisGrid->GridDimension[0], thisGrid->GridDimension[1],
                           thisGrid->GridDimension[2]};
  Real ConverttoSolar = data.DensityUnits * enzo::pow(data.LengthUnits, 3.0) / SolarMass;
  FLOAT dx = thisGrid->CellWidth[0][0];
  const FLOAT dx_pc = dx * data.LengthUnits / pc_cm;  // in pc

  bool HasMetalField = (data.MetalNum != -1 || data.ColourNum != -1);
  bool JeansRefinement = false;
  bool CalculatePotential = false;
  Real *PotentialField = NULL;
  enzo::ScratchScope pot_scratch;
#if CALCDIRECTPOTENTIAL
  CalculatePotential = true;
#else
  if (data.GravPotentialNum >= 0) {
    PotentialField = thisGrid->BaryonField[data.GravPotentialNum];
  }
#endif

  const Eint offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  // determine refinement criteria
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }
#if MASSTHRESHOLDCHECK
  thisGrid->CalculateJeansMass(data.DensNum, data.Temperature, data.DensityUnits);  // In Msolar
#endif

  for (k = thisGrid->GridStartIndex[2]; k <= thisGrid->GridEndIndex[2]; k++) {
    for (j = thisGrid->GridStartIndex[1]; j <= thisGrid->GridEndIndex[1]; j++) {
      for (i = thisGrid->GridStartIndex[0]; i <= thisGrid->GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        DensityThreshold = ActiveParticleDensityThreshold * mh / data.DensityUnits;
        // If no more room for particles, throw an ENZO_FAIL
        if (data.NumberOfNewParticles >= data.MaxNumberOfNewParticles)
          return FAIL;

        // 2. Does this cell violate the Jeans condition or overdensity threshold
#if JEANSREFINEMENT
        if (JeansRefinement) {
          CellTemperature = (JeansRefinementColdTemperature > 0) ? JeansRefinementColdTemperature
                                                                 : data.Temperature[index];
          const Eint JeansFactor = JEANS_FACTOR;
          JeansDensity = JeansDensityUnitConversion * 1.01 * CellTemperature /
                         enzo::pow(data.LengthUnits * dx * JeansFactor, 2);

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

        FLOAT centralpos[MAX_DIMENSION] = {
            thisGrid->CellLeftEdge[0][i] + 0.5 * thisGrid->CellWidth[0][i],
            thisGrid->CellLeftEdge[1][j] + 0.5 * thisGrid->CellWidth[1][j],
            thisGrid->CellLeftEdge[2][k] + 0.5 * thisGrid->CellWidth[2][k]};

#if COOLING_TIME
        // 4. t_cool < t_freefall (skip if T > 11000 K)
        Real dtot = (density[index] + data.DarkMatterDensity[index]) * data.DensityUnits;
        Real tdyn = sqrt(3.0 * M_PI / 32.0 / GravConst / dtot) / data.TimeUnits;
        if (tdyn < data.CoolingTime[index] && data.Temperature[index] > 1.1e4)
          continue;
#endif
#if MASSTHRESHOLDCHECK
        ExtraDensity = density[index] - DensityThreshold;
        TotalMass = ExtraDensity * dx * dx * dx;
        if (TotalMass * ConverttoSolar < (double)MASSTHRESHOLD) {
          continue;
        }
#endif
#if MINIMUMPOTENTIAL
        if (CalculatePotential || PotentialField == NULL) {
          const Eint size = thisGrid->GetGridSize();
          PotentialField = pot_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
          thisGrid->CalculatePotentialField(PotentialField, data.DensNum, data.DensityUnits,
                                            data.TimeUnits, data.LengthUnits);
          CalculatePotential = false;
        }
        /* 4. Gravitational Minimum Check over a Jeans Length. */
        const Real T_jeans =
            (CellTemperature > Real(0.0)) ? CellTemperature : data.Temperature[index];
        const double JLength =
            enzo::subgrid::ComputeJeansLengthCGS(T_jeans, density[index], data.DensityUnits) /
            data.LengthUnits;
        const Real GravitationalMinimum =
            thisGrid->FindMinimumPotential(centralpos, static_cast<FLOAT>(JLength), PotentialField);
        if (PotentialField[index] > GravitationalMinimum) {
          continue;
        }
#endif
#if GRAVENERGY
        /* 5. Jeans Instability & Bound State Check */
        Real ThermalEnergy =
            thisGrid->FindTotalThermalEnergy(centralpos, LinkingLength * dx, data.GENum);
        Real CalcTotalEnergy =
            thisGrid->FindTotalEnergy(centralpos, LinkingLength * dx, data.TENum);
        Real GravitationalEnergy = gpot[index];
        if (fabs(GravitationalEnergy) <= 2 * ThermalEnergy)
          continue;
        Real KineticEnergy = thisGrid->FindTotalKineticEnergy(
            centralpos, LinkingLength * dx, data.DensNum, data.Vel1Num, data.Vel2Num, data.Vel3Num);
        if (KineticEnergy + ThermalEnergy + GravitationalEnergy >= 0.0)
          continue;
#endif

        Real cellvel[MAX_DIMENSION] = {velx[index], vely[index], velz[index]};
        if (HydroMethod == Zeus_Hydro) {
          cellvel[0] = Real(0.5) * (velx[index] + velx[index + offset[0]]);
          cellvel[1] = Real(0.5) * (vely[index] + vely[index + offset[1]]);
          cellvel[2] = Real(0.5) * (velz[index] + velz[index + offset[2]]);
        }
        const Real accrate = thisGrid->ConvergentMassFlowGauss(
            data.DensNum, data.Vel1Num, dx * ACCRETIONRADIUS, centralpos, cellvel, -1, -1, -1);

        /* Classify candidate star particle: POPII, SMS, or POPIII. */
        Eint stellar_type = -99999;
        if (HasMetalField && data.TotalMetals[index] > PopIIIMetalCriticalFraction) {
          stellar_type = POPII;
        } else if ((accrate * yr_s * ConverttoSolar / data.TimeUnits >
                    CRITICAL_ACCRETION_RATE * 10.0) &&
                   (dx_pc < SMS_RESOLUTION)) {
          stellar_type = SMS;
        } else if (data.H2Fraction != NULL && data.H2Fraction[index] > PopIIIH2CriticalFraction) {
          stellar_type = POPIII;
        }

        if (stellar_type < 0)
          continue;

        ActiveParticleType_SmartStar *np = new ActiveParticleType_SmartStar();
        data.NumberOfNewParticles++;
        data.NewParticles.insert(*np);

        np->type = np->GetEnabledParticleID();
        /* Set BirthTime to -1.0 initially; finalized in RemoveMassFromGridAfterFormation. */
        np->BirthTime = -1.0;
        np->ParticleClass = stellar_type;
        np->level = data.level;
        np->GridID = data.GridID;
        np->CurrentGrid = thisGrid;

        np->pos[0] = thisGrid->CellLeftEdge[0][i] + 0.5 * thisGrid->CellWidth[0][i];
        np->pos[1] = thisGrid->CellLeftEdge[1][j] + 0.5 * thisGrid->CellWidth[1][j];
        np->pos[2] = thisGrid->CellLeftEdge[2][k] + 0.5 * thisGrid->CellWidth[2][k];

        const std::array<Real, MAX_DIMENSION> apvel =
            thisGrid->AveragedVelocityAtCell3D(index, data.DensNum, data.Vel1Num);
        if (ProblemType == 27) {  // special case of pure spherical collapse
          np->vel[0] = cellvel[0];
          np->vel[1] = cellvel[1];
          np->vel[2] = cellvel[2];
        } else {
          np->vel[0] = apvel[0];
          np->vel[1] = apvel[1];
          np->vel[2] = apvel[2];
        }

        if (HasMetalField)
          np->Metallicity = data.TotalMetals[index];
        else
          np->Metallicity = 0.0;

        np->AccretionRate.clear();
        np->AccretionRateTime.clear();
        np->PushAccretionSample(accrate, thisGrid->ReturnTime());

        np->AccretionRadius = dx * ACCRETIONRADIUS;
        np->InfluenceRadius = dx * ACCRETIONRADIUS;
        np->RadiationLifetime = 2e7 * yr_s / data.TimeUnits;
        np->StellarAge = 0.0;
        np->NotEjectedMass = 0.0;
        np->Mass = 0.0;
        np->oldmass = 0.0;
      }  // i
    }  // j
  }  // k
  if (data.NumberOfNewParticles > 0 && debug) {
    enzo::print("Particles ({}) Created and done in {}\n", data.NumberOfNewParticles, __FUNCTION__);
  }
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

Eint ActiveParticleType_SmartStar::RemoveMassFromGridAfterFormation(
    Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
    LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  const FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  const FLOAT CellVolume = dx * dx * dx;
  const FLOAT dx_pc = dx * LengthUnits / pc_cm;
  const Real tdyn_code = StarClusterMinDynamicalTime / (TimeUnits / yr_s);

  /* Identify newly formed particles identically on all ranks, ordered SMS -> POPIII -> POPII. */
  std::vector<Eint> ordered_new_stars;
  ordered_new_stars.reserve(static_cast<std::size_t>(nParticles));
  constexpr Eint kClassOrder[3] = {SMS, POPIII, POPII};
  for (Eint c = 0; c < 3; c++) {
    for (Eint i = 0; i < nParticles; i++) {
      ActiveParticleType_SmartStar *SS =
          static_cast<ActiveParticleType_SmartStar *>(ParticleList[i]);
      const bool is_new =
          (SS->BirthTime < Real(0.0)) || ((Time - SS->BirthTime) < Real(10.0) * enzo::real_epsilon);
      if (is_new && SS->ParticleClass == kClassOrder[c]) {
        ordered_new_stars.push_back(i);
      }
    }
  }

  if (ordered_new_stars.empty()) {
    return SUCCESS;
  }

  bool JeansRefinement = false;
  for (Eint method = 0; method < MAX_FLAGGING_METHODS; method++) {
    if (CellFlaggingMethod[method] == 6)
      JeansRefinement = true;
  }
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool use_dual = (DualEnergyFormalism != 0);

  for (Eint pindex : ordered_new_stars) {
    ActiveParticleType_SmartStar *SS =
        static_cast<ActiveParticleType_SmartStar *>(ParticleList[pindex]);
    SmartStarGrid *APGrid = static_cast<SmartStarGrid *>(SS->ReturnCurrentGrid());
    const Eint owner_proc = APGrid->ReturnProcessorNumber();
    const bool is_owner = (MyProcessorNumber == owner_proc);

    /* State flag broadcast from owner: 0 = needs low-res sphere, 1 = handled high-res, 2 = delete */
    Eint status_flag = 0;
    double imf_vals[2] = {0.0, 0.0};  // [mass_msun, radiation_lifetime_code]

    if (is_owner) {
      APGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
      Eint B1Num = 0, B2Num = 0, B3Num = 0;
      if (APGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                             B1Num, B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
      enzo::subgrid::SpeciesIndices sp;
      if (MultiSpecies) {
        if (APGrid->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm,
                                          sp.h2i, sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
          ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
        }
      }
      Eint SNColourNum = -1, Metal2Num = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
           Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
      if (APGrid->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                       Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
        ENZO_FAIL("Error in grid->IdentifyColourFields.");
      }
      const Eint colour_fields[7] = {SNColourNum,  Metal2Num,        MetalIaNum,      MetalIINum,
                                     MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum};

      Real *density = APGrid->BaryonField[DensNum];
      const Eint cellindex_x = static_cast<Eint>((SS->pos[0] - APGrid->CellLeftEdge[0][0]) / dx);
      const Eint cellindex_y = static_cast<Eint>((SS->pos[1] - APGrid->CellLeftEdge[1][0]) / dx);
      const Eint cellindex_z = static_cast<Eint>((SS->pos[2] - APGrid->CellLeftEdge[2][0]) / dx);
      const Eint cellindex = APGrid->GetIndex(cellindex_x, cellindex_y, cellindex_z);
      Real DensityThreshold = ActiveParticleDensityThreshold * mh / DensityUnits;

#if JEANSREFINEMENT
      if (JeansRefinement) {
        enzo::ScratchScope temp_scratch;
        const Eint gsize = APGrid->GetGridSize();
        Real *Temperature = temp_scratch.alloc_zeroed<Real>(static_cast<std::size_t>(gsize));
        APGrid->ComputeTemperatureField(Temperature);
        const Real CellTemperature = (JeansRefinementColdTemperature > 0)
                                         ? JeansRefinementColdTemperature
                                         : Temperature[cellindex];
        const Real JeansDensityUnitConversion = (Gamma * pi * kboltz) / (Mu * mh * GravConst);
        Real JeansDensity = JeansDensityUnitConversion * Real(1.01) * CellTemperature /
                            enzo::pow(LengthUnits * dx * JEANS_FACTOR, 2);
        JeansDensity /= DensityUnits;
        DensityThreshold = enzo::min(DensityThreshold, JeansDensity);
      }
#endif

      const Real old_cell_rho = density[cellindex];
      const Real ParticleDensity =
          enzo::max(Real(0.01) * old_cell_rho,
                    enzo::min(old_cell_rho - DensityThreshold, Real(0.5) * old_cell_rho));
      const Real newcelldensity = old_cell_rho - ParticleDensity;

      auto update_cell_after_mass_drain = [&](Real target_rho) {
        const Eint offset[3] = {1, APGrid->GridDimension[0],
                                APGrid->GridDimension[0] * APGrid->GridDimension[1]};
        Real vgas[3] = {0, 0, 0};
        enzo::subgrid::ExtractCellCenteredGasVelocity(HydroMethod, APGrid->BaryonField, Vel1Num,
                                                      Vel2Num, Vel3Num, cellindex, offset, vgas);
        const Real bx = is_mhd ? APGrid->BaryonField[B1Num][cellindex] : Real(0);
        const Real by = is_mhd ? APGrid->BaryonField[B2Num][cellindex] : Real(0);
        const Real bz = is_mhd ? APGrid->BaryonField[B3Num][cellindex] : Real(0);
        const Real ge_field = use_dual ? APGrid->BaryonField[GENum][cellindex] : Real(0);
        const Real ge_spec = enzo::eos::extract_internal_energy(
            APGrid->BaryonField[TENum][cellindex], ge_field, old_cell_rho, vgas[0], vgas[1],
            vgas[2], bx, by, bz, use_dual, is_mhd, is_zeus);
        const double scale = (old_cell_rho > Real(0.0)) ? (target_rho / old_cell_rho) : 1.0;
        density[cellindex] = target_rho;
        if (MultiSpecies) {
          enzo::subgrid::ScaleMultiSpeciesAtCell(APGrid->BaryonField, cellindex, MultiSpecies, sp,
                                                 scale);
        }
        for (Eint cf = 0; cf < 7; cf++) {
          if (colour_fields[cf] >= 0) {
            APGrid->BaryonField[colour_fields[cf]][cellindex] =
                static_cast<Real>(APGrid->BaryonField[colour_fields[cf]][cellindex] * scale);
          }
        }
        Real *ge_ptr = use_dual ? &APGrid->BaryonField[GENum][cellindex] : nullptr;
        enzo::eos::update_mass_and_thermal_at_fixed_B(
            target_rho, vgas[0], vgas[1], vgas[2], bx, by, bz, ge_spec,
            APGrid->BaryonField[TENum][cellindex], ge_ptr, use_dual, is_mhd, is_zeus);
      };

      if (ParticleDensity <= Real(0.0) || newcelldensity <= Real(0.0)) {
        status_flag = 2;
      } else if (SMS == SS->ParticleClass && dx_pc <= SMS_RESOLUTION) {
        update_cell_after_mass_drain(newcelldensity);
        SS->BirthTime = APGrid->ReturnTime();
        SS->Mass = ParticleDensity;
        SS->oldmass = 0.0;
        SS->RadiationLifetime = SmartStarSMSLifetime * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
        SS->InfluenceRadius = dx * ACCRETIONRADIUS;
        status_flag = 1;
      } else if (POPIII == SS->ParticleClass && dx_pc <= POPIII_RESOLUTION) {
        update_cell_after_mass_drain(newcelldensity);
        SS->BirthTime = APGrid->ReturnTime();
        SS->Mass = ParticleDensity;
        SS->oldmass = 0.0;
        SS->InfluenceRadius = dx * ACCRETIONRADIUS;
        status_flag = 1;
      } else if (POPII == SS->ParticleClass) {
        const double cell_gas_msun = static_cast<double>(old_cell_rho) *
                                     static_cast<double>(CellVolume) * MassUnits / SolarMass;
        if (cell_gas_msun * StarClusterFormEfficiency > StarClusterMinimumMass) {
          const Real popii_rho = StarClusterFormEfficiency * old_cell_rho;
          update_cell_after_mass_drain((Real(1.0) - StarClusterFormEfficiency) * old_cell_rho);
          SS->BirthTime = APGrid->ReturnTime();
          SS->Mass = popii_rho;
          SS->oldmass = 0.0;
          SS->RadiationLifetime = 2e7 * yr_s / TimeUnits;
          SS->StellarAge = SS->RadiationLifetime;
          SS->InfluenceRadius = dx * ACCRETIONRADIUS;
          status_flag = 1;
        }
      }

      if (status_flag == 0 && POPIII == SS->ParticleClass) {
        SS->AssignMassFromIMF();
        imf_vals[0] = SS->Mass;
        imf_vals[1] = SS->RadiationLifetime;
      }
    }

#ifdef USE_MPI
    MPI_Bcast(&status_flag, 1, enzo::mpi_type<Eint>(), static_cast<int>(owner_proc),
              MPI_COMM_WORLD);
    if (status_flag == 0 && POPIII == SS->ParticleClass) {
      MPI_Bcast(imf_vals, 2, MPI_DOUBLE, static_cast<int>(owner_proc), MPI_COMM_WORLD);
    }
#endif

    if (status_flag == 1) {
      continue;
    }
    if (status_flag == 2) {
      SS->WillDelete = TRUE;
      SS->DisableParticle(LevelArray, owner_proc);
      continue;
    }

    /* Low-resolution path: collectively expand sphere until enclosed gas suffices. */
    FLOAT Radius = 0.0;
    Real MassEnclosed = 0.0, Metallicity2 = 0.0, Metallicity3 = 0.0, ColdGasMass = 0.0;
    Real AvgVelocity[MAX_DIMENSION] = {0.0, 0.0, 0.0};
    bool SphereTooSmall = true;
    Real StellarMasstoRemove = 0.0, CellDensityAfterFormation = 0.0;
    const FLOAT GridWidth = DomainRightEdge[0] - DomainLeftEdge[0];

    while (SphereTooSmall && Radius < GridWidth) {
      Radius += dx;
      const bool IsSphereContained = (SS->SphereContained(LevelArray, ThisLevel, Radius) != FALSE);
      if (!IsSphereContained)
        break;

      Real ShellMass = 0.0, ShellMetallicity2 = 0.0, ShellMetallicity3 = 0.0,
           ShellColdGasMass = 0.0;
      Real ShellVelocity[MAX_DIMENSION] = {0.0, 0.0, 0.0};

      for (LevelHierarchyEntry *Temp = LevelArray[ThisLevel]; Temp != NULL;
           Temp = Temp->NextGridThisLevel) {
        Temp->GridData->GetEnclosedMassInShell(SS->pos, Radius - dx, Radius, ShellMass,
                                               ShellMetallicity2, ShellMetallicity3,
                                               ShellColdGasMass, ShellVelocity, -1);
      }
#ifdef USE_MPI
      Real shell_buf[7] = {ShellMass,        ShellMetallicity2, ShellMetallicity3, ShellColdGasMass,
                           ShellVelocity[0], ShellVelocity[1],  ShellVelocity[2]};
      CommunicationAllSumValues(shell_buf, 7);
      ShellMass = shell_buf[0];
      ShellMetallicity2 = shell_buf[1];
      ShellMetallicity3 = shell_buf[2];
      ShellColdGasMass = shell_buf[3];
      ShellVelocity[0] = shell_buf[4];
      ShellVelocity[1] = shell_buf[5];
      ShellVelocity[2] = shell_buf[6];
#endif

      const Real prev_mass = MassEnclosed;
      MassEnclosed += ShellMass;
      ColdGasMass += ShellColdGasMass;
      if (MassEnclosed <= Real(0.0)) {
        break;
      }
      Metallicity2 = (Metallicity2 * prev_mass + ShellMetallicity2) / MassEnclosed;
      Metallicity3 = (Metallicity3 * prev_mass + ShellMetallicity3) / MassEnclosed;
      for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
        AvgVelocity[dim] = (AvgVelocity[dim] * prev_mass + ShellVelocity[dim]) / MassEnclosed;
      }

      if (POPIII == SS->ParticleClass) {
        const double target_msun = imf_vals[0];
        SS->RadiationLifetime = imf_vals[1];
        SS->StellarAge = SS->RadiationLifetime;
        SphereTooSmall = (MassEnclosed < static_cast<Real>(2.0 * target_msun));
        StellarMasstoRemove = static_cast<Real>(target_msun);
        SS->Mass = (target_msun * SolarMass / MassUnits) / CellVolume;
        SS->oldmass = 0.0;
      } else if (SMS == SS->ParticleClass) {
        const double target_msun = 10000.0;
        SS->RadiationLifetime = SmartStarSMSLifetime * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
        SphereTooSmall = (MassEnclosed < static_cast<Real>(2.0 * target_msun));
        StellarMasstoRemove = static_cast<Real>(target_msun);
        SS->Mass = (target_msun * SolarMass / MassUnits) / CellVolume;
        SS->oldmass = 0.0;
      } else if (POPII == SS->ParticleClass) {
        const double avg_density =
            (SolarMass * static_cast<double>(MassEnclosed)) /
            ((4.0 * pi / 3.0) * std::pow(static_cast<double>(Radius * LengthUnits), 3));
        const Real DynamicalTime =
            static_cast<Real>(std::sqrt((3.0 * pi) / (32.0 * GravConst * avg_density)) / TimeUnits);
        const Real ColdGasFraction = ColdGasMass / MassEnclosed;
        StellarMasstoRemove = ColdGasFraction * StarClusterFormEfficiency * MassEnclosed;
        SphereTooSmall = (DynamicalTime < tdyn_code);
        SS->Mass = (static_cast<double>(StellarMasstoRemove) * SolarMass / MassUnits) / CellVolume;
        SS->oldmass = 0.0;
        SS->RadiationLifetime = 2e7 * yr_s / TimeUnits;
        SS->StellarAge = SS->RadiationLifetime;
      }

      const double rem_mass_msun =
          enzo::max(static_cast<double>(MassEnclosed - StellarMasstoRemove), 0.0);
      CellDensityAfterFormation = static_cast<Real>(
          (SolarMass * rem_mass_msun) /
          ((4.0 * pi / 3.0) * std::pow(static_cast<double>(Radius * LengthUnits), 3)) /
          DensityUnits);
    }  // end while(SphereTooSmall)

    if (MassEnclosed <= Real(0.0) || CellDensityAfterFormation <= Real(0.0)) {
      SS->WillDelete = TRUE;
      SS->DisableParticle(LevelArray, owner_proc);
      continue;
    }

    SS->InfluenceRadius = Radius;
    SS->BirthTime = Time;

    /* Update all local grids on ThisLevel overlapping the evacuation sphere. */
    FLOAT DomainWidth[MAX_DIMENSION];
    for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
      DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    }
    const FLOAT r_inf2 = Radius * Radius;
    for (LevelHierarchyEntry *Temp = LevelArray[ThisLevel]; Temp != NULL;
         Temp = Temp->NextGridThisLevel) {
      SmartStarGrid *g = static_cast<SmartStarGrid *>(Temp->GridData);
      if (MyProcessorNumber != g->ReturnProcessorNumber())
        continue;
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
      Eint B1Num = 0, B2Num = 0, B3Num = 0;
      if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                        B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
      enzo::subgrid::SpeciesIndices sp;
      if (MultiSpecies) {
        if (g->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm, sp.h2i,
                                     sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
          ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
        }
      }
      Eint SNColourNum = -1, Metal2Num = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
           Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
      if (g->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                  Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
        ENZO_FAIL("Error in grid->IdentifyColourFields.");
      }
      const Eint MetalNum = enzo::max(Metal2Num, SNColourNum);
      const bool MetallicityField = (MetalNum >= 0);
      const Eint offset[3] = {1, g->GridDimension[0], g->GridDimension[0] * g->GridDimension[1]};

      Eint index = 0;
      for (Eint kk = 0; kk < g->GridDimension[2]; kk++) {
        FLOAT delz = std::fabs(g->CellLeftEdge[2][kk] + 0.5 * g->CellWidth[2][kk] - SS->pos[2]);
        delz = enzo::min(delz, DomainWidth[2] - delz);
        for (Eint jj = 0; jj < g->GridDimension[1]; jj++) {
          FLOAT dely = std::fabs(g->CellLeftEdge[1][jj] + 0.5 * g->CellWidth[1][jj] - SS->pos[1]);
          dely = enzo::min(dely, DomainWidth[1] - dely);
          for (Eint ii = 0; ii < g->GridDimension[0]; ii++, index++) {
            FLOAT delx = std::fabs(g->CellLeftEdge[0][ii] + 0.5 * g->CellWidth[0][ii] - SS->pos[0]);
            delx = enzo::min(delx, DomainWidth[0] - delx);
            const FLOAT radius2 = delx * delx + dely * dely + delz * delz;
            if (radius2 <= r_inf2) {
              const Real old_rho = g->BaryonField[DensNum][index];
              const Real metallicity = (MetallicityField && old_rho > Real(0.0))
                                           ? (g->BaryonField[MetalNum][index] / old_rho)
                                           : Real(0.0);
              const Real fh = CoolData.HydrogenFractionByMass;
              const Real fhz = fh * (Real(1.0) - metallicity);
              const Real fhez = (Real(1.0) - fh) * (Real(1.0) - metallicity);
              const Real ionizedFraction = Real(0.999);

              Real vgas[3] = {0, 0, 0};
              if (ii >= g->GridStartIndex[0] && ii <= g->GridEndIndex[0] &&
                  jj >= g->GridStartIndex[1] && jj <= g->GridEndIndex[1] &&
                  kk >= g->GridStartIndex[2] && kk <= g->GridEndIndex[2]) {
                enzo::subgrid::ExtractCellCenteredGasVelocity(
                    HydroMethod, g->BaryonField, Vel1Num, Vel2Num, Vel3Num, index, offset, vgas);
              } else {
                vgas[0] = g->BaryonField[Vel1Num][index];
                vgas[1] = g->BaryonField[Vel2Num][index];
                vgas[2] = g->BaryonField[Vel3Num][index];
              }
              const Real bx = is_mhd ? g->BaryonField[B1Num][index] : Real(0);
              const Real by = is_mhd ? g->BaryonField[B2Num][index] : Real(0);
              const Real bz = is_mhd ? g->BaryonField[B3Num][index] : Real(0);
              const Real ge_field = use_dual ? g->BaryonField[GENum][index] : Real(0);
              const Real ge_spec = enzo::eos::extract_internal_energy(
                  g->BaryonField[TENum][index], ge_field, old_rho, vgas[0], vgas[1], vgas[2], bx,
                  by, bz, use_dual, is_mhd, is_zeus);

              g->BaryonField[DensNum][index] = CellDensityAfterFormation;
              if (MetallicityField) {
                g->BaryonField[MetalNum][index] = metallicity * CellDensityAfterFormation;
              }
              if (MultiSpecies) {
                g->BaryonField[sp.de][index] = CellDensityAfterFormation * ionizedFraction;
                g->BaryonField[sp.hi][index] =
                    CellDensityAfterFormation * (Real(1.0) - ionizedFraction) * fhz;
                g->BaryonField[sp.hii][index] = CellDensityAfterFormation * ionizedFraction * fhz;
                g->BaryonField[sp.hei][index] =
                    CellDensityAfterFormation * (Real(1.0) - ionizedFraction) * fhez;
                g->BaryonField[sp.heii][index] = CellDensityAfterFormation * ionizedFraction * fhez;
                g->BaryonField[sp.heiii][index] = Real(1e-10) * CellDensityAfterFormation;
              }
              if (MultiSpecies > 1) {
                g->BaryonField[sp.hm][index] = tiny_number;
                g->BaryonField[sp.h2i][index] = tiny_number;
                g->BaryonField[sp.h2ii][index] = tiny_number;
              }
              if (MultiSpecies > 2) {
                g->BaryonField[sp.di][index] = CellDensityAfterFormation * fh *
                                               CoolData.DeuteriumToHydrogenRatio *
                                               (Real(1.0) - ionizedFraction);
                g->BaryonField[sp.dii][index] = CellDensityAfterFormation * fh *
                                                CoolData.DeuteriumToHydrogenRatio * ionizedFraction;
                g->BaryonField[sp.hdi][index] = tiny_number * CellDensityAfterFormation;
              }
              Real *ge_ptr = use_dual ? &g->BaryonField[GENum][index] : nullptr;
              enzo::eos::update_mass_and_thermal_at_fixed_B(
                  CellDensityAfterFormation, vgas[0], vgas[1], vgas[2], bx, by, bz, ge_spec,
                  g->BaryonField[TENum][index], ge_ptr, use_dual, is_mhd, is_zeus);
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}

Eint ActiveParticleType_SmartStar::Accrete(Eint nParticles,
                                           ActiveParticleList<ActiveParticleType> &ParticleList,
                                           FLOAT AccretionRadius, FLOAT dx,
                                           LevelHierarchyEntry *LevelArray[], Eint ThisLevel) {
  if (ThisLevel < MaximumRefinementLevel)
    return SUCCESS;
  FLOAT Time = LevelArray[ThisLevel]->GridData->ReturnTime();
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Eint i, NumberOfGrids;
  HierarchyEntry **Grids = NULL;

  NumberOfGrids = GenerateGridArray(LevelArray, ThisLevel, &Grids);
  const Real ctime = LevelArray[ThisLevel]->GridData->ReturnTime();
  const Real TimeDelay = 1e5 * yr_s / TimeUnits;  // 100 kyr post-SN delay for BHs
  const FLOAT dx_pc = dx * LengthUnits / pc_cm;

  for (i = 0; i < nParticles; i++) {
    ActiveParticleType_SmartStar *SS = static_cast<ActiveParticleType_SmartStar *>(ParticleList[i]);
    AccretionRadius = SS->AccretionRadius;
    const Eint pclass = SS->ParticleClass;
    const Real Stellar_Age = static_cast<Real>(SS->StellarAge);
    const Real p_age = ctime - SS->BirthTime;

    if (pclass == POPIII) {
      if (dx_pc > POPIII_RESOLUTION)
        continue;
    } else if (pclass == SMS) {
      if (dx_pc > SMS_RESOLUTION)
        continue;
    } else if (pclass == BH) {
      if (p_age < Stellar_Age + TimeDelay)
        continue;
    } else if (pclass == POPII) {
      continue;
    }

    grid *FeedbackZone = ConstructFeedbackZone(ParticleList[i], Eint(AccretionRadius / dx), dx,
                                               Grids, NumberOfGrids, ALL_FIELDS);
    if (MyProcessorNumber == FeedbackZone->ReturnProcessorNumber()) {
      Real AccretionRate = 0;

      if (FeedbackZone->AccreteOntoSmartStarParticle(ParticleList[i], AccretionRadius,
                                                     &AccretionRate) == FAIL)
        return FAIL;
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
  const FLOAT dx_pc = dx * LengthUnits / pc_cm;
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
        if (SS->ParticleClass <= SMS && dx_pc < SMS_RESOLUTION) {
          if (latest_rate_msun_yr > CRITICAL_ACCRETION_RATE) {
            if (SS->ParticleClass == POPIII && debug) {
              enzo::print("{}: UPDATE: ParticleClass switching from POPIII to SMS\n", __FUNCTION__);
            }
            SS->ParticleClass = SMS;
          } else {
            Real Age = Time - SS->BirthTime;
            if (Age * TimeUnits / yr_s > 1e4 && SS->ParticleClass == SMS) {
              if (debug) {
                enzo::print(
                    "{}: WARNING: ParticleClass switching from SMS to POPIII (deltatime = {:f} "
                    "kyrs)\n",
                    __FUNCTION__, deltatime * TimeUnits / (yr_s * 1e3));
                enzo::print(
                    "{}: WARNING: Accretion Rate = {:f} Msolar/yr. Critical rate = {:f} "
                    "Msolar/yr\n",
                    __FUNCTION__, latest_rate_msun_yr, CRITICAL_ACCRETION_RATE);
              }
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
