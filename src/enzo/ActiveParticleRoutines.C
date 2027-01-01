/***********************************************************************
/
/  ROUTINES FOR THE STAR PARTICLE CLASS
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:  November, 2011 (converting into active particles)
/
/  PURPOSE: Instead of restricting active particles to the typical 
/           particle attributes, this class gives more functionality 
/           to them.
/
************************************************************************/
#include "preincludes.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "particles/RankParticleStore.h"
#include "EnzoGeometry.h"
#include "ActiveParticle_SmartStar.h"
#include "StarTypeDescriptors.h"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#define MAX_TEMPERATURE 1e8
#define FACTORINCREASE 1e10
#define MAX_ENERGY 1e7
#define DENSITY_WEIGHTED 1
#define RAMPTIME 1e4
/* We need to make sure that SmartStars can operate on the grid, so this dance is
 * necessary to make sure that grid is 'friend' to this particle type that can 
 * access the private variables and routines inside the grid class. */

class SmartStarGrid : private grid {
  friend class ActiveParticleType_SmartStar;
};

std::uint64_t mt_random(void);

/*******************************

   CONSTRUCTORS AND DESTRUCTOR

 *******************************/

ActiveParticleType::ActiveParticleType(void) {
  int dim;
  CurrentGrid = NULL;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    pos[dim] = vel[dim] = 0.0;
  Mass = BirthTime = DynamicalTime = 0.0;
  level = GridID = type = 0;
  WillDelete = false;

  /* The correct indices are assigned in CommunicationUpdateActiveParticleCount 
     in ActiveParticleFinalize.*/
  Identifier = INT_UNDEFINED;
}

// Copies all base kinematic, mass, age, metallicity, ID, grid/level, type, and deletion-flag
// fields from `part`, sharing the same non-owning CurrentGrid pointer.
ActiveParticleType::ActiveParticleType(ActiveParticleType *part) {
  int dim;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = part->pos[dim];
    vel[dim] = part->vel[dim];
  }
  Mass = part->Mass;
  BirthTime = part->BirthTime;
  DynamicalTime = part->DynamicalTime;
  Metallicity = part->Metallicity;
  Identifier = part->Identifier;
  level = part->level;
  GridID = part->GridID;
  type = part->type;
  CurrentGrid = part->CurrentGrid;
  WillDelete = part->WillDelete;
}

// Constructs a newly formed particle bound to `_grid` using `level` and `GridID` from `data`,
// zeroed kinematics/mass/times, WillDelete = false, and Identifier = INT_UNDEFINED until
// assigned by CommunicationUpdateActiveParticleCount in ActiveParticleFinalize.
ActiveParticleType::ActiveParticleType(grid *_grid, ActiveParticleFormationData &data) {
  int dim;
  CurrentGrid = _grid;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    pos[dim] = vel[dim] = 0.0;
  Mass = BirthTime = DynamicalTime = 0.0;
  type = 0;
  level = data.level;
  GridID = data.GridID;
  /* The correct indices are assigned in CommunicationUpdateActiveParticleCount 
     in ActiveParticleFinalize.*/
  Identifier = INT_UNDEFINED;

  // Assume newly created particles will not be immediately deleted
  WillDelete = false;
}

ActiveParticleType::~ActiveParticleType(void) {}

/***************

    OPERATORS

 ***************/

void ActiveParticleType::operator=(ActiveParticleType *a) {
  int dim;
  CurrentGrid = a->CurrentGrid;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = a->pos[dim];
    vel[dim] = a->vel[dim];
  }
  Mass = a->Mass;
  BirthTime = a->BirthTime;
  DynamicalTime = a->DynamicalTime;
  Metallicity = a->Metallicity;
  Identifier = a->Identifier;
  level = a->level;
  GridID = a->GridID;
  type = a->type;
  return;
}

/**********************

   CONVENIENT ROUTINES

 **********************/

template <class active_particle_class>
active_particle_class *ActiveParticleType::copy(void) {
  int dim;
  active_particle_class *a = new active_particle_class();
  a->CurrentGrid = CurrentGrid;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    a->pos[dim] = pos[dim];
    a->vel[dim] = vel[dim];
  }
  a->Mass = Mass;
  a->BirthTime = BirthTime;
  a->DynamicalTime = DynamicalTime;
  a->Metallicity = Metallicity;
  a->Identifier = Identifier;
  a->level = level;
  a->GridID = GridID;
  a->type = type;
  return a;
}

// Converts `this->Mass` in place from code density (mass per CurrentGrid cell volume) to
// solar masses using units at CurrentGrid->Time and cell width dx = LengthUnits * CellWidth.
void ActiveParticleType::ConvertMassToSolar(void) {
  double dx;
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits, MassConversion;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           CurrentGrid->Time);
  dx = LengthUnits * CurrentGrid->CellWidth[0][0];
  MassConversion = (Real)(dx * dx * dx * double(DensityUnits) / SolarMass);
  this->Mass *= MassConversion;
  return;
}

void ActiveParticleType::AdjustVelocity(Real VelocityIncrement[]) {
  int i;
  for (i = 0; i < 3; i++)
    vel[i] += VelocityIncrement[i];
  return;
}

void ActiveParticleType::SetVelocity(Real NewVelocity[]) {
  int i;
  for (i = 0; i < 3; i++)
    vel[i] = NewVelocity[i];
  return;
}

void ActiveParticleType::SetPosition(FLOAT NewPosition[]) {
  int i;
  for (i = 0; i < 3; i++)
    pos[i] = NewPosition[i];
  return;
}

// Wraps code-unit coordinates pos[0..2] modulo period[0..2] into [0, period[i]).
void ActiveParticleType::SetPositionPeriod(FLOAT period[]) {
  int i;
  for (i = 0; i < 3; i++) {
    pos[i] = fmod(pos[i], period[i]);
    if (pos[i] < 0) {
      pos[i] += period[i];
    }
  }
  return;
}

/*
 * Merge active particles 
 */
void ActiveParticleType::Merge(ActiveParticleType *a) {
  int dim;
  double ratio1, ratio2;
  ratio1 = Mass / (Mass + a->Mass);
  ratio2 = 1.0 - ratio1;
  Metallicity = ratio1 * Metallicity + ratio2 * a->Metallicity;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = ratio1 * pos[dim] + ratio2 * a->pos[dim];
    vel[dim] = ratio1 * vel[dim] + ratio2 * a->vel[dim];
  }
  Mass += a->Mass;

  return;
}

/*
 * This is a little bit more advanced merging. 
 * If all depends on which star retains the original 
 * attributes.
 * This star becomes the "new star" if 
 * 1. It's mass is greater than the "a" star.
 */
void ActiveParticleType_SmartStar::SmartMerge(ActiveParticleType_SmartStar *a) {
  int dim;
  const double m1 = enzo::max(Mass, 1e-10);
  const double m2 = enzo::max(a->Mass, 1e-10);
  const double ratio1 = m1 / (m1 + m2);
  const double ratio2 = 1.0 - ratio1;

  Metallicity = ratio1 * Metallicity + ratio2 * a->Metallicity;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = ratio1 * pos[dim] + ratio2 * a->pos[dim];
    vel[dim] = ratio1 * vel[dim] + ratio2 * a->vel[dim];
  }

  if (a->BirthTime < BirthTime && a->BirthTime >= 0.0) {
    BirthTime = a->BirthTime;
    /* Swap IDs so the surviving particle keeps the older ID without duplicating IDs. */
    const PINT temp_id = Identifier;
    Identifier = a->Identifier;
    a->Identifier = temp_id;
  }

  ActiveParticleType_SmartStar *least_massive = NULL;
  ActiveParticleType_SmartStar *most_massive = NULL;
  if (Mass < a->Mass) {
    least_massive = this;
    most_massive = a;
  } else {
    least_massive = a;
    most_massive = this;
  }

  oldmass = enzo::max(oldmass, Real(0.0)) + enzo::max(a->oldmass, Real(0.0));
  const Real last_accretion_rate = least_massive->CurrentAccretionRate();
  TimeIndex = most_massive->TimeIndex;
  AccretionRateTime = most_massive->AccretionRateTime;
  AccretionRate = most_massive->AccretionRate;
  if (last_accretion_rate > Real(0.0) && TimeIndex >= 0 &&
      static_cast<std::size_t>(TimeIndex) < AccretionRate.size()) {
    AccretionRate[static_cast<std::size_t>(TimeIndex)] += last_accretion_rate;
  }
  StellarAge = most_massive->StellarAge;
  RadiationLifetime = most_massive->RadiationLifetime;
  NotEjectedMass += a->NotEjectedMass;
  SMSEjectedMass += a->SMSEjectedMass;

  /*
   * SMS + PopIII -> SMS
   * BH + SMS -> BH
   * BH + PopIII -> BH
   * POPII + POPII -> POPII
   * POPII + SMS -> POPII (assume SMS becomes part of cluster)
   * POPII + POPIII -> POPII (assume POPIII becomes part of cluster)
   * POPII + BH -> more massive class
   */
  if (ParticleClass < POPII && a->ParticleClass < POPII) {
    ParticleClass = enzo::max(ParticleClass, a->ParticleClass);
  } else if ((ParticleClass == POPII && a->ParticleClass == BH) ||
             (ParticleClass == BH && a->ParticleClass == POPII)) {
    ParticleClass = most_massive->ParticleClass;
  } else {
    ParticleClass = POPII;
  }

  WillDelete = enzo::min(WillDelete, a->WillDelete);
  Mass += a->Mass;
  return;
}

bool ActiveParticleType::Mergable(ActiveParticleType *a) {
  // Only merge yet-to-be born stars
  return type == a->type && type < 0;
}

/*
 * Return the square of the separation between two active 
 * particles
 */
Real ActiveParticleType::Separation2(ActiveParticleType *a) {
  int dim;
  Real dr, result = 0;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    dr = pos[dim] - a->pos[dim];
    result += dr * dr;
  }
  return result;
}

/*
 * Return the the separation between two active 
 * particles
 */
Real ActiveParticleType::Separation(ActiveParticleType *a) {
  return static_cast<Real>(enzo::geo::euclidean_dist(pos, a->pos));
}

// Returns squared Euclidean relative velocity |vel - a->vel|^2 in code velocity units.
Real ActiveParticleType::RelativeVelocity2(ActiveParticleType *a) {
  int dim;
  Real dv, result = 0;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    dv = vel[dim] - a->vel[dim];
    result += dv * dv;
  }
  return result;
}

// Refreshes code-unit `pos` and `vel` from CurrentGrid for active locally owned particles
// (CurrentGrid != NULL && type >= 0). Reads directly from RankParticleStore on store-backed
// slices; otherwise brings kParticles to host and locates Identifier by linear scan.
void ActiveParticleType::UpdatePositionVelocity(void) {
  int i, dim;
  int _id = -1;
  if (CurrentGrid != NULL && type >= 0) {  // on local processor and active
    if (CurrentGrid->IsStoreBackedParticleSlice() &&
        enzo::particles::RankParticleStore::instance().read_special_kinematics(
            Identifier, CurrentGrid, pos, vel)) {
      return;
    }
    CurrentGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    // Search for particle
    for (i = 0; i < CurrentGrid->NumberOfParticles; i++)
      if (Identifier == CurrentGrid->ParticleNumber[i]) {
        _id = i;
        break;
      }
    assert(_id >= 0);
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      pos[dim] = CurrentGrid->ParticlePosition[dim][_id];
      vel[dim] = CurrentGrid->ParticleVelocity[dim][_id];
    }
  }
  return;
}

// Copies code-unit `pos` and `vel` from `_grid` particle index `_id` and updates CurrentGrid,
// level, and GridID while leaving double-precision Mass and subclass fields intact. Host-only.
void ActiveParticleType::CopyFromParticle(grid *_grid, int _id, int _level) {
  int dim;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = _grid->ParticlePosition[dim][_id];
    vel[dim] = _grid->ParticleVelocity[dim][_id];
  }
  CurrentGrid = _grid;
  level = _level;
  GridID = _grid->ID;

  // No more attributes.  Everything stored in active particles.
  //  BirthTime = _grid->ParticleAttribute[0][_id];
  //  DynamicalTime = _grid->ParticleAttribute[1][_id];
  //  Metallicity = _grid->ParticleAttribute[2][_id];

  // below is removed because we want to keep Star->Mass as double
  // during the run - Ji-hoon Kim, Dec.2009
  //  Mass = (double)(_grid->ParticleMass[_id]);
  //  this->ConvertMassToSolar();
  return;
}

// Prints rank, Identifier, code-unit pos/vel, BirthTime, DynamicalTime, Metallicity, Mass,
// type, GridID, and level via enzo::print for diagnostics. Host-only.
void ActiveParticleType::PrintInfo(void) {
  enzo::print("[P{}] ActiveParticle {}: pos = {:f} {:f} {:f}, vel = {:f} {:f} {:f}\n",
              MyProcessorNumber, Identifier, pos[0], pos[1], pos[2], vel[0], vel[1], vel[2]);
  enzo::print("\t birthtime = {:f}, tdyn = {:f}\n", BirthTime, DynamicalTime);
  enzo::print("\t Z = {:g}\n", Metallicity);
  enzo::print("\t mass = {:g}, type = {}, grid {}, lvl {}\n", Mass, type, GridID, level);
  return;
}

bool ActiveParticleType::ShouldDelete(void) {
  return this->WillDelete != 0;
}

#ifdef TRANSFER
// Allocates a RadiationSourceEntry linked at the head of GlobalRadiationSources with particle
// grid/level/type/creation metadata and periodically wrapped code-unit Position. Callers must
// populate LifeTime, Luminosity, EnergyBins, Energy, and SED. Host-only.
RadiationSourceEntry *ActiveParticleType::RadiationSourceInitialize(void) {
  /* The active particle routine that calls this helper function needs to also define
     1. Lifetime
     2. Luminosity
     3. Number of energy bins
     4. Spectral energy distribution (SED)
   */
  RadiationSourceEntry *source = new RadiationSourceEntry;
  source->PreviousSource = GlobalRadiationSources;
  source->NextSource = GlobalRadiationSources->NextSource;
  source->SuperSource = NULL;  // Define this when constructing source tree
  source->GridID = this->GridID;
  source->GridLevel = this->level;
  source->Type = this->type;
  source->CreationTime = this->BirthTime;
  source->RampTime = 0.0;
  source->Orientation = NULL;
  source->Position = new FLOAT[3];
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    if (IsDomainPeriodicAxis(dim) && this->pos[dim] < DomainLeftEdge[dim])
      source->Position[dim] = this->pos[dim] + DomainRightEdge[dim] - DomainLeftEdge[dim];
    else if (IsDomainPeriodicAxis(dim) && this->pos[dim] >= DomainRightEdge[dim])
      source->Position[dim] = this->pos[dim] - DomainRightEdge[dim] + DomainLeftEdge[dim];
    else
      source->Position[dim] = this->pos[dim];
  }
  source->IsActiveParticle = true;
  return source;
}
#endif /* TRANSFER */

int ActiveParticleType_SmartStar::CalculateAccretedAngularMomentum() {
  if (CurrentGrid == NULL || MyProcessorNumber != CurrentGrid->ReturnProcessorNumber())
    return SUCCESS;
  CurrentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  SmartStarGrid *thisGrid = static_cast<SmartStarGrid *>(CurrentGrid);
  if (CurrentGrid->GetGridRank() != MAX_DIMENSION) {
    ENZO_FAIL("SmartStar:AccreteAngularMomentum: 1 or 2 dimension is not implemented! \n");
  }

  int dim, i, j, k, index;
  double gas_angmom[] = {0.0, 0.0, 0.0}, total_gas_mass = 0.0, gas_mass = 0.0;
  FLOAT CellVolume = 1, BoxSize = 1, DensityConversion = 1, VelocityConversion = 1;
  FLOAT a = 1, dadt;
  FLOAT delx, dely, delz, velx, vely, velz, time = CurrentGrid->ReturnTime();

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time);

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  CurrentGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);

  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(time, &a, &dadt);
    BoxSize = ComovingBoxSize / HubbleConstantNow * a / (1 + InitialRedshift);
  } else
    BoxSize = LengthUnits / Mpc_cm;  // to Mpc

  DensityConversion = FLOAT(double(DensityUnits) / SolarMass * pow(Mpc_cm, 3));  // to Msun/Mpc^3
  VelocityConversion = FLOAT(double(VelocityUnits) / 1.0e5);                     // to km/s

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    CellVolume *= CurrentGrid->GetCellWidth(dim, 0) * BoxSize;  // in Mpc^3

  /* indices for SS particle */

  i = (int)((pos[0] - CurrentGrid->GetCellLeftEdge(0, 0)) / CurrentGrid->GetCellWidth(0, 0));
  j = (int)((pos[1] - CurrentGrid->GetCellLeftEdge(1, 0)) / CurrentGrid->GetCellWidth(1, 0));
  k = (int)((pos[2] - CurrentGrid->GetCellLeftEdge(2, 0)) / CurrentGrid->GetCellWidth(2, 0));

  const int k_min = enzo::max(k - 1, int(0));
  const int k_max = enzo::min(k + 1, CurrentGrid->GetGridDimension(2) - 1);
  const int j_min = enzo::max(j - 1, int(0));
  const int j_max = enzo::min(j + 1, CurrentGrid->GetGridDimension(1) - 1);
  const int i_min = enzo::max(i - 1, int(0));
  const int i_max = enzo::min(i + 1, CurrentGrid->GetGridDimension(0) - 1);

  /* Find angular momentum in 27 cells */

  for (int kk = k_min; kk <= k_max; kk++) {
    // relative position
    delz = (CurrentGrid->GetCellLeftEdge(2, kk) + 0.5 * CurrentGrid->GetCellWidth(2, 0) - pos[2]) *
           BoxSize;  // in Mpc

    for (int jj = j_min; jj <= j_max; jj++) {
      dely =
          (CurrentGrid->GetCellLeftEdge(1, jj) + 0.5 * CurrentGrid->GetCellWidth(1, 0) - pos[1]) *
          BoxSize;

      for (int ii = i_min; ii <= i_max; ii++) {
        delx =
            (CurrentGrid->GetCellLeftEdge(0, ii) + 0.5 * CurrentGrid->GetCellWidth(0, 0) - pos[0]) *
            BoxSize;

        index =
            ii + (jj + kk * CurrentGrid->GetGridDimension(1)) * CurrentGrid->GetGridDimension(0);
        gas_mass =
            thisGrid->BaryonField[DensNum][index] * DensityConversion * CellVolume;  // in Msun

        // relative velocity
        velx = (thisGrid->BaryonField[Vel1Num][index] - vel[0]) * VelocityConversion;  // in km/s
        vely = (thisGrid->BaryonField[Vel2Num][index] - vel[1]) * VelocityConversion;
        velz = (thisGrid->BaryonField[Vel3Num][index] - vel[2]) * VelocityConversion;

        // store gas angular momentum in: Msun * Mpc * km/s
        gas_angmom[0] += gas_mass * (vely * delz - velz * dely);
        gas_angmom[1] += gas_mass * (-velx * delz + velz * delx);
        gas_angmom[2] += gas_mass * (velx * dely - vely * delx);
        total_gas_mass += gas_mass;
      }
    }
  }

  if (total_gas_mass <= 0.0) {
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      Accreted_angmom[dim] = 0.0;
    return SUCCESS;
  }

  // specific gas angular momentum in: Mpc * km/s
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    gas_angmom[dim] /= total_gas_mass;

  // finally store angular momentum onto MBH in: Msun * Mpc * km/s
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Accreted_angmom[dim] = (Real)(this->NotEjectedMass * gas_angmom[dim]);
  return SUCCESS;
}

// Samples a Pop III stellar mass (Msun) from the cumulative log-spaced IMFData table over
// [PopIIILowerMassCutoff, PopIIIUpperMassCutoff] using 16-bit resolution from mt_random() and
// binary search over IMF_TABLE_ENTRIES bins. Sets RadiationLifetime (code time units) via the
// Schaerer (2002) fit clamped to [5, 500] Msun. Host-only.
void ActiveParticleType_SmartStar::AssignMassFromIMF() {
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           CurrentGrid->ReturnTime());

  const std::uint64_t random_int = mt_random();
  const std::uint64_t max_random = (1ULL << 16);
  const Real x = static_cast<Real>(random_int % max_random) / static_cast<Real>(max_random);
  const Real dm = std::log10(PopIIIUpperMassCutoff / PopIIILowerMassCutoff) /
                  static_cast<Real>(IMF_TABLE_ENTRIES - 1);

  if (debug) {
    enzo::print("{}: random_int = {}\t x = {:f}\n", __FUNCTION__, random_int, x);
  }

  /* Binary search for the mass bin corresponding to the random number. */
  int width = IMF_TABLE_ENTRIES / 2;
  int bin_number = IMF_TABLE_ENTRIES / 2;

  while (width > 1) {
    width /= 2;
    if (x > IMFData[bin_number])
      bin_number += width;
    else if (x < IMFData[bin_number])
      bin_number -= width;
    else
      break;
  }

  this->Mass = PopIIILowerMassCutoff * enzo::pow(10.0, bin_number * dm);

  /* Adjust the lifetime (Schaerer 2002 fit, clamped to [5, 500] Msun) for the sampled mass. */
  this->RadiationLifetime =
      enzo::star::ComputePopIIISchaererLifetimeYears(static_cast<double>(this->Mass)) /
      (TimeUnits / yr_s);

  if (debug) {
    enzo::print("{}: Mass assigned from IMF = {:e} Msolar\t Lifetime = {:1.5f} Myr\n", __FUNCTION__,
                this->Mass, this->RadiationLifetime * TimeUnits / Myr_s);
  }
}
