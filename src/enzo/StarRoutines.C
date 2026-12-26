/***********************************************************************
/
/  ROUTINES FOR THE STAR PARTICLE CLASS
/
/  written by: John Wise
/  date:       March, 2009
/
************************************************************************/
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif
#include "Star.h"
#include "StarTypeDescriptors.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "phys_constants.h"

/*
 * Inserts NewNode immediately after Node in a doubly-linked Star list,
 * initializing Node if the list is currently empty. Host-only pointer helper.
 */
void InsertStarAfter(Star *&Node, Star *&NewNode) {
  if (Node == NULL) {
    Node = NewNode;
  } else {
    NewNode->PrevStar = Node;
    NewNode->NextStar = Node->NextStar;
    if (Node->NextStar != NULL) {
      Node->NextStar->PrevStar = NewNode;
    }
    Node->NextStar = NewNode;
  }
}

/*
 * Frees all Star nodes in the doubly-linked list starting at Node and resets
 * Node to NULL. Host-only cleanup helper.
 */
void DeleteStarList(Star *&Node) {
  Star *cur = Node;
  while (cur != NULL) {
    Star *nxt = cur->NextStar;
    cur->NextStar = NULL;
    cur->PrevStar = NULL;
    delete cur;
    cur = nxt;
  }
  Node = NULL;
}

/*
 * Releases heap-allocated accretion_time / accretion_rate buffers when
 * naccretions > 2 (avoiding delete[] on 2-slot inline storage) and zeroes state.
 */
void Star::FreeAccretionSchedule(void) noexcept {
  if (accretion_rate != NULL && accretion_rate != accr_rate_inline_) {
    delete[] accretion_rate;
  }
  if (accretion_time != NULL && accretion_time != accr_time_inline_) {
    delete[] accretion_time;
  }
  accretion_rate = NULL;
  accretion_time = NULL;
  naccretions = 0;
  accr_rate_inline_[0] = static_cast<Real>(0);
  accr_rate_inline_[1] = static_cast<Real>(0);
  accr_time_inline_[0] = static_cast<FLOAT>(0);
  accr_time_inline_[1] = static_cast<FLOAT>(0);
}

/*
 * Sets a single accretion sample (sample_time [code time], sample_rate [Msun/s])
 * using zero-allocation inline storage.
 */
void Star::SetSingleAccretionSample(FLOAT sample_time, Real sample_rate) noexcept {
  FreeAccretionSchedule();
  naccretions = 1;
  accr_time_inline_[0] = sample_time;
  accr_rate_inline_[0] = sample_rate;
  accretion_time = accr_time_inline_;
  accretion_rate = accr_rate_inline_;
}

/*
 * Copies `count` accretion samples (`times` [code time], `rates` [Msun/s]) into
 * inline 2-slot storage (count <= 2) or heap arrays (count > 2), safely
 * handling aliased input pointers before freeing any prior schedule.
 */
void Star::SetAccretionSchedule(int count, const FLOAT *times, const Real *rates) {
  if (count <= 0 || times == NULL || rates == NULL) {
    FreeAccretionSchedule();
    return;
  }
  // Copy inputs first in case `times` or `rates` aliases existing buffers on `this`.
  if (count <= 2) {
    FLOAT t_tmp[2] = {times[0], (count > 1) ? times[1] : static_cast<FLOAT>(0)};
    Real r_tmp[2] = {rates[0], (count > 1) ? rates[1] : static_cast<Real>(0)};
    FreeAccretionSchedule();
    naccretions = count;
    for (int i = 0; i < count; ++i) {
      accr_time_inline_[i] = t_tmp[i];
      accr_rate_inline_[i] = r_tmp[i];
    }
    accretion_time = accr_time_inline_;
    accretion_rate = accr_rate_inline_;
  } else {
    FLOAT *new_t = new FLOAT[count];
    Real *new_r = new Real[count];
    for (int i = 0; i < count; ++i) {
      new_t[i] = times[i];
      new_r[i] = rates[i];
    }
    FreeAccretionSchedule();
    naccretions = count;
    accretion_time = new_t;
    accretion_rate = new_r;
  }
}

/*
 * Hydrates a Star from RankStarTable POD fields: positions/birth_t/life_t in
 * code units, masses in Msun, last_mdot in Msun/s, and accretion schedule in
 * (code time, Msun/s). Initializes individual-star and binary fields to defaults.
 */
void Star::LoadFromPODFields(grid *cur_grid, PINT id, int stype, int fb_flag, int lvl, int gid,
                             const FLOAT p[3], const Real v[3], const Real dv[3],
                             const Real angmom[3], Real mass_msun, Real final_mass_msun,
                             Real delta_mass_msun, Real not_ej_msun, FLOAT birth_t, Real life_t,
                             Real z_metal, Real dz_metal, Real last_mdot, bool added_emis, int nacc,
                             const FLOAT *acc_t, const Real *acc_r) {
  CurrentGrid = cur_grid;
  Time = (cur_grid != NULL) ? cur_grid->ReturnTime() : static_cast<FLOAT>(0);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    pos[d] = p[d];
    vel[d] = v[d];
    delta_vel[d] = dv[d];
    accreted_angmom[d] = angmom[d];
  }
  Mass = mass_msun;
  FinalMass = final_mass_msun;
  DeltaMass = delta_mass_msun;
  NotEjectedMass = not_ej_msun;
  BirthTime = birth_t;
  LifeTime = life_t;
  Metallicity = z_metal;
  deltaZ = dz_metal;
  last_accretion_rate = last_mdot;
  FeedbackFlag = fb_flag;
  Identifier = id;
  level = lvl;
  GridID = gid;
  type = static_cast<star_type>(stype);
  AddedEmissivity = added_emis;
  MergedIntoID = -1;
  OriginalTypeForLedger = stype;
  DeletionReason = 0;
  // Initialize individual-star and binary sidecar fields before loading accretion schedule.
  BirthMass = mass_msun;
  WindMassEjected = static_cast<Real>(0);
  SNMassEjected = static_cast<Real>(0);
  SecondaryBirthMass = static_cast<Real>(0);
  RemnantMass1 = static_cast<Real>(0);
  RemnantMass2 = static_cast<Real>(0);
  TeffK = 0.0;
  RadiusCm = 0.0;
  SurfaceGravityCgs = 0.0;
  LuminosityLsun = 0.0;
  AgbStartSec = 0.0;
  SNIaChannel = -1;
  PopIIIFlag = (stype == IndividualStarPopIII || stype == -IndividualStarPopIII ||
                stype == PopIII || stype == -PopIII || stype == NSBinary || stype == -NSBinary)
                   ? 1U
                   : 0U;
  IndivPropsValid = 0U;
  BinaryStage = 0U;
  PrimaryRemnantKind = 0U;
  SecondaryRemnantKind = 0U;
  OriginIndividualStar =
      (stype == IndividualStarPopIII || stype == -IndividualStarPopIII) ? 1U : 0U;
  SetAccretionSchedule(nacc, acc_t, acc_r);
}

/*
 * Populates individual-star ZAMS/ejecta masses (Msun), photospheric values
 * (TeffK [K], RadiusCm [cm], SurfaceGravityCgs [cm/s^2], LuminosityLsun [Lsun]),
 * AgbStartSec [s], and Pop III binary state from RankStarTable sidecar data.
 */
void Star::LoadIndividualSidecarFields(Real birth_mass_msun, Real wind_ej_msun, Real sn_ej_msun,
                                       double teff_k, double radius_cm, double surf_grav_cgs,
                                       double lum_lsun, double agb_start_s, std::int8_t snia_ch,
                                       std::uint8_t pop3_fl, std::uint8_t props_valid,
                                       Real secondary_birth_mass_msun, Real remnant_mass1_msun,
                                       Real remnant_mass2_msun, std::uint8_t binary_stage,
                                       std::uint8_t primary_rem_kind,
                                       std::uint8_t secondary_rem_kind,
                                       std::uint8_t origin_indiv) noexcept {
  BirthMass = birth_mass_msun;
  WindMassEjected = wind_ej_msun;
  SNMassEjected = sn_ej_msun;
  SecondaryBirthMass = secondary_birth_mass_msun;
  RemnantMass1 = remnant_mass1_msun;
  RemnantMass2 = remnant_mass2_msun;
  TeffK = teff_k;
  RadiusCm = radius_cm;
  SurfaceGravityCgs = surf_grav_cgs;
  LuminosityLsun = lum_lsun;
  AgbStartSec = agb_start_s;
  SNIaChannel = snia_ch;
  PopIIIFlag = pop3_fl;
  IndivPropsValid = props_valid;
  BinaryStage = binary_stage;
  PrimaryRemnantKind = primary_rem_kind;
  SecondaryRemnantKind = secondary_rem_kind;
  OriginIndividualStar = origin_indiv;
}

bool Star::IsIndividualStarFamily(void) const noexcept {
  return enzo::star::IsIndividualStarFamilyType(static_cast<int>(type));
}

/*
 * Lazily interpolates PARSEC ZAMS photospheric properties and AGB onset time [s]
 * from (BirthMass [Msun], Metallicity) once ParsecZamsTable is loaded on host.
 */
void Star::EnsureIndividualStarProperties(void) {
  if (IndivPropsValid != 0U || !(BirthMass > static_cast<Real>(0))) {
    return;
  }
  auto &parsec = enzo::star::ParsecZamsTable::instance();
  if (!parsec.is_loaded()) {
    return;
  }
  const bool allow_extrap = (enzo::star::GlobalIndividualStarParams().extrapolate_yields != 0);
  const auto pt = parsec.interpolate(static_cast<double>(BirthMass),
                                     static_cast<double>(Metallicity), allow_extrap);
  LuminosityLsun = pt.luminosity_lsun;
  TeffK = pt.teff_k;
  RadiusCm = pt.radius_cm;
  SurfaceGravityCgs = pt.surface_gravity_cgs;
  AgbStartSec = pt.agb_start_s;
  IndivPropsValid = 1U;
}

/*******************************
   CONSTRUCTORS AND DESTRUCTOR
 *******************************/

Star::Star(void) {
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = static_cast<FLOAT>(0);
    vel[dim] = delta_vel[dim] = accreted_angmom[dim] = static_cast<Real>(0);
  }
  naccretions = 0;
  accretion_rate = NULL;
  accretion_time = NULL;
  accr_rate_inline_[0] = accr_rate_inline_[1] = static_cast<Real>(0);
  accr_time_inline_[0] = accr_time_inline_[1] = static_cast<FLOAT>(0);
  NextStar = NULL;
  PrevStar = NULL;
  CurrentGrid = NULL;
  Time = static_cast<FLOAT>(0);
  BirthTime = static_cast<FLOAT>(0);
  Mass = FinalMass = DeltaMass = LifeTime = last_accretion_rate = NotEjectedMass = Metallicity =
      deltaZ = static_cast<Real>(0);
  FeedbackFlag = level = GridID = type = 0;
  Identifier = 0;
  AddedEmissivity = false;
  MergedIntoID = -1;
  OriginalTypeForLedger = 0;
  DeletionReason = 0;
  BirthMass = WindMassEjected = SNMassEjected = static_cast<Real>(0);
  SecondaryBirthMass = RemnantMass1 = RemnantMass2 = static_cast<Real>(0);
  TeffK = RadiusCm = SurfaceGravityCgs = LuminosityLsun = AgbStartSec = 0.0;
  SNIaChannel = -1;
  PopIIIFlag = 0U;
  IndivPropsValid = 0U;
  BinaryStage = 0U;
  PrimaryRemnantKind = 0U;
  SecondaryRemnantKind = 0U;
  OriginIndividualStar = 0U;
}

/*
 * Constructs a Star from grid particle slot `_id` on AMR `_level`, converting
 * ParticleMass to Msun, scaling ParticleAttribute[1] by ActiveStarLifetimeFactor
 * for active LifeTime (code time), and restoring individual-star/binary metadata.
 */
Star::Star(grid *_grid, int _id, int _level) {
  assert(_id < _grid->NumberOfParticles);

  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = (dim < _grid->GridRank) ? _grid->ParticlePosition[dim][_id] : static_cast<FLOAT>(0);
    vel[dim] = (dim < _grid->GridRank) ? _grid->ParticleVelocity[dim][_id] : static_cast<Real>(0);
    delta_vel[dim] = static_cast<Real>(0);
    accreted_angmom[dim] = static_cast<Real>(0);
  }
  naccretions = 0;
  accretion_rate = NULL;
  accretion_time = NULL;
  accr_rate_inline_[0] = accr_rate_inline_[1] = static_cast<Real>(0);
  accr_time_inline_[0] = accr_time_inline_[1] = static_cast<FLOAT>(0);
  NextStar = NULL;
  PrevStar = NULL;
  CurrentGrid = _grid;
  Time = _grid->Time;
  DeltaMass = static_cast<Real>(0);
  AddedEmissivity = false;
  last_accretion_rate = static_cast<Real>(0);
  NotEjectedMass = static_cast<Real>(0);
  deltaZ = static_cast<Real>(0);
  level = _level;
  FeedbackFlag = NO_FEEDBACK;

  GridID = _grid->ID;
  type = _grid->ParticleType[_id];
  OriginalTypeForLedger = static_cast<int>(type);
  MergedIntoID = -1;
  DeletionReason = 0;
  Identifier = _grid->ParticleNumber[_id];
  // Convert code particle mass to Msun and read birth time, active lifetime, and metallicity.
  Mass = FinalMass = _grid->ParticleMass[_id];
  BirthTime = (NumberOfParticleAttributes > 0 && _grid->ParticleAttribute[0] != NULL)
                  ? static_cast<FLOAT>(_grid->ParticleAttribute[0][_id])
                  : static_cast<FLOAT>(0);
  const Real raw_life = (NumberOfParticleAttributes > 1 && _grid->ParticleAttribute[1] != NULL)
                            ? _grid->ParticleAttribute[1][_id]
                            : static_cast<Real>(0);
  LifeTime =
      enzo::star::ActiveStarLifetimeFactor(type, UseMagneticSupernovaFeedback != 0) * raw_life;
  Metallicity = (NumberOfParticleAttributes > 2 && _grid->ParticleAttribute[2] != NULL)
                    ? _grid->ParticleAttribute[2][_id]
                    : static_cast<Real>(0);
  this->ConvertAllMassesToSolar();
  // Initialize individual-star/binary sidecar flags and restore chem-table metadata if needed.
  BirthMass = Mass;
  WindMassEjected = static_cast<Real>(0);
  SNMassEjected = static_cast<Real>(0);
  SecondaryBirthMass = static_cast<Real>(0);
  RemnantMass1 = static_cast<Real>(0);
  RemnantMass2 = static_cast<Real>(0);
  TeffK = RadiusCm = SurfaceGravityCgs = LuminosityLsun = AgbStartSec = 0.0;
  SNIaChannel = -1;
  const int abs_t = enzo::abs(static_cast<int>(type));
  PopIIIFlag = (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
                abs_t == PARTICLE_TYPE_SINGLE_STAR || abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY)
                   ? 1U
                   : 0U;
  IndivPropsValid = 0U;
  BinaryStage = 0U;
  PrimaryRemnantKind = 0U;
  SecondaryRemnantKind = 0U;
  OriginIndividualStar = (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII) ? 1U : 0U;
  if (IsIndividualStarFamily() || abs_t == PARTICLE_TYPE_SINGLE_STAR ||
      abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
    RestoreIndividualStarMetadataFromParticle(_grid, _id);
  }
}

Star::Star(const Star &a) : Star() {
  *this = a;
}

Star::~Star(void) {
  FreeAccretionSchedule();
  NextStar = NULL;
  PrevStar = NULL;
  CurrentGrid = NULL;
}

/***************
    OPERATORS
 ***************/

/*
 * Deep-copies scalar, kinematic, individual-star sidecar, and accretion-schedule
 * state from `a` while guarding against self-assignment.
 */
Star &Star::operator=(const Star &a) {
  if (this == &a) {
    return *this;
  }
  CurrentGrid = a.CurrentGrid;
  Time = a.Time;
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = a.pos[dim];
    vel[dim] = a.vel[dim];
    delta_vel[dim] = a.delta_vel[dim];
    accreted_angmom[dim] = a.accreted_angmom[dim];
  }
  Mass = a.Mass;
  FinalMass = a.FinalMass;
  DeltaMass = a.DeltaMass;
  BirthTime = a.BirthTime;
  LifeTime = a.LifeTime;
  Metallicity = a.Metallicity;
  deltaZ = a.deltaZ;
  last_accretion_rate = a.last_accretion_rate;
  NotEjectedMass = a.NotEjectedMass;
  FeedbackFlag = a.FeedbackFlag;
  Identifier = a.Identifier;
  level = a.level;
  GridID = a.GridID;
  type = a.type;
  AddedEmissivity = a.AddedEmissivity;
  MergedIntoID = a.MergedIntoID;
  OriginalTypeForLedger = a.OriginalTypeForLedger;
  DeletionReason = a.DeletionReason;
  // Copy ledger, individual-star photospheric/yield fields, and binary evolution state.
  BirthMass = a.BirthMass;
  WindMassEjected = a.WindMassEjected;
  SNMassEjected = a.SNMassEjected;
  SecondaryBirthMass = a.SecondaryBirthMass;
  RemnantMass1 = a.RemnantMass1;
  RemnantMass2 = a.RemnantMass2;
  TeffK = a.TeffK;
  RadiusCm = a.RadiusCm;
  SurfaceGravityCgs = a.SurfaceGravityCgs;
  LuminosityLsun = a.LuminosityLsun;
  AgbStartSec = a.AgbStartSec;
  SNIaChannel = a.SNIaChannel;
  PopIIIFlag = a.PopIIIFlag;
  IndivPropsValid = a.IndivPropsValid;
  BinaryStage = a.BinaryStage;
  PrimaryRemnantKind = a.PrimaryRemnantKind;
  SecondaryRemnantKind = a.SecondaryRemnantKind;
  OriginIndividualStar = a.OriginIndividualStar;
  SetAccretionSchedule(a.naccretions, a.accretion_time, a.accretion_rate);
  return *this;
}

Star Star::operator+(Star a) {
  Star result = *this;
  result.Merge(a);
  return result;
}

Star Star::operator+=(Star a) {
  this->Merge(a);
  return *this;
}

/**********************
   CONVENIENT ROUTINES
 **********************/

Star *Star::copy(void) {
  Star *a = new Star(*this);
  a->NextStar = NULL;
  a->PrevStar = NULL;
  return a;
}

/*
 * Converts Mass and FinalMass from code particle mass (rho_code * dx^3) to Msun
 * using GetUnits at CurrentGrid->Time.
 */
void Star::ConvertAllMassesToSolar(void) {
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           CurrentGrid->Time);
  const double dx =
      static_cast<double>(LengthUnits) * static_cast<double>(CurrentGrid->CellWidth[0][0]);
  const Real MassConversion =
      static_cast<Real>(dx * dx * dx * static_cast<double>(DensityUnits) / SolarMass);
  this->Mass *= MassConversion;
  this->FinalMass *= MassConversion;
}

/*
 * Converts Mass from code particle mass (rho_code * dx^3) to Msun using
 * GetUnits at CurrentGrid->Time.
 */
void Star::ConvertMassToSolar(void) {
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           CurrentGrid->Time);
  const double dx =
      static_cast<double>(LengthUnits) * static_cast<double>(CurrentGrid->CellWidth[0][0]);
  const Real MassConversion =
      static_cast<Real>(dx * dx * dx * static_cast<double>(DensityUnits) / SolarMass);
  this->Mass *= MassConversion;
}

/*
 * Merges star `a` into `this` using mass-weighted averages for pos, vel,
 * Metallicity, and accreted_angmom while summing Mass, DeltaMass,
 * last_accretion_rate, and NotEjectedMass (Msun, Msun/s).
 */
void Star::Merge(Star a) {
  const double m_sum = static_cast<double>(Mass) + static_cast<double>(a.Mass);
  const double ratio1 = (m_sum > 0.0) ? (static_cast<double>(Mass) / m_sum) : 0.5;
  const double ratio2 = 1.0 - ratio1;
  Metallicity = static_cast<Real>(ratio1 * Metallicity + ratio2 * a.Metallicity);
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = static_cast<FLOAT>(ratio1 * pos[dim] + ratio2 * a.pos[dim]);
    vel[dim] = static_cast<Real>(ratio1 * vel[dim] + ratio2 * a.vel[dim]);
    accreted_angmom[dim] =
        static_cast<Real>(ratio1 * accreted_angmom[dim] + ratio2 * a.accreted_angmom[dim]);
  }
  Mass = static_cast<Real>(m_sum);
  DeltaMass += a.DeltaMass;
  last_accretion_rate += a.last_accretion_rate;
  NotEjectedMass += a.NotEjectedMass;
}

void Star::Merge(Star *a) {
  this->Merge(*a);
}

/*
 * Returns true if both stars share the same unborn (type < 0) non-individual,
 * non-NSBinary stellar type eligible for pre-birth clustering.
 */
bool Star::Mergable(Star a) {
  if (IsIndividualStarFamily() || a.IsIndividualStarFamily() ||
      enzo::abs(static_cast<int>(type)) == PARTICLE_TYPE_NEUTRON_STAR_BINARY ||
      enzo::abs(static_cast<int>(a.type)) == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
    return false;
  }
  return type == a.type && type < 0;
}
bool Star::Mergable(Star *a) {
  return this->Mergable(*a);
}

bool Star::MergableMBH(Star a) {
  return type == a.type && type == MBH;
}
bool Star::MergableMBH(Star *a) {
  return this->MergableMBH(*a);
}

/*
 * Returns squared Euclidean separation |pos - a.pos|^2 in code length units
 * without periodic boundary wrapping.
 */
Real Star::Separation2(Star a) {
  Real result = 0;
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    const Real dr = static_cast<Real>(pos[dim] - a.pos[dim]);
    result += dr * dr;
  }
  return result;
}
Real Star::Separation2(Star *a) {
  return this->Separation2(*a);
}

Real Star::Separation(Star a) {
  return std::sqrt(this->Separation2(a));
}
Real Star::Separation(Star *a) {
  return this->Separation(*a);
}

/*
 * Returns squared relative velocity |vel - a.vel|^2 in code velocity units.
 */
Real Star::RelativeVelocity2(Star a) {
  Real result = 0;
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    const Real dv = vel[dim] - a.vel[dim];
    result += dv * dv;
  }
  return result;
}
Real Star::RelativeVelocity2(Star *a) {
  return this->RelativeVelocity2(*a);
}

/*
 * Copies this Star back into its matching RankStarTable record on the local
 * rank and marks it dirty for particle-store mirroring.
 */
void Star::CopyToGrid() {
  if (CurrentGrid != NULL) {
    auto &table = enzo::particles::RankStarTable::instance();
    const int idx = table.find_index_by_id(Identifier);
    if (idx >= 0) {
      table.star_to_record(*this, idx, true);
    }
  }
}

/*
 * Refreshes pos and vel (code units) from RankParticleStore when store-backed,
 * or from CurrentGrid host particle arrays otherwise.
 */
void Star::UpdatePositionVelocity(void) {
  LCAPERF_START("star_UpdatePositionVelocity");
  if (CurrentGrid != NULL && type != 0 && type != enzo::particles::kDeletedParticleType) {
    if (CurrentGrid->IsStoreBackedParticleSlice() &&
        enzo::particles::RankParticleStore::instance().read_special_kinematics(
            Identifier, CurrentGrid, pos, vel)) {
      LCAPERF_STOP("star_UpdatePositionVelocity");
      return;
    }
    CurrentGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    int _id = -1;
    for (int i = 0; i < CurrentGrid->NumberOfParticles; i++) {
      if (Identifier == CurrentGrid->ParticleNumber[i]) {
        _id = i;
        break;
      }
    }
    assert(_id >= 0);
    for (int dim = 0; dim < MAX_DIMENSION; dim++) {
      pos[dim] = (dim < CurrentGrid->GridRank) ? CurrentGrid->ParticlePosition[dim][_id] : FLOAT(0);
      vel[dim] = (dim < CurrentGrid->GridRank) ? CurrentGrid->ParticleVelocity[dim][_id] : Real(0);
    }
  }
  LCAPERF_STOP("star_UpdatePositionVelocity");
}

/*
 * Syncs kinematics, grid location, BirthTime, scaled LifeTime, Metallicity, and
 * (for PARTICLE_TYPE_STAR) Mass (Msun) from `_grid` slot `_id` on `_level`,
 * restoring individual-star/binary metadata if present.
 */
void Star::CopyFromParticle(grid *_grid, int _id, int _level) {
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    pos[dim] = (dim < _grid->GridRank) ? _grid->ParticlePosition[dim][_id] : static_cast<FLOAT>(0);
    vel[dim] = (dim < _grid->GridRank) ? _grid->ParticleVelocity[dim][_id] : static_cast<Real>(0);
  }
  CurrentGrid = _grid;
  level = _level;
  GridID = _grid->ID;
  BirthTime = (NumberOfParticleAttributes > 0 && _grid->ParticleAttribute[0] != NULL)
                  ? static_cast<FLOAT>(_grid->ParticleAttribute[0][_id])
                  : BirthTime;
  if (NumberOfParticleAttributes > 1 && _grid->ParticleAttribute[1] != NULL) {
    LifeTime = enzo::star::ActiveStarLifetimeFactor(type, UseMagneticSupernovaFeedback != 0) *
               _grid->ParticleAttribute[1][_id];
  }
  if (NumberOfParticleAttributes > 2 && _grid->ParticleAttribute[2] != NULL) {
    Metallicity = _grid->ParticleAttribute[2][_id];
  }
  if (type == PARTICLE_TYPE_STAR) {
    Mass = _grid->ParticleMass[_id];
    this->ConvertMassToSolar();
  }
  const int abs_t = enzo::abs(static_cast<int>(type));
  if (IsIndividualStarFamily() || HasBinaryState() || abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
    RestoreIndividualStarMetadataFromParticle(_grid, _id);
  }
}

/*
 * Restores progenitor BirthMass (Msun), SNIaChannel, PopIIIFlag, binary
 * companion/remnant metadata, and WindMassEjected from ParticleAttribute[3] and
 * RankStarChemicalTable, then populates ZAMS photospheric properties on host.
 */
void Star::RestoreIndividualStarMetadataFromParticle(const grid *_grid, int _id) {
  const int abs_t = enzo::abs(static_cast<int>(type));
  const bool already_has_binary_fields =
      (BinaryStage != 0U || SecondaryBirthMass > static_cast<Real>(0));
  if (!already_has_binary_fields && NumberOfParticleAttributes > 3 &&
      _grid->ParticleAttribute[3] != NULL &&
      _grid->ParticleAttribute[3][_id] > static_cast<Real>(0)) {
    BirthMass = _grid->ParticleAttribute[3][_id];
  }
  const auto *chem_hdr = enzo::particles::RankStarChemicalTable::instance().find_header(Identifier);
  if (chem_hdr != nullptr) {
    const enzo::particles::StarProgenitorMetaPOD meta = chem_hdr->progenitor_meta();
    if (meta.birth_mass_msun > static_cast<Real>(0)) {
      BirthMass = meta.birth_mass_msun;
    }
    SNIaChannel = meta.snia_channel;
    if (meta.pop3_flag != 0U) {
      PopIIIFlag = 1U;
    }
    // Restore Pop III binary companion and remnant state unless already populated on Star.
    if (!already_has_binary_fields &&
        (chem_hdr->binary_stage != 0U ||
         chem_hdr->secondary_birth_mass_msun > static_cast<Real>(0))) {
      SecondaryBirthMass = chem_hdr->secondary_birth_mass_msun;
      RemnantMass1 = chem_hdr->remnant_mass1_msun;
      RemnantMass2 = chem_hdr->remnant_mass2_msun;
      BinaryStage = chem_hdr->binary_stage;
      PrimaryRemnantKind = chem_hdr->primary_remnant_kind;
      SecondaryRemnantKind = chem_hdr->secondary_remnant_kind;
      OriginIndividualStar = chem_hdr->origin_individual_star;
      if (type == -PopIII && HasBinaryState() && BirthMass > static_cast<Real>(0)) {
        FinalMass = BirthMass + SecondaryBirthMass;
      }
    }
  }
  if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR && BirthMass > Mass) {
    WindMassEjected = BirthMass - Mass;
  }
  if (abs_t == PARTICLE_TYPE_INDIVIDUAL_STAR) {
    EnsureIndividualStarProperties();
  }
}

/*
 * Prints star identifier, kinematics (code units), accretion history, age and
 * lifetime, metallicity, and masses (Msun) to stdout for diagnostics.
 */
void Star::PrintInfo(void) {
  enzo::print("[P{}] Star {}: pos = {:f} {:f} {:f}, vel = {:f} {:f} {:f}\n", MyProcessorNumber,
              Identifier, pos[0], pos[1], pos[2], vel[0], vel[1], vel[2]);
  enzo::print("\t delta_vel = {:f} {:f} {:f}\n", delta_vel[0], delta_vel[1], delta_vel[2]);
  enzo::print("\t naccr = {}", naccretions);
  if (naccretions > 0 && accretion_rate != NULL && accretion_time != NULL) {
    enzo::print(", accr_rate[0] = {:g}, accr_time[0] = {}\n", accretion_rate[0],
                enzo::full_prec(accretion_time[0]));
  } else {
    enzo::print("\n");
  }
  enzo::print("\t birthtime = {:f}, lifetime = {:f}\n", BirthTime, LifeTime);
  enzo::print("\t Z = {:g}, deltaZ = {:g}\n", Metallicity, deltaZ);
  enzo::print("\t mass = {:g}, dmass = {:g}, fmass = {:g}, type = {}, grid {}, lvl {}\n", Mass,
              DeltaMass, FinalMass, type, GridID, level);
  enzo::print("\t FeedbackFlag = {}\n", FeedbackFlag);
  enzo::print("\t accreted_angmom = {:f} {:f} {:f}\n", accreted_angmom[0], accreted_angmom[1],
              accreted_angmom[2]);
  enzo::print("\t this = {:p}, PrevStar = {:p}, NextStar = {:p}\n", static_cast<const void *>(this),
              static_cast<const void *>(PrevStar), static_cast<const void *>(NextStar));
}

#ifdef TRANSFER
/*
 * Allocates and populates a RadiationSourceEntry from this star's type,
 * lifetime, creation time, and periodically wrapped code position.
 */
RadiationSourceEntry *Star::RadiationSourceInitialize(void) {
  RadiationSourceEntry *source = new RadiationSourceEntry;
  source->PreviousSource = GlobalRadiationSources;
  source->NextSource = GlobalRadiationSources->NextSource;
  source->SuperSource = NULL;
  source->GridID = GridID;
  source->GridLevel = level;
  source->Type = type;
  source->LifeTime = LifeTime;
  source->CreationTime = BirthTime;
  source->AddedEmissivity = false;
  source->Position = new FLOAT[3];
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    if (IsDomainPeriodicAxis(dim) && pos[dim] < DomainLeftEdge[dim]) {
      source->Position[dim] = pos[dim] + DomainRightEdge[dim] - DomainLeftEdge[dim];
    } else if (IsDomainPeriodicAxis(dim) && pos[dim] >= DomainRightEdge[dim]) {
      source->Position[dim] = pos[dim] - DomainRightEdge[dim] + DomainLeftEdge[dim];
    } else {
      source->Position[dim] = pos[dim];
    }
  }
  return source;
}
#endif
