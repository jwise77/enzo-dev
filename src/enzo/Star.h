/*-*-C++-*-*/
/***********************************************************************
/
/  STAR PARTICLE STRUCTURE
/
/  written by: John Wise
/  date:       September, 2005
/  modified1:  John Wise
/  date:       March, 2009 (converted into a class)
/
************************************************************************/
#ifndef __STAR_H
#define __STAR_H

#include <cstdint>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

class Star {
 private:
  grid *CurrentGrid;
  FLOAT pos[MAX_DIMENSION];
  Real vel[MAX_DIMENSION];
  Real delta_vel[MAX_DIMENSION];
  int naccretions;
  Real *accretion_rate;   // prescribed Mdot(t) [Msun / s] (points to inline or heap)
  FLOAT *accretion_time;  // corresponding time for Mdot(t) (points to inline or heap)
  Real accr_rate_inline_[2];
  FLOAT accr_time_inline_[2];
  Real last_accretion_rate;
  Real Mass;       // Msun (Real precision)
  Real FinalMass;  // Msun (Real precision)
  Real DeltaMass;  // Msun (to be added to ParticleMass[])
  FLOAT BirthTime;
  Real LifeTime;
  Real Metallicity;
  Real deltaZ;
  int FeedbackFlag;
  PINT Identifier;
  int level;
  int GridID;
  bool AddedEmissivity;
  star_type type;
  Real accreted_angmom[MAX_DIMENSION];  // used for MBH_JETS feedback
  Real NotEjectedMass;                  // Msun (Real precision), used for MBH_JETS feedback
  PINT MergedIntoID;
  int OriginalTypeForLedger;
  std::uint8_t DeletionReason;

  // Individual-star & Pop III binary/NSM runtime sidecar state
  // (0 B overhead on StarRecordPOD in RankStarTable)
  Real BirthMass;
  Real WindMassEjected;
  Real SNMassEjected;
  Real SecondaryBirthMass;
  Real RemnantMass1;
  Real RemnantMass2;
  double TeffK;
  double RadiusCm;
  double SurfaceGravityCgs;
  double LuminosityLsun;
  double AgbStartSec;
  std::int8_t SNIaChannel;  // -1 = none, 0 = DDS, 1 = sCh, 2 = SDS, 3 = HeRS
  std::uint8_t PopIIIFlag;  // 1 if Pop III progenitor
  std::uint8_t IndivPropsValid;
  std::uint8_t BinaryStage;           // enzo::star::PopIIIBinaryStage
  std::uint8_t PrimaryRemnantKind;    // enzo::star::PopIIIRemnantKind
  std::uint8_t SecondaryRemnantKind;  // enzo::star::PopIIIRemnantKind
  std::uint8_t OriginIndividualStar;  // 1 if IndividualStarPopIII, 0 if classic PopIII

  void FreeAccretionSchedule(void) noexcept;

  friend class grid;

 public:
  Star *NextStar;
  Star *PrevStar;

  // Constructors and destructor
  Star();
  Star(grid *_grid, int _id, int _level);
  Star(const Star &a);
  ~Star();

  // Operators
  Star &operator=(const Star &a);
  Star operator+(Star a);
  Star operator+=(Star a);
  Star *copy(void);

  FLOAT Time;

  // Inline POD load & const inspectors for RankStarTable (0 heap allocs for naccretions <= 2)
  void SetAccretionSchedule(int count, const FLOAT *times, const Real *rates);
  void SetSingleAccretionSample(FLOAT sample_time, Real sample_rate) noexcept;
  void LoadFromPODFields(grid *cur_grid, PINT id, int stype, int fb_flag, int lvl, int gid,
                         const FLOAT p[3], const Real v[3], const Real dv[3], const Real angmom[3],
                         Real mass_msun, Real final_mass_msun, Real delta_mass_msun,
                         Real not_ej_msun, FLOAT birth_t, Real life_t, Real z_metal, Real dz_metal,
                         Real last_mdot, bool added_emis, int nacc, const FLOAT *acc_t,
                         const Real *acc_r);
  void LoadIndividualSidecarFields(Real birth_mass_msun, Real wind_ej_msun, Real sn_ej_msun,
                                   double teff_k, double radius_cm, double surf_grav_cgs,
                                   double lum_lsun, double agb_start_s, std::int8_t snia_ch,
                                   std::uint8_t pop3_fl, std::uint8_t props_valid,
                                   Real secondary_birth_mass_msun = static_cast<Real>(0),
                                   Real remnant_mass1_msun = static_cast<Real>(0),
                                   Real remnant_mass2_msun = static_cast<Real>(0),
                                   std::uint8_t binary_stage = 0, std::uint8_t primary_rem_kind = 0,
                                   std::uint8_t secondary_rem_kind = 0,
                                   std::uint8_t origin_indiv = 0) noexcept;
  bool IsIndividualStarFamily(void) const noexcept;
  bool HasBinaryState(void) const noexcept {
    return BinaryStage != 0U || SecondaryBirthMass > static_cast<Real>(0) || type == NSBinary ||
           type == -NSBinary;
  }
  bool NeedsStarSidecar(void) const noexcept {
    return IsIndividualStarFamily() || HasBinaryState();
  }
  void EnsureIndividualStarProperties(void);

  Real GetBirthMassValue(void) const noexcept { return BirthMass; }
  Real ReturnBirthMass(void) const noexcept { return BirthMass; }
  void SetBirthMass(Real v) noexcept { BirthMass = v; }
  Real GetSecondaryBirthMassValue(void) const noexcept { return SecondaryBirthMass; }
  void SetSecondaryBirthMass(Real v) noexcept { SecondaryBirthMass = v; }
  Real GetRemnantMass1Value(void) const noexcept { return RemnantMass1; }
  void SetRemnantMass1(Real v) noexcept { RemnantMass1 = v; }
  Real GetRemnantMass2Value(void) const noexcept { return RemnantMass2; }
  void SetRemnantMass2(Real v) noexcept { RemnantMass2 = v; }
  std::uint8_t GetBinaryStageValue(void) const noexcept { return BinaryStage; }
  void SetBinaryStage(std::uint8_t s) noexcept { BinaryStage = s; }
  std::uint8_t GetPrimaryRemnantKindValue(void) const noexcept { return PrimaryRemnantKind; }
  void SetPrimaryRemnantKind(std::uint8_t k) noexcept { PrimaryRemnantKind = k; }
  std::uint8_t GetSecondaryRemnantKindValue(void) const noexcept { return SecondaryRemnantKind; }
  void SetSecondaryRemnantKind(std::uint8_t k) noexcept { SecondaryRemnantKind = k; }
  std::uint8_t GetOriginIndividualStarValue(void) const noexcept { return OriginIndividualStar; }
  void SetOriginIndividualStar(std::uint8_t o) noexcept { OriginIndividualStar = o; }
  Real GetWindMassEjectedValue(void) const noexcept { return WindMassEjected; }
  Real ReturnWindMassEjected(void) const noexcept { return WindMassEjected; }
  void SetWindMassEjected(Real v) noexcept { WindMassEjected = v; }
  void AddWindMassEjected(Real dm) noexcept { WindMassEjected += dm; }
  Real GetSNMassEjectedValue(void) const noexcept { return SNMassEjected; }
  Real ReturnSNMassEjected(void) const noexcept { return SNMassEjected; }
  void SetSNMassEjected(Real v) noexcept { SNMassEjected = v; }
  void AddSNMassEjected(Real dm) noexcept { SNMassEjected += dm; }
  double GetTeffKValue(void) const noexcept { return TeffK; }
  double GetRadiusCmValue(void) const noexcept { return RadiusCm; }
  double GetSurfaceGravityCgsValue(void) const noexcept { return SurfaceGravityCgs; }
  double GetLuminosityLsunValue(void) const noexcept { return LuminosityLsun; }
  double GetAgbStartSecValue(void) const noexcept { return AgbStartSec; }
  std::int8_t GetSNIaChannelValue(void) const noexcept { return SNIaChannel; }
  void SetSNIaChannel(std::int8_t ch) noexcept { SNIaChannel = ch; }
  std::uint8_t GetPopIIIFlagValue(void) const noexcept { return PopIIIFlag; }
  void SetPopIIIFlag(std::uint8_t f) noexcept { PopIIIFlag = f; }
  bool IsPopIIIProgenitor(void) const noexcept {
    return PopIIIFlag != 0 || type == IndividualStarPopIII || type == -IndividualStarPopIII ||
           type == PopIII || type == -PopIII || type == NSBinary || type == -NSBinary;
  }
  std::uint8_t GetIndivPropsValidValue(void) const noexcept { return IndivPropsValid; }

  const grid *GetCurrentGridPtr(void) const noexcept { return CurrentGrid; }
  const FLOAT *GetPositionPtr(void) const noexcept { return pos; }
  const Real *GetVelocityPtr(void) const noexcept { return vel; }
  const Real *GetDeltaVelocityPtr(void) const noexcept { return delta_vel; }
  const Real *GetAccretedAngMomPtr(void) const noexcept { return accreted_angmom; }
  int GetNumAccretions(void) const noexcept { return naccretions; }
  const FLOAT *GetAccretionTimePtr(void) const noexcept { return accretion_time; }
  const Real *GetAccretionRatePtr(void) const noexcept { return accretion_rate; }
  Real GetLastAccretionRateValue(void) const noexcept { return last_accretion_rate; }
  Real GetMassValue(void) const noexcept { return Mass; }
  Real GetFinalMassValue(void) const noexcept { return FinalMass; }
  Real GetDeltaMassValue(void) const noexcept { return DeltaMass; }
  Real GetNotEjectedMassValue(void) const noexcept { return NotEjectedMass; }
  FLOAT GetBirthTimeValue(void) const noexcept { return BirthTime; }
  Real GetLifetimeValue(void) const noexcept { return LifeTime; }
  Real GetMetallicityValue(void) const noexcept { return Metallicity; }
  Real GetDeltaZValue(void) const noexcept { return deltaZ; }
  PINT GetIDValue(void) const noexcept { return Identifier; }
  star_type GetTypeValue(void) const noexcept { return type; }
  int GetFeedbackFlagValue(void) const noexcept { return FeedbackFlag; }
  int GetLevelValue(void) const noexcept { return level; }
  int GetGridIDValue(void) const noexcept { return GridID; }
  bool GetEmissivityFlagValue(void) const noexcept { return AddedEmissivity; }

  // Routines
  star_type ReturnType(void) { return type; }
  void SetType(star_type t) noexcept { type = t; }
  PINT ReturnID(void) { return Identifier; }
  void SetID(PINT id) noexcept { Identifier = id; }
  Real ReturnMass(void) { return Mass; }
  void SetMass(Real value) noexcept { Mass = value; }
  FLOAT ReturnBirthTime(void) { return BirthTime; }
  void SetBirthTime(FLOAT value) noexcept { BirthTime = value; }
  Real ReturnFinalMass(void) { return FinalMass; }
  void AssignFinalMass(Real value) { FinalMass = value; }
  Real ReturnAge(void) { return static_cast<Real>(Time - BirthTime); }
  Real ReturnLifetime(void) { return LifeTime; }
  void SetLifetime(Real value) noexcept { LifeTime = value; }
  FLOAT ReturnBirthtime(void) { return BirthTime; }
  Real ReturnMetallicity(void) const noexcept { return Metallicity; }
  void SetMetallicity(Real z) noexcept { Metallicity = z; }
  void SetDeltaZ(Real dz) noexcept { deltaZ = dz; }
  void SetDeltaVelocity(const Real dv[3]) noexcept {
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      delta_vel[d] = dv[d];
    }
  }
  int ReturnLevel(void) { return level; }
  void ReduceLevel(void) { level--; }
  void IncreaseLevel(void) { level++; }
  void SetLevel(int i) { level = i; }
  void SetGridID(int i) { GridID = i; }
  int ReturnGridID(void) const { return GridID; }
  int ReturnFeedbackFlag(void) { return FeedbackFlag; }
  grid *ReturnCurrentGrid(void) { return CurrentGrid; }
  void AssignCurrentGrid(grid *a) { this->CurrentGrid = a; }
  bool MarkedToDelete(void) { return type == TO_DELETE; }
  // Mark star for deletion (TO_DELETE) while recording its prior type, merge
  // target MergedIntoID (-1 if unmerged), and DeletionReason for ledger tracking.
  void MarkForDeletion(PINT merged_into_id = -1, std::uint8_t reason = 8) {
    if (type != TO_DELETE) {
      OriginalTypeForLedger = static_cast<int>(type);
    }
    MergedIntoID = merged_into_id;
    DeletionReason = reason;
    type = TO_DELETE;
  }
  PINT ReturnMergedIntoID(void) const noexcept { return MergedIntoID; }
  int ReturnOriginalTypeForLedger(void) const noexcept {
    return (type == TO_DELETE) ? OriginalTypeForLedger : static_cast<int>(type);
  }
  std::uint8_t ReturnDeletionReason(void) const noexcept { return DeletionReason; }
  void SetDeletionReason(std::uint8_t reason) noexcept { DeletionReason = reason; }
  void AddMass(Real dM) { Mass += dM; }
  bool HasAccretion(void) { return (DeltaMass > 0); }
  void ResetAccretion(void) { DeltaMass = 0.0; }
  void SetAccretionMass(const Real value) { DeltaMass = value; }
  void ResetNotEjectedMass(void) { NotEjectedMass = 0.0; }
  Real ReturnNotEjectedMass(void) { return NotEjectedMass; }
  void AddNotEjectedMass(Real dM) noexcept { NotEjectedMass += dM; }
  void ResetAccretionPointers(void) noexcept { FreeAccretionSchedule(); }
  bool IsActive(void) { return type >= 0; }
  bool IsUnborn(void) { return type < 0; }
  bool ReturnEmissivityFlag(void) { return AddedEmissivity; }
  void AddEmissivityFlag(void) { this->AddedEmissivity = true; }
  FLOAT *ReturnPosition(void) { return pos; }
  Real *ReturnVelocity(void) { return vel; }
  Real *ReturnAccretedAngularMomentum(void) { return accreted_angmom; }
  Real ReturnLastAccretionRate(void) { return last_accretion_rate; }
  void SetLastAccretionRate(Real v) noexcept { last_accretion_rate = v; }
  void MultiplyAccretionRate(Real &RecalibrateAccretingMassRatio);
  void ConvertAllMassesToSolar(void);
  void ConvertMassToSolar(void);
  void RestoreIndividualStarMetadataFromParticle(const grid *_grid, int _id);
  int CalculateMassAccretion(Real &BondiRadius, Real &density);
  Real CalculateMassLoss(const Real dt);
  int ComputePhotonRates(const Real TimeUnits, int &nbins, Real E[], double Q[]);
  int SetFeedbackFlag(FLOAT Time);
  void SetFeedbackFlag(int flag);
  int Accrete(void);
  int AccreteAngularMomentum(void);
  int SubtractAccretedMassFromCell(void);
  void Merge(Star a);
  void Merge(Star *a);
  bool Mergable(Star a);
  bool Mergable(Star *a);
  bool MergableMBH(Star a);
  bool MergableMBH(Star *a);
  Real Separation(Star a);
  Real Separation(Star *a);
  Real Separation2(Star a);
  Real Separation2(Star *a);
  Real RelativeVelocity2(Star a);
  Real RelativeVelocity2(Star *a);
  void UpdatePositionVelocity(void);
  void CopyFromParticle(grid *_grid, int _id, int _level);
  void AssignAccretedAngularMomentum(void);
  void CopyToGrid(void);
  void MirrorToParticle(void);
  bool IsARadiationSource(FLOAT Time);
  void ActivateNewStar(FLOAT Time, Real Timestep);
  bool ApplyFeedbackTrue(Real dt);
  int HitEndpoint(FLOAT Time);
  void PrintInfo(void);

  void CalculateFeedbackParameters(Real &Radius, Real RootCellWidth, Real SNe_dt,
                                   double &EjectaDensity, double &EjectaThermalEnergy,
                                   double &EjectaMetalDensity, Real DensityUnits, Real LengthUnits,
                                   Real TemperatureUnits, Real TimeUnits, Real VelocityUnits,
                                   Real dtForThisStar, FLOAT Time, bool &SphereCheck);
  int RemoveMassFromStarAfterFeedback(Real &Radius, double &EjectaDensity, Real DensityUnits,
                                      Real LengthUnits, int &CellsModified);

  int AssignFinalMassFromIMF(Real TimeUnits);

#ifdef TRANSFER
  RadiationSourceEntry *RadiationSourceInitialize(void);
#endif
};

void InsertStarAfter(Star *&Node, Star *&NewNode);
void DeleteStarList(Star *&Node);

namespace enzo::stars {
void InvalidateStarCache() noexcept;
std::uint64_t StarCacheEpoch() noexcept;
}  // namespace enzo::stars

#endif
