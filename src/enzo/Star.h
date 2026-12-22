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
/  PURPOSE:
/
************************************************************************/
#ifndef __STAR_H
#define __STAR_H

#include "typedefs.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "StarBuffer.h"

class Star {
 private:
  grid *CurrentGrid;
  FLOAT pos[MAX_DIMENSION];
  Real vel[MAX_DIMENSION];
  Real delta_vel[MAX_DIMENSION];
  int naccretions;
  Real *accretion_rate;  // prescribed Mdot(t) [Msun / s]
  Real last_accretion_rate;
  FLOAT *accretion_time;  // corresponding time for Mdot(t)
  double Mass;            // Msun
  double FinalMass;       // Msun
  Real DeltaMass;         // Msun (to be added to ParticleMass[])
  Real BirthTime;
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
  double NotEjectedMass;                // Msun, used for MBH_JETS feedback
  PINT MergedIntoID;
  int OriginalTypeForLedger;
  std::uint8_t DeletionReason;

  friend class grid;

 public:
  Star *NextStar;
  Star *PrevStar;

  // Constructors and destructor
  Star();
  Star(grid *_grid, int _id, int _level);
  Star(StarBuffer *buffer, int n);
  Star(StarBuffer buffer);
  ~Star();

  // Operators
  void operator=(Star a);
  Star operator+(Star a);
  Star operator+=(Star a);
  Star *copy(void);

  FLOAT Time;

  // Routines
  star_type ReturnType(void) { return type; };
  PINT ReturnID(void) { return Identifier; };
  double ReturnMass(void) { return Mass; };
  Real ReturnBirthTime(void) { return BirthTime; };
  double ReturnFinalMass(void) { return FinalMass; };
  void AssignFinalMass(double value) { FinalMass = value; };
  Real ReturnAge(void) { return (Time - BirthTime); };
  Real ReturnLifetime(void) { return LifeTime; };
  Real ReturnBirthtime(void) { return BirthTime; };
  int ReturnLevel(void) { return level; };
  void ReduceLevel(void) { level--; };
  void IncreaseLevel(void) { level++; };
  void SetLevel(int i) { level = i; };
  void SetGridID(int i) { GridID = i; };
  int ReturnGridID(void) const { return GridID; };
  int ReturnFeedbackFlag(void) { return FeedbackFlag; };
  grid *ReturnCurrentGrid(void) { return CurrentGrid; };
  void AssignCurrentGrid(grid *a) { this->CurrentGrid = a; };
  bool MarkedToDelete(void) { return type == TO_DELETE; };
  void MarkForDeletion(PINT merged_into_id = -1, std::uint8_t reason = 8) {
    if (type != TO_DELETE) {
      OriginalTypeForLedger = static_cast<int>(type);
    }
    MergedIntoID = merged_into_id;
    DeletionReason = reason;
    type = TO_DELETE;
  };
  PINT ReturnMergedIntoID(void) const noexcept { return MergedIntoID; }
  int ReturnOriginalTypeForLedger(void) const noexcept {
    return (type == TO_DELETE) ? OriginalTypeForLedger : static_cast<int>(type);
  }
  std::uint8_t ReturnDeletionReason(void) const noexcept { return DeletionReason; }
  void SetDeletionReason(std::uint8_t reason) noexcept { DeletionReason = reason; }
  void AddMass(double dM) { Mass += dM; };
  bool HasAccretion(void) { return (DeltaMass > 0); };
  void ResetAccretion(void) { DeltaMass = 0.0; };
  void SetAccretionMass(const Real value) { DeltaMass = value; };
  void ResetNotEjectedMass(void) { NotEjectedMass = 0.0; };
  double ReturnNotEjectedMass(void) { return NotEjectedMass; };
  void ResetAccretionPointers(void) {
    accretion_rate = NULL;
    accretion_time = NULL;
  }
  bool IsActive(void) { return type >= 0; }
  bool IsUnborn(void) { return type < 0; }
  bool ReturnEmissivityFlag(void) { return AddedEmissivity; };
  void AddEmissivityFlag(void) { this->AddedEmissivity = true; };
  FLOAT *ReturnPosition(void) { return pos; }
  Real *ReturnVelocity(void) { return vel; }
  Real *ReturnAccretedAngularMomentum(void) { return accreted_angmom; }
  Real ReturnLastAccretionRate(void) { return last_accretion_rate; }
  void MultiplyAccretionRate(Real &RecalibrateAccretingMassRatio);
  void ConvertAllMassesToSolar(void);
  void ConvertMassToSolar(void);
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
  void DeleteCopyInGrid(void);
  int DeleteCopyInGridGlobal(LevelHierarchyEntry *LevelArray[]);
  void CopyToGrid(void);
  void MirrorToParticle(void);
  bool IsARadiationSource(FLOAT Time);
  int DeleteParticle(LevelHierarchyEntry *LevelArray[]);
  int DisableParticle(LevelHierarchyEntry *LevelArray[]);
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

  int FindFeedbackSphere(LevelHierarchyEntry *LevelArray[], int level, Real &Radius,
                         double &EjectaDensity, double &EjectaThermalEnergy, int &SphereContained,
                         int &SkipMassRemoval, Real DensityUnits, Real LengthUnits,
                         Real TemperatureUnits, Real TimeUnits, Real VelocityUnits, FLOAT Time,
                         bool &MarkedSubgrids);

  int SphereContained(LevelHierarchyEntry *LevelArray[], int level, Real Radius);
  int AssignFinalMassFromIMF(Real TimeUnits);

#ifdef TRANSFER
  RadiationSourceEntry *RadiationSourceInitialize(void);
#endif

  Star *StarBufferToList(StarBuffer *buffer, int n);
  void StarListToBuffer(StarBuffer *&result, int n);
  void StarToBuffer(StarBuffer *result);
};

namespace enzo::stars {
void InvalidateStarCache() noexcept;
std::uint64_t StarCacheEpoch() noexcept;
}  // namespace enzo::stars

#endif
