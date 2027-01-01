/***********************************************************************
/
/  COSMOLOGICAL NUCLEAR CUTOUT HANDOFF TRIGGER (ENZO4 -> PASTA-LRD)
/
/  PURPOSE:
/    Evaluates four physical handoff triggers (SMS mass/accretion, nuclear
/    star-cluster surface density, bolometric luminosity, and obscured BH
/    column inflow) to checkpoint Enzo 4.0 snapshots and emit a JSON-lines
/    trigger manifest (`nuclear_cutout_triggers.jsonl`) consumed by
/    `scripts/handoff/enzo4_to_pasta_cutout.py`.
/
************************************************************************/

#ifndef ENZO_NUCLEAR_CUTOUT_TRIGGER_H_
#define ENZO_NUCLEAR_CUTOUT_TRIGGER_H_

#include "preincludes.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

class ExternalBoundary;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;
#ifdef TRANSFER
class ImplicitProblemABC;
#endif

namespace enzo::handoff {

struct NuclearCutoutTriggerDecision {
  bool triggered = false;
  int priority = 0;  // 1=sms_accretion, 2=nsc_surface_density, 3=bolometric_lum, 4=bh_obscured
  const char *reason = "";
  double metric_value = 0.0;
  double metric_ratio = 0.0;
  PINT target_id = -1;
  Coord center_code[MAX_DIMENSION] = {static_cast<Coord>(0), static_cast<Coord>(0),
                                      static_cast<Coord>(0)};
  double bulk_vel_cgs[MAX_DIMENSION] = {0.0, 0.0, 0.0};
};

// Resets the internal cooldown timestamp for deterministic unit testing.
void ResetNuclearCutoutTriggerState() noexcept;

// Evaluates all four handoff triggers across the active hierarchy without writing I/O.
// Collective across MPI ranks; returns the rank-count-invariant winning trigger decision.
NuclearCutoutTriggerDecision EvaluateNuclearCutoutTriggers(LevelHierarchyEntry *LevelArray[],
                                                           const TopGridData &MetaData);

// Evaluates triggers, respects `NuclearCutoutMinIntervalMyr`, optionally forces a collective
// checkpoint dump via `Group_WriteAllData` when `!MetaData.WroteData`, and appends one JSONL
// record on `ROOT_PROCESSOR` to `NuclearCutoutManifestFilename`.
int MaybeTriggerNuclearCutoutDump(HierarchyEntry *TopGrid, LevelHierarchyEntry *LevelArray[],
                                  TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                                  ImplicitProblemABC *ImplicitSolver,
#endif
                                  int Restart);

}  // namespace enzo::handoff

#endif  // ENZO_NUCLEAR_CUTOUT_TRIGGER_H_
