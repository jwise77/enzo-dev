/***********************************************************************
/
/  INDIVIDUAL STAR WIND, AGB, CCSN, 4-CHANNEL SNIa, & POP III FEEDBACK
/
/  PURPOSE:
/    Computes table-driven mass, thermal/kinetic energy, H & He ejecta,
/    arbitrary-element (Z = 3..92) yields, and nucleosynthetic channel
/    tracer masses for OB/AGB stellar winds, Limongi & Chieffi (2018)
/    core-collapse supernovae, Thielemann et al. (1986) W7 Type Ia
/    supernovae (with Ruiter et al. 2011 4-channel tags), and Heger &
/    Woosley (2002, 2010) Pop III CCSN / PISN explosions, ready for
/    1-pass cell-parallel multi-grid injection via DistributedSphereEngine.
/
************************************************************************/

#ifndef ENZO_STAR_INDIVIDUAL_STAR_FEEDBACK_H_
#define ENZO_STAR_INDIVIDUAL_STAR_FEEDBACK_H_

#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"

class Star;

namespace enzo::star {

struct IndividualStarFeedbackEvent {
  Real radius_code = static_cast<Real>(0);
  double ejecta_mass_msun = 0.0;
  double wind_mass_msun = 0.0;
  double sn_mass_msun = 0.0;
  double total_energy_erg = 0.0;
  double kinetic_fraction = 0.0;  // in [0, 1] according to IndividualStarFeedbackMode
  double ejecta_metal_msun = 0.0;
  double ejecta_h_msun = 0.0;
  double ejecta_he_msun = 0.0;
  bool completed_sn = false;
  bool zero_remnant_mass = false;           // true for Type Ia SN & Pop III PISN
  std::vector<double> channel_yields_msun;  // aligned 1:1 with BuildIndividualStarYieldChannels()
};

// Returns the active list of baryon field_types populated by IndividualStarFeedbackEvent
// (Metallicity, tracked primary elements Z>=3, optional Pop III elements Z>=3, and enabled
// nucleosynthetic channel tracers).
std::vector<field_type> BuildIndividualStarYieldChannels();

// Computes feedback radius [code length] for an individual star on star_level.
Real ComputeIndividualStarFeedbackRadiusCode(Real star_level_dx, Real length_units) noexcept;

// Single-source feedback radius [code length] shared by StarParticleAddFeedback and
// EvaluateAndAdvanceIndividualStarFeedback across IndividualStar*, classic PopIII, and NSBinary
// (classic PopIII and classic-origin NSBinary use max(PopIIISupernovaRadius, 3.5*dx);
// IndividualStar* and individual-origin NSBinary use ComputeIndividualStarFeedbackRadiusCode).
Real ComputeMultiElementFeedbackRadiusCode(const Star &star, Real star_level_dx,
                                           Real length_units) noexcept;

// Evaluates wind and/or supernova ejecta properties for `star` over `dt_code`, updating
// `star`'s mass, WindMassEjected / SNMassEjected counters, and FeedbackFlag on completion.
// Returns true if non-zero mass or energy should be injected into the hierarchy.
bool EvaluateAndAdvanceIndividualStarFeedback(Star &star, FLOAT time_now, Real dt_code,
                                              Real star_level_dx, Real density_units,
                                              Real length_units, Real time_units,
                                              Real velocity_units,
                                              const std::vector<field_type> &yield_channels,
                                              IndividualStarFeedbackEvent &out_event);

// Verifies cumulative wind and supernova mass ejection against yield table totals.
void CheckIndividualStarMassEjectionValidity(const Star &star);

}  // namespace enzo::star

#endif  // ENZO_STAR_INDIVIDUAL_STAR_FEEDBACK_H_
