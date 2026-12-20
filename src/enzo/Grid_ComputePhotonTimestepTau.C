#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (COMPUTE TIME STEP FOR RADIATIVE TRANSFER)
/
/  written by: John Wise
/  date:       September, 2009
/  modified1:  TA+JHW (July, 2010) -- compute maximum change in 
/              intensity, which is proportional to the I-front velocity.
/
/  PURPOSE: Calculates the photon timestep by restricting the change in
/           intensity to 50% in cells, so we capture the I-front evolution
/           correctly.
/
/  RETURNS:
/    dt   - photon timestep
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "RadiativeTransferParameters.h"
#include "phys_constants.h"
#include "EnzoScratchPool.h"
#include "cooling/RateCoolKernels.h"

#define MAX_CHANGE 0.5

Real grid::ComputePhotonTimestepTau(Real DensityUnits, Real LengthUnits, Real VelocityUnits,
                                    Real aye) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return huge_number;

  //  if (this->HasRadiation == FALSE)
  //    return huge_number;

  int i, j, k, index;
  Real dt = huge_number, this_dt, sigma_dx;

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.require_species = true;
  opts.include_rt = true;
  opts.include_units = true;
  opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtGridTime;
  opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtHalfStep;
  const auto ctx = this->BuildPhysicsContext(opts);
  const int size = ctx.size;
  const int DeNum = ctx.species.De;
  const int HINum = ctx.species.HI;
  const int HIINum = ctx.species.HII;
  const int kphHINum = ctx.rt.kphHI;
  const FLOAT a = ctx.units.a;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  /* Compute temperature field */

  enzo::ScratchScope scratch;
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
  this->ComputeTemperatureField(temperature);

  int nbins;
  Real HIIdot, a3inv, a6inv, kr1, kr2, tau;
  Real logtem0, logtem9, dlogtem;

  a3inv = 1.0 / (a * a * a);
  a6inv = a3inv * a3inv;

  const Real *k1_tab = RateData.k1;
  const Real *k2_tab = RateData.k2;
#ifdef USE_GRACKLE
  const double *k1_g = NULL;
  const double *k2_g = NULL;
  if (grackle_data->use_grackle == TRUE) {
    logtem0 = log(grackle_data->TemperatureStart);
    logtem9 = log(grackle_data->TemperatureEnd);
    nbins = grackle_data->NumberOfTemperatureBins;
    dlogtem = (logtem9 - logtem0) / Real(nbins - 1);
    k1_g = grackle_rates.k1;
    k2_g = grackle_rates.k2;
  } else
#endif
  {
    logtem0 = log(RateData.TemperatureStart);
    logtem9 = log(RateData.TemperatureEnd);
    nbins = RateData.NumberOfTemperatureBins;
    dlogtem = (logtem9 - logtem0) / Real(nbins - 1);
  }

  // Absorb all unit conversions into this factor, so we only have to
  // multiple by density.
  sigma_dx =
      Real(sigmaHI * double(LengthUnits) * double(DensityUnits) / mh * double(CellWidth[0][0]));

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        /* Remember to convert densities from comoving to proper. */

        if (BaryonField[kphHINum][index] > 0) {
          // optical depth in a cell
          tau = sigma_dx * BaryonField[HINum][index];

#ifdef USE_GRACKLE
          if (k1_g != NULL) {
            kr1 = Real(enzo::cooling::interp_log_temp_rate(k1_g, double(temperature[index]),
                                                           double(logtem0), double(logtem9),
                                                           double(dlogtem), nbins));
            kr2 = Real(enzo::cooling::interp_log_temp_rate(k2_g, double(temperature[index]),
                                                           double(logtem0), double(logtem9),
                                                           double(dlogtem), nbins));
          } else
#endif
          {
            kr1 = enzo::cooling::interp_log_temp_rate(k1_tab, temperature[index], logtem0, logtem9,
                                                      dlogtem, nbins);
            kr2 = enzo::cooling::interp_log_temp_rate(k2_tab, temperature[index], logtem0, logtem9,
                                                      dlogtem, nbins);
          }

          HIIdot = a6inv * (kr1 * BaryonField[HINum][index] * BaryonField[DeNum][index] -
                            kr2 * BaryonField[HIINum][index] * BaryonField[DeNum][index]) +
                   a3inv * BaryonField[HINum][index] * BaryonField[kphHINum][index];

          this_dt = MAX_CHANGE * BaryonField[HINum][index] / (HIIdot * enzo::min(tau, 1.0));
          if (this_dt > 0)
            dt = enzo::min(dt, this_dt);
#ifdef UNUSED
          if (this_dt > 0) {
            if (this_dt < dt) {
              dt = this_dt;
              enzo::print(
                  "dtPhoton: ijk = {} {} {}, dt={:g}, tau={:g}, HIIdot={:g}, HI={:g}, kph={:g}\n",
                  i, j, k, this_dt, tau, HIIdot, BaryonField[HINum][index],
                  BaryonField[kphHINum][index]);
            }
          }
#endif /* UNUSED */

        }  // ENDIF radiation

      }  // ENDFOR i
    }  // ENDFOR j

  return dt;
}
#undef MAX_CHANGE
