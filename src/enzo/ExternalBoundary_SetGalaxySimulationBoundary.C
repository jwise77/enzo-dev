/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (SETS OUTFLOW BOUNDARY CONDITIONS FOR GAL SIM)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Munier Salem
/  date:       August, 2013
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <mutex>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoTableBroadcast.h"
#include "Grid.h"

namespace {
struct ICMRawRow {
  double time = 0.0;
  double density = 0.0;
  Real temperature = 0.0;
  double vx = 0.0;
  double vy = 0.0;
  double vz = 0.0;
};

std::mutex g_icm_mtx;
bool g_icm_raw_loaded = false;
int g_icm_expected_steps = 0;
std::vector<ICMRawRow> g_icm_raw_rows;

// Parse ICMinflow_data.in text into g_icm_raw_rows (raw CGS time, density, temperature
// in K, and velocity components vx, vy, vz). Lines starting with 'N' set NumberOfSteps
// and '#'-prefixed lines are skipped. Caller must hold g_icm_mtx; aborts via ENZO_FAIL
// if NumberOfSteps is missing or the file contains extra rows.
int ParseICMRawTableLocked(std::string_view text) {
  g_icm_raw_rows.clear();
  g_icm_expected_steps = 0;
  enzo::MemoryLineReader reader(text);
  char line[MAX_LINE_LENGTH];
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] == 'N') {
      enzo::read_param(line, "NumberOfSteps", g_icm_expected_steps);
      if (g_icm_expected_steps > 0) {
        g_icm_raw_rows.reserve(static_cast<std::size_t>(g_icm_expected_steps));
      }
    } else if (line[0] != '#') {
      if (g_icm_expected_steps <= 0 ||
          static_cast<int>(g_icm_raw_rows.size()) >= g_icm_expected_steps) {
        ENZO_FAIL("ICMinflow_data.in missing NumberOfSteps or has extra rows.\n");
      }
      ICMRawRow row;
      enzo::scan_values(line, row.time, row.density, row.temperature, row.vx, row.vy, row.vz);
      g_icm_raw_rows.push_back(row);
    }
  }
  g_icm_raw_loaded = true;
  return SUCCESS;
}
}  // namespace

// Load ICMinflow_data.in once on rank 0, broadcast its text via MPI, and parse it into
// g_icm_raw_rows under g_icm_mtx (idempotent once loaded). Collective across MPI ranks on
// first invocation; host-only.
int InitializeGalaxySimulationRPSWindTable() {
  std::lock_guard<std::mutex> lock(g_icm_mtx);
  if (g_icm_raw_loaded) {
    return SUCCESS;
  }
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast("ICMinflow_data.in", table_text)) {
    ENZO_FAIL("Erroring opening ICMinflow_data.in");
  }
  return ParseICMRawTableLocked(table_text);
}

/* function prototypes */

// Set the Left BoundaryValue of the chosen wave direction (set by
//  GalaxySimulationRPSWindSpeed) to the appropriate inflow boundary condition.

int ExternalBoundary::SetGalaxySimulationBoundary(FLOAT time) {
  if (0 == GalaxySimulationRPSWind)
    return SUCCESS;

  /* declarations */

  int i, j, dim, index;
  int NumberOfZones[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Real deltime, distance, pos[MAX_DIMENSION];

  /* Compute size of entire mesh. */

  int size = 1;
  for (dim = 0; dim < BoundaryRank; dim++)
    size = size * BoundaryDimension[dim];

  /* Find fields: density, total energy, velocity1-3. */

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  int DeNum = FindField(ElectronDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HINum = FindField(HIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HIINum = FindField(HIIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HeINum = FindField(HeIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HeIINum = FindField(HeIIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HeIIINum = FindField(HeIIIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HMNum = FindField(HMDensity, BoundaryFieldType, NumberOfBaryonFields);
  int H2INum = FindField(H2IDensity, BoundaryFieldType, NumberOfBaryonFields);
  int H2IINum = FindField(H2IIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int DINum = FindField(DIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int DIINum = FindField(DIIDensity, BoundaryFieldType, NumberOfBaryonFields);
  int HDINum = FindField(HDIDensity, BoundaryFieldType, NumberOfBaryonFields);

  /* Determine if we're using metallicity (as a color field) */
  int MetalNum = FindField(Metallicity, BoundaryFieldType, NumberOfBaryonFields);
  int UseMetallicityField = (MetalNum == -1) ? 0 : 1;

  /* Prepare unit-scaled ICM table locally once if GalaxySimulationRPSWind == 2
     (thread-safe and restart-deterministic without mutable function statics). */
  std::vector<double> icm_time, icm_dens, icm_etherm, icm_vx, icm_vy, icm_vz;
  if (GalaxySimulationRPSWind == 2) {
    std::lock_guard<std::mutex> lock(g_icm_mtx);
    if (!g_icm_raw_loaded) {
      std::string table_text;
      if (!enzo::read_text_file_local("ICMinflow_data.in", table_text)) {
        ENZO_FAIL("Erroring opening ICMinflow_data.in");
      }
      ParseICMRawTableLocked(table_text);
    }
    if (g_icm_raw_rows.empty()) {
      ENZO_FAIL("Error: ICMinflow_data.in contains no rows.\n");
    }

    Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    double MassUnits;
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, &MassUnits,
             time);
    const std::size_t nrows = g_icm_raw_rows.size();
    icm_time.resize(nrows);
    icm_dens.resize(nrows);
    icm_etherm.resize(nrows);
    icm_vx.resize(nrows);
    icm_vy.resize(nrows);
    icm_vz.resize(nrows);
    const double vel_scale = static_cast<double>(LengthUnits) / static_cast<double>(TimeUnits);
    for (std::size_t r = 0; r < nrows; r++) {
      const ICMRawRow &row = g_icm_raw_rows[r];
      icm_time[r] = row.time / static_cast<double>(TimeUnits);
      icm_dens[r] = row.density / static_cast<double>(DensityUnits);
      icm_vx[r] = row.vx / vel_scale;
      icm_vy[r] = row.vy / vel_scale;
      icm_vz[r] = row.vz / vel_scale;
      icm_etherm[r] = static_cast<double>(row.temperature) / static_cast<double>(TemperatureUnits) /
                      ((static_cast<double>(Gamma) - 1.0) * 0.6);
    }
  }

  /* set the appropriate BoundaryValues on the left side */

  for (dim = 0; dim < BoundaryRank; dim++)
    if (BoundaryDimension[dim] != 1) {
      /* If the BoundaryValue fields are missing, create them. */

      for (int field = 0; field < NumberOfBaryonFields; field++)
        if (BoundaryValue[field][dim][0] == NULL)
          BoundaryValue[field][dim][0] = new Real[size / BoundaryDimension[dim]];

      /* Compute quantities needed for boundary face loop (below). */

      int dim1, dim2;
      dim1 = (dim == 0) ? 1 : 0;
      dim2 = dim1 + 1;
      dim2 = (dim2 == dim) ? dim2 + 1 : dim2;
      for (i = 0; i < 3; i++) {
        NumberOfZones[i] = enzo::max(BoundaryDimension[i] - 2 * NumberOfGhostZones, 1);
        Offset[i] = enzo::min(NumberOfGhostZones, BoundaryDimension[i]) - 1;
      }
      pos[dim] = 0.0;

      /* Loop over the boundary face. */

      for (i = 0; i < BoundaryDimension[dim1]; i++)
        for (j = 0; j < BoundaryDimension[dim2]; j++) {
          /* Compute the index into the boundary value. */

          index = j * BoundaryDimension[dim1] + i;

          // update bndry type (needed for restart runs)
          for (int field = 0; field < NumberOfBaryonFields; ++field) {
            BoundaryType[field][dim][0][index] = inflow;   // left bnd
            BoundaryType[field][dim][1][index] = outflow;  // right bnd
          }

          /* Find the 3D vector from the corner to the current location. */

          pos[dim1] = (Real(i - Offset[dim1])) * (DomainRightEdge[dim1] - DomainLeftEdge[dim1]) /
                      Real(NumberOfZones[dim1]);
          pos[dim2] = (Real(j - Offset[dim2])) * (DomainRightEdge[dim2] - DomainLeftEdge[dim2]) /
                      Real(NumberOfZones[dim2]);

          /* Compute the distance along the wave propagation vector
           * |d| = |v_wind . x| / |v_wind| */

          Real vMag = std::sqrt(enzo::pow(GalaxySimulationRPSWindVelocity[0], Real(2)) +
                                enzo::pow(GalaxySimulationRPSWindVelocity[1], Real(2)) +
                                enzo::pow(GalaxySimulationRPSWindVelocity[2], Real(2)));
          distance = 0.0;
          if (vMag > 0.0)
            distance = std::fabs(GalaxySimulationRPSWindVelocity[0] * pos[0] +
                                 GalaxySimulationRPSWindVelocity[1] * pos[1] +
                                 GalaxySimulationRPSWindVelocity[2] * pos[2]) /
                       vMag;

          /* Compute arrival delay deterministically from current cell and time (no mutable static state). */
          const Real shock_speed =
              (GalaxySimulationRPSWindShockSpeed > 0.0) ? GalaxySimulationRPSWindShockSpeed : vMag;
          deltime = (shock_speed > 0.0) ? (static_cast<Real>(time) - distance / shock_speed -
                                           GalaxySimulationRPSWindDelay)
                                        : (static_cast<Real>(time) - GalaxySimulationRPSWindDelay);

          auto write_inflow_energies = [&](Real e_therm) {
            if (DualEnergyFormalism)
              BoundaryValue[GENum][dim][0][index] = e_therm;
            Real te = e_therm;
            if (HydroMethod != Zeus_Hydro) {
              if (BoundaryRank >= 1)
                te += Real(0.5) * BoundaryValue[Vel1Num][dim][0][index] *
                      BoundaryValue[Vel1Num][dim][0][index];
              if (BoundaryRank > 1)
                te += Real(0.5) * BoundaryValue[Vel2Num][dim][0][index] *
                      BoundaryValue[Vel2Num][dim][0][index];
              if (BoundaryRank > 2)
                te += Real(0.5) * BoundaryValue[Vel3Num][dim][0][index] *
                      BoundaryValue[Vel3Num][dim][0][index];
            }
            BoundaryValue[TENum][dim][0][index] = te;
          };

          if (1 == GalaxySimulationRPSWind) {
            /* Update bounds with simple shock wind */

            if (deltime > 0.0) {  // Shock has arrived, set post-shock values
              BoundaryValue[DensNum][dim][0][index] = GalaxySimulationRPSWindDensity;
              BoundaryValue[Vel1Num][dim][0][index] = GalaxySimulationRPSWindVelocity[0];
              if (BoundaryRank > 1)
                BoundaryValue[Vel2Num][dim][0][index] = GalaxySimulationRPSWindVelocity[1];
              if (BoundaryRank > 2)
                BoundaryValue[Vel3Num][dim][0][index] = GalaxySimulationRPSWindVelocity[2];
              write_inflow_energies(GalaxySimulationRPSWindTotalEnergy);
            } else {  // If not, set pre-shock values
              BoundaryValue[DensNum][dim][0][index] = GalaxySimulationPreWindDensity;
              BoundaryValue[Vel1Num][dim][0][index] = GalaxySimulationPreWindVelocity[0];
              if (BoundaryRank > 1)
                BoundaryValue[Vel2Num][dim][0][index] = GalaxySimulationPreWindVelocity[1];
              if (BoundaryRank > 2)
                BoundaryValue[Vel3Num][dim][0][index] = GalaxySimulationPreWindVelocity[2];
              write_inflow_energies(GalaxySimulationPreWindTotalEnergy);
            }

          } else if (2 == GalaxySimulationRPSWind) {
            /* Update Bounds w/ table of density and wind velocity components */
            if (deltime < 0.0) {
              // use default pre-wind values
              BoundaryValue[DensNum][dim][0][index] = GalaxySimulationPreWindDensity;
              BoundaryValue[Vel1Num][dim][0][index] = GalaxySimulationPreWindVelocity[0];
              if (BoundaryRank > 1)
                BoundaryValue[Vel2Num][dim][0][index] = GalaxySimulationPreWindVelocity[1];
              if (BoundaryRank > 2)
                BoundaryValue[Vel3Num][dim][0][index] = GalaxySimulationPreWindVelocity[2];
              write_inflow_energies(GalaxySimulationPreWindTotalEnergy);

            } else {
              /* interpolate w/ lookup table */
              const std::size_t n_rows = icm_time.size();
              std::size_t i1 = 0;
              std::size_t i2 = 0;
              Real t_ratio = Real(1.0);
              const double t_lookup = static_cast<double>(deltime);
              if (t_lookup <= icm_time.front()) {
                i1 = 0;
                i2 = 0;
                t_ratio = Real(1.0);
              } else if (t_lookup >= icm_time.back()) {
                i1 = n_rows - 1;
                i2 = n_rows - 1;
                t_ratio = Real(1.0);
              } else {
                while (i2 < n_rows && t_lookup >= icm_time[i2]) {
                  i2++;
                }
                i1 = i2 - 1;
                const double denom = icm_time[i1] - icm_time[i2];
                t_ratio = (denom != 0.0) ? static_cast<Real>((t_lookup - icm_time[i2]) / denom)
                                         : Real(1.0);
              }

              // Linearly interpolate code-unit ICM inflow state between rows (i1, i2);
              // t_ratio weights earlier row i1 (icm_etherm assumes mu = 0.6).
              BoundaryValue[DensNum][dim][0][index] =
                  static_cast<Real>(t_ratio * icm_dens[i1] + (Real(1.0) - t_ratio) * icm_dens[i2]);
              const Real etherm_val = static_cast<Real>(t_ratio * icm_etherm[i1] +
                                                        (Real(1.0) - t_ratio) * icm_etherm[i2]);
              BoundaryValue[Vel1Num][dim][0][index] =
                  static_cast<Real>(t_ratio * icm_vx[i1] + (Real(1.0) - t_ratio) * icm_vx[i2]);
              if (BoundaryRank > 1)
                BoundaryValue[Vel2Num][dim][0][index] =
                    static_cast<Real>(t_ratio * icm_vy[i1] + (Real(1.0) - t_ratio) * icm_vy[i2]);
              if (BoundaryRank > 2)
                BoundaryValue[Vel3Num][dim][0][index] =
                    static_cast<Real>(t_ratio * icm_vz[i1] + (Real(1.0) - t_ratio) * icm_vz[i2]);
              write_inflow_energies(etherm_val);
            }

          } else {
            ENZO_FAIL(
                "Error in ExternalBoundary_SetGalaxyBoundary: GalaxySimulationRPSWind choice "
                "invalid");
          }

          // update metallicity field (todo: we should eventually add parameters to allow these to be controlled directly, but for now just set to something vaguely sensible; in practice the ionization fractions in the wind should rapidly come into equilibrium)
          if (MultiSpecies > 0) {
            BoundaryValue[HIINum][dim][0][index] =
                0.5 * CoolData.HydrogenFractionByMass * BoundaryValue[DensNum][dim][0][index];
            BoundaryValue[HeIINum][dim][0][index] =
                0.2 * BoundaryValue[DensNum][dim][0][index] *
                (1.0 - CoolData.HydrogenFractionByMass);  //get rid of factor of 4
            BoundaryValue[HeIIINum][dim][0][index] =
                0.2 * BoundaryValue[DensNum][dim][0][index] *
                (1.0 - CoolData.HydrogenFractionByMass);  //get rid of factor of 4
            BoundaryValue[HeINum][dim][0][index] =
                (1.0 - CoolData.HydrogenFractionByMass) * BoundaryValue[DensNum][dim][0][index] -
                BoundaryValue[HeIINum][dim][0][index] - BoundaryValue[HeIIINum][dim][0][index];
            BoundaryValue[HINum][dim][0][index] =
                CoolData.HydrogenFractionByMass * BoundaryValue[DensNum][dim][0][index] -
                BoundaryValue[HIINum][dim][0][index];
            BoundaryValue[DeNum][dim][0][index] = BoundaryValue[HIINum][dim][0][index] +
                                                  0.25 * BoundaryValue[HeIINum][dim][0][index] +
                                                  0.5 * BoundaryValue[HeIIINum][dim][0][index];
            if (MultiSpecies > 1) {
              BoundaryValue[HMNum][dim][0][index] = 1e-10;
              BoundaryValue[H2INum][dim][0][index] = 1e-10;
              BoundaryValue[H2IINum][dim][0][index] = 1e-10;
            }
            if (MultiSpecies > 2) {
              BoundaryValue[DINum][dim][0][index] = 1e-10;
              BoundaryValue[DIINum][dim][0][index] = 1e-10;
              BoundaryValue[HDINum][dim][0][index] = 1e-10;
            }
          }
          if (UseMetallicityField)
            BoundaryValue[MetalNum][dim][0][index] =
                0.1 * BoundaryValue[DensNum][dim][0][index] *
                CoolData.SolarMetalFractionByMass;  // 0.1 solar metallicity

          if (BoundaryValue[DensNum][dim][0][index] < 0.0)
            ENZO_FAIL("Error in ExternalBoundary_SetGalaxyBoundary: Negative Density");
          if (BoundaryValue[TENum][dim][0][index] < 0.0)
            ENZO_FAIL("Error in ExternalBoundary_SetGalaxyBoundary: Negative Total Energy");

          if (BoundaryValue[DensNum][dim][0][index] != BoundaryValue[DensNum][dim][0][index])
            ENZO_FAIL("Error in ExternalBoundary_SetGalaxyBoundary: Density NaN");
          if (BoundaryValue[TENum][dim][0][index] != BoundaryValue[TENum][dim][0][index])
            ENZO_FAIL("Error in ExternalBoundary_SetGalaxyBoundary: Total Energy NaN");

        }  // end loop over boundary slice

    }  // end loop over boundary directions

  return SUCCESS;
}
