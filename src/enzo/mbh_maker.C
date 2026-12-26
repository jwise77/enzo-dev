/***********************************************************************

  CREATES MBH PARTICLES

  written by: Ji-hoon Kim
  date:       April, 2010
  modified1:

  PURPOSE: Insert MBH particles at the location predetermined
           by external input file MBHInsertLocationFilename

  INPUTS:
    d     - density field
    u,v,w - velocity fields
    r     - refinement field (non-zero if zone is further refined)
    dt    - current timestep
    dx    - zone size (code units)
    t     - current time
    d1,x1,v1,t1 - factors to convert d,dx,v,t to physical units
    nx,ny,nz - dimensions of field arrays
    ibuff    - number of buffer zones at each end of grid
    level    - current level of refinement
    nmax     - particle array size specified by calling routine
    x/y/z start - starting position of grid origin

  OUTPUTS:
    np   - number of particles created
    xp,yp,zp - positions of created particles
    up,vp,wp - velocities of created particles
    mp       - mass of new particles
    tcp   - particle creation time (0 for dm particles)
    tdp   - particle dynamic time (not used here)

***********************************************************************/
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

namespace {
struct MBHInsertRow {
  Real mass_msun = 0.0;
  double pos[3] = {0.0, 0.0, 0.0};
  Real dt_create = 0.0;
};

std::string g_mbh_cached_filename;
bool g_mbh_table_loaded = false;
std::vector<MBHInsertRow> g_mbh_rows;

// Parse an in-memory MBH insertion table into rows_out, skipping '#' comment
// lines. Each data line must hold five fields: mass (M_sun), code-unit
// position (x, y, z), and creation time offset dt_create (code time units)
// relative to current simulation time. Returns FAIL on malformed rows (logged
// on ROOT_PROCESSOR).
int ParseMBHInsertTable(std::string_view text, const char *filename,
                        std::vector<MBHInsertRow> &rows_out) {
  rows_out.clear();
  enzo::MemoryLineReader reader(text);
  char line[MAX_LINE_LENGTH];
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] != '#') {
      MBHInsertRow row;
      if (enzo::scan_values(line, row.mass_msun, row.pos[0], row.pos[1], row.pos[2],
                            row.dt_create) != 5) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "mbh_maker: File structure wrong in {}\n", filename);
        }
        return FAIL;
      }
      rows_out.push_back(row);
    }
  }
  return SUCCESS;
}
}  // namespace

// Collectively preload and cache the MBH insertion table named by
// MBHInsertLocationFilename across all MPI ranks via rank-0 read and broadcast.
// No-op returning SUCCESS if MBHInsertLocationFilename is NULL or already cached.
int InitializeMBHInsertLocationTable() {
  if (MBHInsertLocationFilename == NULL) {
    return SUCCESS;
  }
  if (g_mbh_table_loaded && g_mbh_cached_filename == MBHInsertLocationFilename) {
    return SUCCESS;
  }
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(MBHInsertLocationFilename, table_text)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "mbh_maker: Error opening file {}\n", MBHInsertLocationFilename);
    }
    return FAIL;
  }
  if (ParseMBHInsertTable(table_text, MBHInsertLocationFilename, g_mbh_rows) == FAIL) {
    return FAIL;
  }
  g_mbh_cached_filename = MBHInsertLocationFilename;
  g_mbh_table_loaded = true;
  return SUCCESS;
}

// Insert massive black hole (MBH) particles at predetermined code-unit
// positions from the cached MBHInsertLocationFilename table. Converts table
// masses (M_sun) to code mass via d1 * (x1 * dx)^3, sets tcp = t + dt_create,
// copies local gas velocity, assigns MBHMinDynamicalTime, and (under
// SUBTRACT_MASS) deducts particle mass from the host cell. Expects collective
// preload via InitializeMBHInsertLocationTable(); falls back to local read.
int mbh_maker(int *nx, int *ny, int *nz, int *size, Real *d, Real *u, Real *v, Real *w, Real *dt,
              Real *r, Real *dx, FLOAT *t, Real *d1, Real *x1, Real *v1, Real *t1, int *nmax,
              FLOAT *xstart, FLOAT *ystart, FLOAT *zstart, int *ibuff, int *level, int *np,
              FLOAT *xp, FLOAT *yp, FLOAT *zp, Real *up, Real *vp, Real *wp, Real *mp, Real *tcp,
              Real *tdp, int *type, int *ctype) {
  int i, j, k, ii, index;

  /* Set new particle index to number of created star particles */

  ii = *np;

  /* Ensure the MBH insert table is cached in memory (collectively preloaded in ReadParameterFile;
     local fallback if called standalone without collective preload). */

  if (MBHInsertLocationFilename == NULL) {
    return FAIL;
  }
  if (!g_mbh_table_loaded || g_mbh_cached_filename != MBHInsertLocationFilename) {
    std::string table_text;
    if (!enzo::read_text_file_local(MBHInsertLocationFilename, table_text)) {
      enzo::print(stderr, "mbh_maker: Error opening file {}\n", MBHInsertLocationFilename);
      return FAIL;
    }
    if (ParseMBHInsertTable(table_text, MBHInsertLocationFilename, g_mbh_rows) == FAIL) {
      return FAIL;
    }
    g_mbh_cached_filename = MBHInsertLocationFilename;
    g_mbh_table_loaded = true;
  }

  for (const MBHInsertRow &row : g_mbh_rows) {
    /* order: MBH mass (in Ms), MBH position[3], MBH creation time (w.r.t. the current time) */

    /* Find the indices in the grid */

    i = (Real)((row.pos[0] - *xstart) / (*dx));
    j = (Real)((row.pos[1] - *ystart) / (*dx));
    k = (Real)((row.pos[2] - *zstart) / (*dx));

    /* Only if the indices are all good-looking, and if this grid is at the
       finest level in the hierarchy, then insert the particles; otherwise,
       this particle should be created in one of the other grids! */

    if ((i >= *ibuff) && (i < (*nx - *ibuff)) && (j >= *ibuff) && (j < (*ny - *ibuff)) &&
        (k >= *ibuff) && (k < (*nz - *ibuff))) {
      index = (k * (*ny) + j) * (*nx) + i;

      if (r[index] == 0.0) {
        // MBH mass and position
        mp[ii] =
            (Real)(row.mass_msun * SolarMass / ((double)(*d1) * pow((double)((*x1) * (*dx)), 3)));
        xp[ii] = row.pos[0];
        yp[ii] = row.pos[1];
        zp[ii] = row.pos[2];

        // creation time is given w.r.t. the current time
        if (row.dt_create < 0.0) {
          enzo::print(stderr,
                      "mbh_maker: creation time should be given w.r.t the current time (only + "
                      "possible)\n");
          return FAIL;
        } else {
          tcp[ii] = (Real)((*t) + row.dt_create);
        }

        // MBH other attributes
        up[ii] = u[index];
        vp[ii] = v[index];
        wp[ii] = w[index];
        tdp[ii] = MBHMinDynamicalTime;

        // the particle type has to be negative because it is just created
        // only negative type Stars will be read at StarParticleFindAll->FindNewStarParticles
        type[ii] = (*ctype);

#ifdef SUBTRACT_MASS
        // take out the mass from the cell; if you then get a negative density,
        // probably your choice of the MBH position was horribly wrong!
        d[index] -= mp[ii];
        if (d[index] <= 0) {
          enzo::print(stderr,
                      "mbh_maker: check the MBH position; not dense enough for your MBH mass. "
                      "(mp[]={:g}, d[]={:g})\n",
                      mp[ii], d[index]);
          return FAIL;
        }
#endif

        enzo::print(stdout,
                    "mbh_maker: A MBH inserted at ({:f},{:f},{:f}) with v=({:f},{:f},{:f}), "
                    "m={:f} (d={:f}), tc={:f}, type={}\n",
                    xp[ii], yp[ii], zp[ii], up[ii], vp[ii], wp[ii], mp[ii], d[index], tcp[ii],
                    type[ii]);

        // increase the counter
        ii++;

      }  //ENDIF r[index] == 0.0

    }  //ENDIF indices correct

  }  // end for row

  if ((ii - *np) > 0)
    enzo::print(stdout, "mbh_maker: {} new mbh particle(s)\n", ii - *np);

  if ((ii - *np) >= *nmax) {
    enzo::print(stdout, "mbh_maker: reached max new particle count");
    return FAIL;
  }

  *np = ii;
  return SUCCESS;
}
