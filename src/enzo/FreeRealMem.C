#ifdef TASKMAP

#ifdef USE_LL

#include <stdlib.h>
#include <stdio.h>
#include <sys/types.h>
#include "llapi.h"

#include "macros_and_parameters.h"

// Query IBM LoadLeveler for free physical memory (in MiB) on the named compute
// node, falling back to platform-specific defaults (Seaborg/DataStar or
// 12 GiB baseline) if the LL query fails. Used only when TASKMAP and USE_LL
// are enabled.
std::int64_t FreeRealMem(char *node) {
  LL_element *queryObject;
  LL_element *job, *step;

  std::int32_t rc, obj_count, err_code, ok;

  std::int64_t free;
  std::int64_t freemem;
  std::int64_t def_mem;

  def_mem = (std::int64_t)(12.0); /* minimum memory on DataStar */

  std::int32_t node_number;

#ifdef SEABORG
  sscanf(node, "s%5d", &node_number);
  enzo::print(stderr, "Seaborg Node {} number {}\n", node, node_number);

  if (701 <= node_number && node_number <= 713) {
    def_mem = (std::int64_t)(56.0);
  } else {
    if (3701 <= node_number && node_number <= 5213) {
      def_mem = (std::int64_t)(28.0);
    } else {
      def_mem = (std::int64_t)(14.0);
    }
  }
#endif

#ifdef DATASTAR
  sscanf(node, "ds%3d", &node_number);
  enzo::print(stderr, "DataStar Node {} number {}\n", node, node_number);

  if (4 <= node_number && node_number <= 11) {
    def_mem = (std::int64_t)(120.0);
  } else {
    if (300 <= node_number && node_number <= 395) {
      def_mem = (std::int64_t)(27.0);
    } else {
      def_mem = (std::int64_t)(12.0);
    }
  }
#endif

  def_mem = def_mem * 1024.0;
  enzo::print(stderr, "Default node memory on node {} [{}] is {} MBytes\n", node, node_number,
              def_mem);

  ok = 0;

  /* Initialize the query */

  queryObject = ll_query(MACHINES);

  if (!queryObject) {
    enzo::print(stderr, "Query MACHINES: ll_query() returns NULL.\n");
    freemem = def_mem;
    return (freemem);
  }

  char **nodelist;
  nodelist = (char **)malloc(2 * sizeof(char *));
  char nodename[6];
  enzo::copy_str(nodename, node);

  nodelist[0] = nodename;
  nodelist[1] = NULL;

  rc = ll_set_request(queryObject, QUERY_HOST, nodelist, ALL_DATA);

  if (rc) {
    enzo::print(stderr, "Query MACHINES: ll_set_request() return code is non-zero.\n");
    freemem = def_mem;
    return (freemem);
  }

  job = ll_get_objs(queryObject, LL_CM, NULL, &obj_count, &err_code);

  /* Process the job objects */

  rc = ll_get_data(job, LL_MachineFreeRealMemory64, &free);

  if (rc) {
    enzo::print(stderr, "Get data: ll_get_data() return code is non-zero: {}\n", rc);
    freemem = def_mem;
    return (freemem);
  }

  /*
  fprintf(stderr, "Free: %lld MBytes\n", free);
*/

  ll_free_objs(queryObject);
  ll_deallocate(queryObject);

  freemem = (std::int64_t)(free);

  return (freemem);
}

#else

#include <stdlib.h>
#include <stdio.h>

#include "macros_and_parameters.h"

// Return static default physical node memory (in MiB) derived from the
// hostname prefix when TASKMAP is enabled without IBM LoadLeveler (USE_LL).
std::int64_t FreeRealMem(char *node) {
  std::int64_t freemem;
  std::int64_t def_mem;

  def_mem = (std::int64_t)(12.5); /* minimum memory of DataStar */

  std::int32_t node_number;

#ifdef SEABORG
  sscanf(node, "s%5d", &node_number);
  enzo::print(stderr, "Seaborg Node {} number {}\n", node, node_number);

  if (701 <= node_number && node_number <= 713) {
    def_mem = (std::int64_t)(56.0);
  } else {
    if (3701 <= node_number && node_number <= 5213) {
      def_mem = (std::int64_t)(28.0);
    } else {
      def_mem = (std::int64_t)(14.0);
    }
  }
#endif

#ifdef DATASTAR
  sscanf(node, "ds%3d", &node_number);
  enzo::print(stderr, "DataStarNode {} number {}\n", node, node_number);

  if (4 <= node_number && node_number <= 11) {
    def_mem = (std::int64_t)(120.0);
  } else {
    if (300 <= node_number && node_number <= 395) {
      def_mem = (std::int64_t)(27.0);
    } else {
      def_mem = (std::int64_t)(12.0);
    }
  }
#endif

  def_mem = def_mem * 1024.0;
  enzo::print(stderr, "Default node memory on node {} [{}] is {} MBytes\n", node, node_number,
              def_mem);

  freemem = def_mem;

  return (freemem);
}

#endif

#else

#include <stdlib.h>
#include <stdio.h>

#include "macros_and_parameters.h"

std::int64_t FreeRealMem(char *node) {
  std::int64_t freemem;

  enzo::print(stderr,
              "Error in FreeRealMem - the TASKMAP macro is not defined! Default to 12.0 GBytes.\n");

  freemem = (std::int64_t)(12.0 * 1024.0); /* minimum memory on DataStar */

  return (freemem);
}

#endif
