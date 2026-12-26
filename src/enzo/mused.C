#ifdef USE_MPI
#include "mpi.h"
#endif

#if defined(SP2) || defined(__APPLE__)

// Memory usage from getrusage
#include <stdio.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <unistd.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CommunicationUtilities.h"

// Return peak resident set size in bytes via getrusage(RUSAGE_SELF) when
// MEM_TRACE is defined (ru_maxrss is bytes on macOS, KiB on SP2), or 0
// otherwise.
std::int64_t mused(void) {
#ifdef MEM_TRACE
  struct rusage temp;
#if defined(__APPLE__)
  std::int64_t bytes = 1;
#else
  std::int64_t bytes = 1024;
#endif
  int result;

  result = getrusage(RUSAGE_SELF, &temp);
  if (result == 0) {
    bytes *= (std::int64_t)temp.ru_maxrss;
  } else {
    bytes = ((std::int64_t)(0));
  }
  return (bytes);
#else
  return ((std::int64_t)0);
#endif
}

#elif defined(LINUX) || defined(IA64)

// Memory usage from proc tables

#include <sys/types.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CommunicationUtilities.h"

void my_exit(int status);

// Return current resident set size in bytes by reading page count from
// /proc/<pid>/statm and multiplying by getpagesize() when MEM_TRACE is
// defined, or 0 otherwise.
std::int64_t mused(void) {

#ifdef MEM_TRACE
  pid_t this_pid = getpid();
  int ps = getpagesize();

  char procname[120];
  FILE *ptr;

  enzo::format_to_buf(procname, "/proc/{}/statm", ((std::int64_t)this_pid));
  ptr = fopen(procname, "r");
  if (ptr == NULL) {
    return static_cast<std::int64_t>(0);
  }
  long long kb_ll = 0, res_ll = 0;
  if (fscanf(ptr, "%lld %lld", &kb_ll, &res_ll) != 2) {
    res_ll = 0;
  }
  fclose(ptr);
  //fprintf(stderr, "Proc statm Bytes: %lld\n", ((Eint64) kb*ps));
  return static_cast<std::int64_t>(ps) * static_cast<std::int64_t>(res_ll);
#else
  return ((std::int64_t)0);
#endif
}

#else

#include <stdio.h>
#include <stdlib.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CommunicationUtilities.h"

// Default case return zero bytes

std::int64_t mused(void) {
  return ((std::int64_t)0);
}

#endif

// Collective MPI diagnostic (when MEM_TRACE is defined): query local mused(),
// reduce global min/max/mean memory usage in bytes across all ranks, log to
// memtracePtr, and print summary to stdout when debug is enabled.
void PrintMemoryUsage(const char *str) {
#ifdef MEM_TRACE
  std::int64_t MemInUse, MinMem, MaxMem, MeanMem;
  MemInUse = mused();
  MinMem = CommunicationMinValue(MemInUse);
  MaxMem = CommunicationMaxValue(MemInUse);
  MeanMem = MemInUse;
  CommunicationSumValues(&MeanMem, 1);
  MeanMem /= NumberOfProcessors;
  enzo::print(memtracePtr, "{}  {:16d}\n", str, MemInUse);
  if (debug)
    enzo::print("MEM {} :: mean/min/max = {}/{}/{}\n", str, MeanMem, MinMem, MaxMem);
#endif
  return;
}
