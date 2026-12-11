#include <stdio.h>
#include <time.h>
#include <sys/times.h>
#include <sys/time.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(IRIS4) || defined(CONVEX) || defined(COMPAQ) || defined(SUN) || defined(LINUX) || \
    defined(IA64) || defined(CRAYX1) || defined(XT3)
double wall_clock_(void);

double wall_clock_(void)
#endif
#if defined(SP2) || defined(HP) || defined(BGL)
    double wall_clock(void);

double wall_clock(void)
#endif
{
  struct timeval timestr;
  gettimeofday(&timestr, NULL);
  return (double)timestr.tv_sec + 1.0E-06 * (double)timestr.tv_usec;
}

#ifdef __cplusplus
}
#endif
