/***********************************************************************
/
/  REPORT MEMORY USAGE (MALLOC, ETC)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/  date:       March, 2004
/
/  PURPOSE:
/
/  INPUTS:
/
************************************************************************/
 
#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
 
#define NO_MEMORY_TRACE
 
#ifdef MEMORY_TRACE
extern Eint CurrentMemoryUsage;   // in words
extern Eint MaximumMemoryUsage;
extern Eint NumberOfCalls     ;
extern void *FirstAddress;
extern void *LargestAddress;
#endif /* MEMORY_TRACE */
 
 
Eint ReportMemoryUsage(const char *header = NULL)
{
 
#ifdef MEMORY_TRACE
 
  Real Current = Real(CurrentMemoryUsage),
        Maximum = Real(MaximumMemoryUsage),
        Arena   = Real(((Eint *) LargestAddress -
			 (Eint *) FirstAddress))*sizeof(Eint);
  enzo::print("{}: P({}):CurrentMemoryUsage = {:g}  Max = {:g}  Arena = {:g} ({:g}%)\n", header, MyProcessorNumber, Current, Maximum, Arena, Maximum/Arena*100.0);
 
#endif /* MEMORY_TRACE */
 
  return SUCCESS;
}
