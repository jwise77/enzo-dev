/****************************************************************************
 *                                                                          *
 * Copyright 2009 Laboratory for Computational Astrophysics                 *
 * Copyright 2009 Regents of the University of California                   *
 *                                                                          *
 * This software is released under the terms of the "Enzo Public License"   *
 * in the accompanying LICENSE file.                                        *
 *                                                                          *
 ****************************************************************************/
/***********************************************************************
/  Convenience system/library includes for implicit-problem and solver
/  translation units, plus Grackle buffer support.
************************************************************************/

#ifndef IMPLICIT_PROBLEM_PREINCLUDES_DEFINED__
#define IMPLICIT_PROBLEM_PREINCLUDES_DEFINED__

#ifdef USE_MPI
#include "mpi.h"
#endif
#include "GrackleSupport.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#ifdef USE_HYPRE
#include "HYPRE_sstruct_ls.h"
#endif
#include "performance.h"
#include "ErrorExceptions.h"

#endif
