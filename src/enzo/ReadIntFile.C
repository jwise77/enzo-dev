/***********************************************************************
/
/  READ AN HDF5 FILE OF INTS
/
/  written by: Robert Harkness
/  date:       June 2002
/  modified1:  Robert Harkness (for 64-bit Inits)
/  date:       December 2003
/              April 2008
/              May 2008
/
/  PURPOSE:
/    Delegates integer HDF5 IC field reading to the shared
/    enzo::ReadInitsHdf5Field implementation in ReadFile.C.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include "InitsReadFile.h"

Eint ReadIntFile(const char *name, Eint Rank, Eint Dim[], Eint StartIndex[], Eint EndIndex[],
                 Eint BufferOffset[], Eint *buffer, Eint **tempbuffer, Eint Part, Eint Npart) {
  return enzo::ReadInitsHdf5Field<Eint, Eint>(name, "RHDF_INT", Rank, Dim, StartIndex, EndIndex,
                                              BufferOffset, buffer, tempbuffer, Part, Npart);
}
