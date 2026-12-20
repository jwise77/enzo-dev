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

int ReadIntFile(const char *name, int Rank, int Dim[], int StartIndex[], int EndIndex[],
                int BufferOffset[], int *buffer, int **tempbuffer, int Part, int Npart) {
  return enzo::ReadInitsHdf5Field<int, int>(name, "RHDF_INT", Rank, Dim, StartIndex, EndIndex,
                                            BufferOffset, buffer, tempbuffer, Part, Npart);
}
