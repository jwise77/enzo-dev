#ifndef ENZO_INITS_READ_FILE_H_
#define ENZO_INITS_READ_FILE_H_

#include <hdf5.h>
#include <stdio.h>

#include "macros_and_parameters.h"
#include "typedefs.h"

int ReadFile(const char *name, int Rank, int Dim[], int StartIndex[], int EndIndex[],
             int BufferOffset[], Real *buffer, Real **tempbuffer, int Part, int Npart);

int ReadIntFile(const char *name, int Rank, int Dim[], int StartIndex[], int EndIndex[],
                int BufferOffset[], int *buffer, int **tempbuffer, int Part, int Npart);

int ReadAttr(const char *Fname, int *Rank, int Dims[], int *NSeg, int *LSeg, FILE *log_fptr);

void ReadAttribute(hid_t dset_id, int *Attribute, const char *AttributeName, FILE *log_fptr,
                   int io_log);

namespace enzo {

template <typename OutT, typename FileBufT>
int ReadInitsHdf5Field(const char *name, const char *log_prefix, int Rank, int Dim[],
                       int StartIndex[], int EndIndex[], int BufferOffset[], OutT *buffer,
                       FileBufT **tempbuffer, int Part, int Npart);

}  // namespace enzo

#endif  // ENZO_INITS_READ_FILE_H_
