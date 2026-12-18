#ifndef ENZO_INITS_READ_FILE_H_
#define ENZO_INITS_READ_FILE_H_

#include <hdf5.h>
#include <stdio.h>

#include "macros_and_parameters.h"
#include "typedefs.h"

Eint ReadFile(const char *name, Eint Rank, Eint Dim[], Eint StartIndex[], Eint EndIndex[],
              Eint BufferOffset[], Real *buffer, enzo::InitsReal **tempbuffer, Eint Part,
              Eint Npart);

Eint ReadIntFile(const char *name, Eint Rank, Eint Dim[], Eint StartIndex[], Eint EndIndex[],
                 Eint BufferOffset[], Eint *buffer, Eint **tempbuffer, Eint Part, Eint Npart);

Eint ReadAttr(const char *Fname, Eint *Rank, Eint Dims[], Eint *NSeg, Eint *LSeg, FILE *log_fptr);

void ReadAttribute(hid_t dset_id, Eint *Attribute, const char *AttributeName, FILE *log_fptr,
                   Eint io_log);

namespace enzo {

template <typename OutT, typename FileBufT>
Eint ReadInitsHdf5Field(const char *name, const char *log_prefix, Eint Rank, Eint Dim[],
                        Eint StartIndex[], Eint EndIndex[], Eint BufferOffset[], OutT *buffer,
                        FileBufT **tempbuffer, Eint Part, Eint Npart);

}  // namespace enzo

#endif  // ENZO_INITS_READ_FILE_H_
