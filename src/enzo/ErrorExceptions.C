/***********************************************************************
/
/  EXCEPTION CLASS IMPLEMENTATION
/
/  PURPOSE: Out-of-line EnzoFatalException constructors to keep
/           <execinfo.h>, <stdio.h>, and <stdlib.h> out of ErrorExceptions.h.
/
************************************************************************/

#include "ErrorExceptions.h"

#include <execinfo.h>
#include <stdio.h>
#include <stdlib.h>

// Constructs a fatal exception and prints error_msg, source location
// (filename:line_number), and a 25-frame glibc backtrace to stderr. Kept
// out-of-line so <execinfo.h> stays isolated from ErrorExceptions.h.
EnzoFatalException::EnzoFatalException(const char *error_msg, const char *filename,
                                       int line_number) {
  void *array[25];
  int nSize = backtrace(array, 25);
  char **symbols = backtrace_symbols(array, nSize);
  fprintf(stderr, "Caught fatal exception:\n\n");
  fprintf(stderr, "   '%s'\n", error_msg ? error_msg : "(null)");
  if (filename != nullptr) {
    fprintf(stderr, "at %s:%lld\n\n", filename, static_cast<long long>(line_number));
  }
  fprintf(stderr, "Backtrace:\n\n");
  if (symbols != nullptr) {
    for (int i = 0; i < nSize; i++) {
      fprintf(stderr, "BT symbol: %s\n", symbols[i]);
    }
    free(symbols);
  }
}

EnzoFatalException::EnzoFatalException(const std::string &error_msg, const char *filename,
                                       int line_number)
    : EnzoFatalException(error_msg.c_str(), filename, line_number) {}
