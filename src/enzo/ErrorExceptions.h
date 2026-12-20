/***********************************************************************
/
/  EXCEPTION CLASS
/
/  written by: Matthew Turk
/  date:       June, 2009
/  modified:   December, 2026 (out-of-line constructors for compile speed)
/
/  PURPOSE:
/
************************************************************************/
#ifndef __ENZO_EXCEPTIONS__
#define __ENZO_EXCEPTIONS__

#include <string>

// If we are using the new problem type initializers, we need to include these
// in a file that we know will be included before macros_and_parameters.h.
#ifdef NEW_PROBLEM_TYPES
#include <map>
#endif

// This must be included BEFORE macros_and_parameters.h
// so we use int here.

class EnzoFatalException {
 public:
  EnzoFatalException(const char *error_msg, const char *filename = nullptr, int line_number = 0);
  EnzoFatalException(const std::string &error_msg, const char *filename = nullptr,
                     int line_number = 0);
  void WriteDebuggingOutput() {}
};

#endif
