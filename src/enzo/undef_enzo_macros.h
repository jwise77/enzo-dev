/*-*-C++-*-*/
/***********************************************************************
/
/  TEMPORARILY UNDEFINE ENZO PRECISION/MATH MACROS
/
/  Include before standard C/C++ or external library headers when a
/  header may be included after macros_and_parameters.h.  Always pair
/  with #include "redef_enzo_macros.h" immediately afterward.
/
/  Intentionally has NO include guard so nested/repeated uses work.
/
************************************************************************/
#pragma push_macro("int")
#pragma push_macro("float")
#pragma push_macro("min")
#pragma push_macro("max")
#undef int
#undef float
#undef min
#undef max
