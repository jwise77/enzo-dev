/*-*-C++-*-*/
/***********************************************************************
/
/  RESTORE ENZO PRECISION/MATH MACROS
/
/  Pairs with #include "undef_enzo_macros.h" to restore whatever
/  int/float/min/max macro definitions were active prior to including
/  standard C/C++ or external library headers.
/
/  Intentionally has NO include guard so nested/repeated uses work.
/
************************************************************************/
#pragma pop_macro("max")
#pragma pop_macro("min")
#pragma pop_macro("float")
#pragma pop_macro("int")
