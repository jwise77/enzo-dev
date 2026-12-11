#include <stdio.h>
#include <ctype.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

int hide_isdigit(int c) {
  return (c >= '0' && c <= '9');
}
