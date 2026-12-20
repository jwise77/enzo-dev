/***********************************************************************
/
/  LIGHTWEIGHT PPM HOST-API DECLARATIONS
/
/  PURPOSE: Avoid pulling the full PpmKernels.h device kernel header into
/           host dispatchers that only query ForceLegacyFortranPPM().
/
************************************************************************/

#ifndef ENZO_PPM_TYPES_H_
#define ENZO_PPM_TYPES_H_

namespace enzo::ppm {

/* Host-side test/debug toggle for direct comparison against legacy Fortran PPM_DE. */
bool ForceLegacyFortranPPM() noexcept;
void SetForceLegacyFortranPPM(bool force) noexcept;

}  // namespace enzo::ppm

#endif  // ENZO_PPM_TYPES_H_
