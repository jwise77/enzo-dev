subroutine enzo_abi_probe(i_in, i_out, r_in, r_out, p_in, p_out, &
                          i_bytes, r_bytes, p_bytes)
  implicit none
#include "fortran_types.def"

  INTG_PREC :: i_in, i_out
  R_PREC    :: r_in, r_out
  P_PREC    :: p_in, p_out
  INTG_PREC :: i_bytes, r_bytes, p_bytes

  i_out = i_in + 7_IKIND
  r_out = r_in * 2.0_RKIND
  p_out = p_in + 1.5_PKIND

  i_bytes = int(storage_size(i_in) / 8, kind=IKIND)
  r_bytes = int(storage_size(r_in) / 8, kind=IKIND)
  p_bytes = int(storage_size(p_in) / 8, kind=IKIND)
end subroutine enzo_abi_probe
