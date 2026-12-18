subroutine enzo_abi_probe(i_in, i_out, r_in, r_out, p_in, p_out, &
                          pid_in, pid_out, i_bytes, r_bytes, p_bytes, pid_bytes)
  implicit none
#include "fortran_types.def"

  INTG_PREC, intent(in) :: i_in
  INTG_PREC, intent(out) :: i_out
  R_PREC, intent(in) :: r_in
  R_PREC, intent(out) :: r_out
  P_PREC, intent(in) :: p_in
  P_PREC, intent(out) :: p_out
  PINT_PREC, intent(in) :: pid_in
  PINT_PREC, intent(out) :: pid_out
  INTG_PREC, intent(out) :: i_bytes, r_bytes, p_bytes, pid_bytes
  CMPLX_PREC :: c_probe

  i_out = i_in + 7_IKIND
  r_out = r_in*2.0_RKIND
  p_out = p_in + 1.5_PKIND
  pid_out = pid_in + 3_PINTKIND

  i_bytes = int(storage_size(i_in)/8, kind=IKIND)
  r_bytes = int(storage_size(r_in)/8, kind=IKIND)
  p_bytes = int(storage_size(p_in)/8, kind=IKIND)
  pid_bytes = int(storage_size(pid_in)/8, kind=IKIND)
  c_probe = cmplx(1.0_RKIND, 0.0_RKIND, kind=RKIND)
  if (storage_size(c_probe) /= 2*storage_size(r_in)) stop 2
end subroutine enzo_abi_probe
