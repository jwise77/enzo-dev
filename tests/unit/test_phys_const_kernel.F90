#include "phys_const.def"

subroutine enzo_phys_const_probe(vals)
  implicit none
#include "fortran_types.def"

  R_PREC, intent(out) :: vals(16)

  vals(1) = kboltz
  vals(2) = mass_h
  vals(3) = mass_e
  vals(4) = pi_val
  vals(5) = hplanck
  vals(6) = ev2erg
  vals(7) = c_light
  vals(8) = GravConst
  vals(9) = sigma_sb
  vals(10) = SolarMass
  vals(11) = Mpc_cm
  vals(12) = kpc_cm
  vals(13) = pc_cm
  vals(14) = Myr_s
  vals(15) = yr_s
  vals(16) = km_cm
end subroutine enzo_phys_const_probe
