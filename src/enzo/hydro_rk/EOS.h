#ifndef ENZO_HYDRO_RK_EOS_H_
#define ENZO_HYDRO_RK_EOS_H_

#include "EnzoEOS.h"

void my_exit(Eint status);

inline void EOS(Real &p, Real &rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde,
                Eint eostype, Eint mode, const enzo::eos::Params &params) {
  enzo::eos::Params local_params = params;
  local_params.eos_type = eostype;
  enzo::eos::eval(p, rho, e, h, cs, dpdrho, dpde, static_cast<enzo::eos::Mode>(mode), local_params);
}

inline void EOS(Real &p, Real &rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde,
                Eint eostype, Eint mode, FLOAT eos_time = 1) {
  const enzo::eos::Params params = enzo::eos::make_params_at_time(eostype, eos_time);
  enzo::eos::eval(p, rho, e, h, cs, dpdrho, dpde, static_cast<enzo::eos::Mode>(mode), params);
}

#endif  // ENZO_HYDRO_RK_EOS_H_
