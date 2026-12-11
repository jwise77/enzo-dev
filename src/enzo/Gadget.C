/* declarations for gadget cooling.
   created by Brian O'Shea, june 2002
   modified by James Bordner 2003-10-30

   note that gadget cooling is turned on/off by UseGadgetCooling.

/  NOTE:  This routine is based on code in the GADGET code, written
/    by Volker Springel and Naoki Yoshida.  The subroutines are
/    essentially identical to the Gadget cooling routines, with an
/    Enzo-friendly wrapper around them.  As of the addition of this
/    comment to the code (Feb. 2004) the cooling code is private and
/    NOT FOR PUBLIC RELEASE until Volker makes the cooling code public
/    in Gadget.  See the Gadget web page for more details:
/
/      http://www.mpa-garching.mpg.de/~volker/gadget/
/
/      --B.W.O'Shea, Feb. 2004

*/

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "Gadget.h"

 Real *BetaH0, *BetaHep, *Betaff;
 Real *AlphaHp, *AlphaHep, *Alphad, *AlphaHepp;
 Real *GammaeH0, *GammaeHe0, *GammaeHep;
 Real nH0, nHp, nHep, nHe0, nHepp;
 Real bH0, bHep, bff, aHp, aHep, aHepp, ad, geH0, geHe0, geHep;
 Real J_UV, gJH0, gJHep, gJHe0, epsH0, epsHep, epsHe0;
 Real a0, planck, ev, e0_H, e0_He, e0_Hep;
 Real Tmin,Tmax,deltaT;
 Real nHcgs, XH;
 Real yhelium;
 Real ne;
 Real DoCool_u_old_input, DoCool_rho_input, DoCool_dt_input, DoCool_ne_guess_input;
 Real inlogz[TABLESIZE];
 Real gH0[TABLESIZE], gHe[TABLESIZE], gHep[TABLESIZE];
 Real eH0[TABLESIZE], eHe[TABLESIZE], eHep[TABLESIZE];
 Eint nheattab;                /* length of table */
 Real ethmin;                /* minimum internal energy for neutral gas */
 Real mhboltz;               /* hydrogen mass over Boltzmann constant */





