/* definitions for gadget cooling.
   created by Brian O'Shea, june 2002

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

#ifndef __Gadget_h_
#define __Gadget_h_

#define NCOOLTAB 2000
#define IONIZETABLE   /* turns on ionization table - comment this out
			     to use the ionization function */
#define JAMPL 1.0     /* amplitude factor relative to input table */
#define TABLESIZE 200 /* Max # of lines in TREECOOL */
#define MAXITER 200
#define SMALLNUM 1.0e-60

#ifndef __GAMMA_DEFINED_
#define __GAMMA_DEFINED_
#define GAMMA (5.0 / 3.0)
#define GAMMA_MINUS1 (GAMMA - 1.0)
#endif

#include "EnzoPhysConstants.h"

#define MINGASTEMP 0.1
#define HYDROGEN_MASSFRAC 0.76
#define PROTONMASS enzo::phys::mh
#define BOLTZMANN enzo::phys::kboltz

#endif /* #ifndef __Gadget_h_ */

extern Real *BetaH0, *BetaHep, *Betaff;
extern Real *AlphaHp, *AlphaHep, *Alphad, *AlphaHepp;
extern Real *GammaeH0, *GammaeHe0, *GammaeHep;
extern Real nH0, nHp, nHep, nHe0, nHepp;
extern Real bH0, bHep, bff, aHp, aHep, aHepp, ad, geH0, geHe0, geHep;
extern Real J_UV, gJH0, gJHep, gJHe0, epsH0, epsHep, epsHe0;
extern Real a0, planck, ev, e0_H, e0_He, e0_Hep;
extern Real Tmin, Tmax, deltaT;
extern Real nHcgs, XH;
extern Real yhelium;
extern Real ne;
extern Real DoCool_u_old_input, DoCool_rho_input, DoCool_dt_input, DoCool_ne_guess_input;
extern Real inlogz[TABLESIZE];
extern Real gH0[TABLESIZE], gHe[TABLESIZE], gHep[TABLESIZE];
extern Real eH0[TABLESIZE], eHe[TABLESIZE], eHep[TABLESIZE];
extern Eint nheattab; /* length of table */
extern Real ethmin;   /* minimum internal energy for neutral gas */
extern Real mhboltz;  /* hydrogen mass over Boltzmann constant */
