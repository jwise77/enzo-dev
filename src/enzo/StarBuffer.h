/***********************************************************************
/
/  STAR PARTICLE STRUCTURE FOR COMMUNICATION
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#ifndef __STARBUFFER_H
#define __STARBUFFER_H

#define MAX_ACCR 100

struct StarBuffer {
  FLOAT	pos[MAX_DIMENSION];
  Real		vel[MAX_DIMENSION];
  Real		delta_vel[MAX_DIMENSION];
  Eint		naccretions;
  Real		accretion_rate[MAX_ACCR];
  Real         last_accretion_rate;
  FLOAT	accretion_time[MAX_ACCR];
  double       	Mass;
  double       	FinalMass;
  Real		DeltaMass;
  Real		BirthTime;
  Real		LifeTime;
  Real         Metallicity;
  Real         deltaZ;
  Eint		FeedbackFlag;
  Eint		Identifier;
  Eint		level;
  Eint		GridID;
  bool          AddedEmissivity;
  star_type	type;
  Real         accreted_angmom[MAX_DIMENSION];  
  double        NotEjectedMass;
};

#endif
