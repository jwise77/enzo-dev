/*****************************************************************************
 *                                                                           *
 * Copyright 2006 Daniel R. Reynolds                                         *
 * Copyright 2006 Laboratory for Computational Astrophysics                  *
 * Copyright 2006 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Enzo Vector Class, used within linear and nonlinear solvers
/
/  written by: Daniel Reynolds
/  date:       May, 2006
/  modified1:  
/
/  PURPOSE: This class defines a general Enzo vector (one level only).  
/  In addition to containing general 3D local domain data, it contains 
/  a data pointer array.  For each species included in the vector, 
/  this data pointer array contains a pointer to a 3D dataset, 
/  containing the actual vector entries.  Each 3D data set is defined 
/  as generally as possible, such that in each dimension the local 
/  array length is set to be, e.g. Nx0 + Ng0l + Ng0r, where Nx0 
/  represents the number of active local entries, Nx0l represents the 
/  number of ghost cells at the left x0 face, and Nx0r represents the 
/  number of ghost cells at the right x0 face.
/
************************************************************************/

#ifndef ENZO_VECTOR_DEFINED__
#define ENZO_VECTOR_DEFINED__


class EnzoVector {
  
 private:

  // local lengths
  Eint Nx0;        // x0 local active length
  Eint Nx1;        // x1 local active length
  Eint Nx2;        // x2 local active length
  Eint Ng0l;       // x0 left face ghost cells
  Eint Ng0r;       // x0 right face ghost cells
  Eint Ng1l;       // x1 left face ghost cells
  Eint Ng1r;       // x1 right face ghost cells
  Eint Ng2l;       // x2 left face ghost cells
  Eint Ng2r;       // x2 right face ghost cells
  Eint Nspecies;   // number of species in this vector
  Eint Nglobal;    // total active cells (all procs)
  Real **data;   // array of data arrays
  bool owndata;   // flag denoting whether vector or calling routine owns data
  
  // parallelism information (see EnzoVector_Exchange* for more info.)
  Eint Nbors[3][2];  // neighbor procs in each direction 
                    // (set to MPI_PROC_NULL (or -3) for none)
  Eint NborGhosts[3][2];  // ghost zones that each neighbor expects
                    // size of each send/recv buffer
  Eint x0Lsendsize, x0Rsendsize, x0Lrecvsize, x0Rrecvsize;
  Eint x1Lsendsize, x1Rsendsize, x1Lrecvsize, x1Rrecvsize;
  Eint x2Lsendsize, x2Rsendsize, x2Lrecvsize, x2Rrecvsize;
  Eint x0Lsendsize_comp, x0Rsendsize_comp, x0Lrecvsize_comp, x0Rrecvsize_comp;
  Eint x1Lsendsize_comp, x1Rsendsize_comp, x1Lrecvsize_comp, x1Rrecvsize_comp;
  Eint x2Lsendsize_comp, x2Rsendsize_comp, x2Lrecvsize_comp, x2Rrecvsize_comp;
                    // send/recv buffers
  Real *SendBufX0l, *RecvBufX0l, *SendBufX0r, *RecvBufX0r;
  Real *SendBufX1l, *RecvBufX1l, *SendBufX1r, *RecvBufX1r;
  Real *SendBufX2l, *RecvBufX2l, *SendBufX2r, *RecvBufX2r;
  Real *SendBufX0l_comp, *RecvBufX0l_comp, *SendBufX0r_comp, *RecvBufX0r_comp;
  Real *SendBufX1l_comp, *RecvBufX1l_comp, *SendBufX1r_comp, *RecvBufX1r_comp;
  Real *SendBufX2l_comp, *RecvBufX2l_comp, *SendBufX2r_comp, *RecvBufX2r_comp;
                    // MPI_Request handles (must declare as void* here since 
                    // Enzo re-maps int types, making include files messy)
  void *id_recv_x0l, *id_send_x0l, *id_recv_x0l_comp, *id_send_x0l_comp;
  void *id_recv_x0r, *id_send_x0r, *id_recv_x0r_comp, *id_send_x0r_comp;
  void *id_recv_x1l, *id_send_x1l, *id_recv_x1l_comp, *id_send_x1l_comp;
  void *id_recv_x1r, *id_send_x1r, *id_recv_x1r_comp, *id_send_x1r_comp;
  void *id_recv_x2l, *id_send_x2l, *id_recv_x2l_comp, *id_send_x2l_comp;
  void *id_recv_x2r, *id_send_x2r, *id_recv_x2r_comp, *id_send_x2r_comp;


 public:

  // Constructor
  EnzoVector(Eint Nx0, Eint Nx1, Eint Nx2, 
	     Eint Ng0l, Eint Ng0r, Eint Ng1l, 
	     Eint Ng1r, Eint Ng2l, Eint Ng2r, Eint Ns,
	     Eint NBx0L, Eint NBx0R, Eint NBx1L, 
	     Eint NBx1R, Eint NBx2L, Eint NBx2R);
  
  // Constructor (overloaded -- sets data to pre-allocated space)
  EnzoVector(Eint Nx0, Eint Nx1, Eint Nx2, 
	     Eint Ng0l, Eint Ng0r, Eint Ng1l, 
	     Eint Ng1r, Eint Ng2l, Eint Ng2r, Eint Ns,
	     Eint NBx0L, Eint NBx0R, Eint NBx1L, 
	     Eint NBx1R, Eint NBx2L, Eint NBx2R,
	     Real **userdata);
  
  // Constructor (overloaded -- sets data arrays to NULL)
  EnzoVector(Eint Nx0, Eint Nx1, Eint Nx2, 
	     Eint Ng0l, Eint Ng0r, Eint Ng1l, 
	     Eint Ng1r, Eint Ng2l, Eint Ng2r, Eint Ns,
	     Eint NBx0L, Eint NBx0R, Eint NBx1L, 
	     Eint NBx1R, Eint NBx2L, Eint NBx2R, Eint Empty);
  
  // Destructor
  ~EnzoVector();
  

  // Vector operations

  //   Clone a vector, creating new data arrays
  EnzoVector* clone() const;

  //   Clone a vector, using provided data arrays
  EnzoVector* clone(Real **userdata) const;

  //   Writes a given species to file (no ghosts)
  Eint write(const char *outfile, Eint species) const;

  //   Writes a given species to file (with ghosts)
  Eint writeall(const char *outfile, Eint species) const;

  //   Communicates ghost cells with neighbors
  Eint exchange();
  Eint exchange_component(Eint species);

  //   Initiates ghost cell communication with neighbors
  Eint exchange_start();
  Eint exchange_start_component(Eint species);

  //   Finishes ghost cell communication with neighbors
  Eint exchange_end();
  Eint exchange_end_component(Eint species);

  //   Set/Get data array for a given species
  Real* GetData(Eint species);
  Eint SetData(Eint species, Real *NewArray);

  //   Returns data values by location in 3-space and by species
  Real operator()(Eint i, Eint j, Eint k, Eint s) {
    return data[s][(k*(Nx1+Ng1l+Ng1r)+j)*(Nx0+Ng0l+Ng0r)+i];
  };

  //   Returns dimensional size
  Eint size(Eint *n0, Eint *n1, Eint *n2, Eint *ns, Eint *g0l, 
	   Eint *g0r, Eint *g1l, Eint *g1r, Eint *g2l, Eint *g2r);

  //   Copies the values from a vector x (including ghost cells)
  Eint copy(EnzoVector *x);

  //   Copies the values from a vector x (including ghost cells)
  Eint copy_component(EnzoVector *x, Eint c);

  //   Vector linear sum operation, this = a*x + b*y
  Eint linearsum(Real a, EnzoVector *x, Real b, EnzoVector *y);

  //   Vector axpy operation, this += a*x
  Eint axpy(Real a, EnzoVector *x);

  //   Vector axpy operation (single component), this += a*x
  Eint axpy_component(Real a, EnzoVector *x, Eint c);

  //   Vector scale operation, this *= a
  Eint scale(Real a);

  //   Vector component scale operation, this *= a
  Eint scale_component(Eint var, Real a);

  //   Vector component log operation, this = log(this) || -12000 (if value == 0)
  Eint log_component(Eint var);

  //   Vector component exp operation, this = exp(this)
  Eint exp_component(Eint var);

  //   Vector constant operation, this(i) = a
  Eint constant(Real a);

  //   Vector add const operation, this(i) += a
  Eint addconst(Real a);

  //   Vector component add const operation, this(i) += a
  Eint addconst_component(Eint var, Real a);

  //   Vector absolute value,  this(i) = |x(i)|
  Eint abs(EnzoVector *x);

  //   Vector product operation, this(i) = x(i)*y(i)
  Eint product(EnzoVector *x, EnzoVector *y);

  //   Vector quotient operation, this(i) = x(i)/y(i)
  //   [assumes y(i) != 0]
  Eint quotient(EnzoVector *x, EnzoVector *y);

  //   Vector minquotient operation, returns
  //   min(this(i)/y(i)) over all y(i)!=0
  Real minquotient(EnzoVector *y);

  //   Vector inverse operation, this(i) = 1.0/x(i)
  //   [assumes x(i) != 0]
  Eint inverse(EnzoVector *x);

  //   Vector constraint checking operation, 
  //   this(i) = 0.0 where constraints true, 1.0 where false
  //   Test:  if c[i] =  2.0, then x[i] must be >  0.0
  //          if c[i] =  1.0, then x[i] must be >= 0.0
  //          if c[i] = -1.0, then x[i] must be <= 0.0
  //          if c[i] = -2.0, then x[i] must be <  0.0
  //   if all constraints satisfied, returns true
  bool constraintcheck(EnzoVector *c, EnzoVector *x);

  //   Vector dot-product,  dot(this,x)
  Real dot(EnzoVector *x) const;

  //   Vector RMS norm,  sqrt(dot(this,this)/Nglobal)
  Real rmsnorm() const;

  //   Component RMS norm,  sqrt(dot(this,this)/Nglobal)
  Real rmsnorm_component(Eint var) const;

  //   Vector weighted RMS norm,  sqrt(dot(this*w,this*w)/Nglobal)
  Real wrmsnorm(EnzoVector *w) const;

  //   Vector weighted L-2 norm, sqrt(dot(this*w,this*w))
  Real wl2norm(EnzoVector *w) const;

  //   Vector L-1 norm,  sum(abs(this))
  Real l1norm() const;

  //   Vector infinity (max) norm,  max(abs(this))
  Real infnorm() const;
  
  //   Component infinity (max) norm,  max(abs(this[var]))
  Real infnorm_component(Eint var) const;
  
  //   Relative pointwise difference,  max(abs(this(var)-x)/abs(this(var)))
  //   (assumes this vector is nonzero everywhere)
  Real relative_difference(Real *x, Eint var) const;
  
  //   Relative volumetric difference,  rmsnorm(abs(this(var)-x)/abs(this(var)))
  //   (assumes this vector is nonzero everywhere)
  Real relative_vol_difference(Real *x, Eint var) const;
  
  //   Vector minimum value,  min(this)
  Real minval() const;
  
  //   Vector test routine
  Eint test();

};
  
#endif
