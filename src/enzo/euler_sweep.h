extern "C" void FORTRAN_NAME(pgas2d_dual)(Real *dslice, Real *eslice, Real *geslice, Real *pslice,
                                          Real *uslice, Real *vslice, Real *wslice, Real *eta1,
                                          Real *eta2, int *idim, int *jdim, int *i1, int *i2,
                                          int *j1, int *j2, Real *gamma, Real *pmin);

extern "C" void FORTRAN_NAME(pgas2d)(Real *dslice, Real *eslice, Real *pslice, Real *uslice,
                                     Real *vslice, Real *wslice, int *idim, int *jdim, int *i1,
                                     int *i2, int *j1, int *j2, Real *gamma, Real *pmin);

extern "C" void FORTRAN_NAME(calcdiss)(Real *dslice, Real *eslice, Real *uslice, Real *v, Real *w,
                                       Real *pslice, Real *dx, Real *dy, Real *dz, int *idim,
                                       int *jdim, int *kdim, int *i1, int *i2, int *j1, int *j2,
                                       int *k, int *nzz, int *idir, int *dimx, int *dimy, int *dimz,
                                       Real *dt, Real *gamma, int *idiff, int *iflatten,
                                       Real *diffcoef, Real *flatten);

extern "C" void FORTRAN_NAME(inteuler)(
    Real *dslice, Real *pslice, int *gravity, Real *grslice, Real *geslice, Real *uslice,
    Real *vslice, Real *wslice, Real *dxi, Real *flatten, int *idim, int *jdim, int *i1, int *i2,
    int *j1, int *j2, int *idual, Real *eta1, Real *eta2, int *isteep, int *iflatten, int *iconsrec,
    int *iposrec, Real *dt, Real *gamma, int *ipresfree, Real *dls, Real *drs, Real *pls, Real *prs,
    Real *gels, Real *gers, Real *uls, Real *urs, Real *vls, Real *vrs, Real *wls, Real *wrs,
    int *ncolor, Real *colslice, Real *colls, Real *colrs);

extern "C" void FORTRAN_NAME(twoshock)(Real *dls, Real *drs, Real *pls, Real *prs, Real *uls,
                                       Real *urs, int *idim, int *jdim, int *i1, int *i2, int *j1,
                                       int *j2, Real *dt, Real *gamma, Real *pmin, int *ipresfree,
                                       Real *pbar, Real *ubar, int *gravity, Real *grslice,
                                       int *idual, Real *eta1);

extern "C" void FORTRAN_NAME(flux_twoshock)(
    Real *dslice, Real *eslice, Real *geslice, Real *uslice, Real *vslice, Real *wslice, Real *dx,
    Real *diffcoef, int *idim, int *jdim, int *i1, int *i2, int *j1, int *j2, Real *dt, Real *gamma,
    int *idiff, int *idual, Real *eta1, int *ifallback, Real *dls, Real *drs, Real *pls, Real *prs,
    Real *gels, Real *gers, Real *uls, Real *urs, Real *vls, Real *vrs, Real *wls, Real *wrs,
    Real *pbar, Real *ubar, Real *df, Real *ef, Real *uf, Real *vf, Real *wf, Real *gef, Real *ges,
    int *ncolor, Real *colslice, Real *colls, Real *colrs, Real *colf);

extern "C" void FORTRAN_NAME(flux_hll)(
    Real *dslice, Real *eslice, Real *geslice, Real *uslice, Real *vslice, Real *wslice, Real *dx,
    Real *diffcoef, int *idim, int *jdim, int *i1, int *i2, int *j1, int *j2, Real *dt, Real *gamma,
    int *idiff, int *idual, Real *eta1, int *ifallback, Real *dls, Real *drs, Real *pls, Real *prs,
    Real *uls, Real *urs, Real *vls, Real *vrs, Real *wls, Real *wrs, Real *gels, Real *gers,
    Real *df, Real *ef, Real *uf, Real *vf, Real *wf, Real *gef, Real *ges, int *ncolor,
    Real *colslice, Real *colls, Real *colrs, Real *colf);

extern "C" void FORTRAN_NAME(flux_hllc)(
    Real *dslice, Real *eslice, Real *geslice, Real *uslice, Real *vslice, Real *wslice, Real *dx,
    Real *diffcoef, int *idim, int *jdim, int *i1, int *i2, int *j1, int *j2, Real *dt, Real *gamma,
    int *idiff, int *idual, Real *eta1, int *ifallback, Real *dls, Real *drs, Real *pls, Real *prs,
    Real *uls, Real *urs, Real *vls, Real *vrs, Real *wls, Real *wrs, Real *gels, Real *gers,
    Real *df, Real *ef, Real *uf, Real *vf, Real *wf, Real *gef, Real *ges, int *ncolor,
    Real *colslice, Real *colls, Real *colrs, Real *colf);

extern "C" void FORTRAN_NAME(euler)(Real *dslice, Real *pslice, Real *grslice, Real *geslice,
                                    Real *uslice, Real *vslice, Real *wslice, Real *dx,
                                    Real *diffcoef, int *idim, int *jdim, int *i1, int *i2, int *j1,
                                    int *j2, Real *dt, Real *gamma, int *idiff, int *gravity,
                                    int *idual, Real *eta1, Real *eta2, Real *df, Real *ef,
                                    Real *uf, Real *vf, Real *wf, Real *gef, Real *ges, int *ncolor,
                                    Real *colslice, Real *colf, Real *dfloor);
