extern "C" void FORTRAN_NAME(pgas2d_dual)(Real *dslice, Real *eslice, Real *geslice, Real *pslice,
                                          Real *uslice, Real *vslice, Real *wslice, Real *eta1,
                                          Real *eta2, Eint *idim, Eint *jdim, Eint *i1, Eint *i2,
                                          Eint *j1, Eint *j2, Real *gamma, Real *pmin);

extern "C" void FORTRAN_NAME(pgas2d)(Real *dslice, Real *eslice, Real *pslice, Real *uslice,
                                     Real *vslice, Real *wslice, Eint *idim, Eint *jdim, Eint *i1,
                                     Eint *i2, Eint *j1, Eint *j2, Real *gamma, Real *pmin);

extern "C" void FORTRAN_NAME(calcdiss)(Real *dslice, Real *eslice, Real *uslice, Real *v, Real *w,
                                       Real *pslice, Real *dx, Real *dy, Real *dz, Eint *idim,
                                       Eint *jdim, Eint *kdim, Eint *i1, Eint *i2, Eint *j1,
                                       Eint *j2, Eint *k, Eint *nzz, Eint *idir, Eint *dimx,
                                       Eint *dimy, Eint *dimz, Real *dt, Real *gamma, Eint *idiff,
                                       Eint *iflatten, Real *diffcoef, Real *flatten);

extern "C" void FORTRAN_NAME(inteuler)(
    Real *dslice, Real *pslice, Eint *gravity, Real *grslice, Real *geslice, Real *uslice,
    Real *vslice, Real *wslice, Real *dxi, Real *flatten, Eint *idim, Eint *jdim, Eint *i1,
    Eint *i2, Eint *j1, Eint *j2, Eint *idual, Real *eta1, Real *eta2, Eint *isteep, Eint *iflatten,
    Eint *iconsrec, Eint *iposrec, Real *dt, Real *gamma, Eint *ipresfree, Real *dls, Real *drs,
    Real *pls, Real *prs, Real *gels, Real *gers, Real *uls, Real *urs, Real *vls, Real *vrs,
    Real *wls, Real *wrs, Eint *ncolor, Real *colslice, Real *colls, Real *colrs);

extern "C" void FORTRAN_NAME(twoshock)(Real *dls, Real *drs, Real *pls, Real *prs, Real *uls,
                                       Real *urs, Eint *idim, Eint *jdim, Eint *i1, Eint *i2,
                                       Eint *j1, Eint *j2, Real *dt, Real *gamma, Real *pmin,
                                       Eint *ipresfree, Real *pbar, Real *ubar, Eint *gravity,
                                       Real *grslice, Eint *idual, Real *eta1);

extern "C" void FORTRAN_NAME(flux_twoshock)(
    Real *dslice, Real *eslice, Real *geslice, Real *uslice, Real *vslice, Real *wslice, Real *dx,
    Real *diffcoef, Eint *idim, Eint *jdim, Eint *i1, Eint *i2, Eint *j1, Eint *j2, Real *dt,
    Real *gamma, Eint *idiff, Eint *idual, Real *eta1, Eint *ifallback, Real *dls, Real *drs,
    Real *pls, Real *prs, Real *gels, Real *gers, Real *uls, Real *urs, Real *vls, Real *vrs,
    Real *wls, Real *wrs, Real *pbar, Real *ubar, Real *df, Real *ef, Real *uf, Real *vf, Real *wf,
    Real *gef, Real *ges, Eint *ncolor, Real *colslice, Real *colls, Real *colrs, Real *colf);

extern "C" void FORTRAN_NAME(flux_hll)(
    Real *dslice, Real *eslice, Real *geslice, Real *uslice, Real *vslice, Real *wslice, Real *dx,
    Real *diffcoef, Eint *idim, Eint *jdim, Eint *i1, Eint *i2, Eint *j1, Eint *j2, Real *dt,
    Real *gamma, Eint *idiff, Eint *idual, Real *eta1, Eint *ifallback, Real *dls, Real *drs,
    Real *pls, Real *prs, Real *uls, Real *urs, Real *vls, Real *vrs, Real *wls, Real *wrs,
    Real *gels, Real *gers, Real *df, Real *ef, Real *uf, Real *vf, Real *wf, Real *gef, Real *ges,
    Eint *ncolor, Real *colslice, Real *colls, Real *colrs, Real *colf);

extern "C" void FORTRAN_NAME(flux_hllc)(
    Real *dslice, Real *eslice, Real *geslice, Real *uslice, Real *vslice, Real *wslice, Real *dx,
    Real *diffcoef, Eint *idim, Eint *jdim, Eint *i1, Eint *i2, Eint *j1, Eint *j2, Real *dt,
    Real *gamma, Eint *idiff, Eint *idual, Real *eta1, Eint *ifallback, Real *dls, Real *drs,
    Real *pls, Real *prs, Real *uls, Real *urs, Real *vls, Real *vrs, Real *wls, Real *wrs,
    Real *gels, Real *gers, Real *df, Real *ef, Real *uf, Real *vf, Real *wf, Real *gef, Real *ges,
    Eint *ncolor, Real *colslice, Real *colls, Real *colrs, Real *colf);

extern "C" void FORTRAN_NAME(euler)(Real *dslice, Real *pslice, Real *grslice, Real *geslice,
                                    Real *uslice, Real *vslice, Real *wslice, Real *dx,
                                    Real *diffcoef, Eint *idim, Eint *jdim, Eint *i1, Eint *i2,
                                    Eint *j1, Eint *j2, Real *dt, Real *gamma, Eint *idiff,
                                    Eint *gravity, Eint *idual, Real *eta1, Real *eta2, Real *df,
                                    Real *ef, Real *uf, Real *vf, Real *wf, Real *gef, Real *ges,
                                    Eint *ncolor, Real *colslice, Real *colf, Real *dfloor);
