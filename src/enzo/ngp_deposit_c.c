#ifdef CONFIG_PFLOAT_16

#define ENZO_PYTHON_IMPORTED
#include "macros_and_parameters.h"
#undef ENZO_PYTHON_IMPORTED

// 10/16/2013 Sam Skillman
// Converted from ngp_deposit.F by hand.

extern "C" Eint ngp_deposit_c(FLOAT *posx, FLOAT *posy, FLOAT *posz,
    Eint *ndim, Eint *npositions, Real *mass, Real *field,
    FLOAT *leftedge, Eint *dim1, Eint *dim2, Eint *dim3,
    Real *cellsize)
{
    /* Local variables */
    Eint index;

    static Eint n, i1, j1, k1;
    const FLOAT fact = ((FLOAT) 1.0) / *cellsize;
    const FLOAT half = 0.5001;
    static FLOAT xpos, ypos, zpos;
    static FLOAT edge1, edge2, edge3;

    edge1 = (FLOAT) (*dim1) - half;
    edge2 = (FLOAT) (*dim2) - half;
    edge3 = (FLOAT) (*dim3) - half;

    Eint field_dim1, field_dim2, field_offset;
    /* Parameter adjustments */
    --mass;
    --posz;
    --posy;
    --posx;
    --leftedge;
    field_dim1 = *dim1;
    field_dim2 = *dim2;
    field_offset = 1 + field_dim1 * (1 + field_dim2);
    field -= field_offset;

    Eint np = *npositions;
    if (*ndim == 1){
        for (n=0; n<np; n++){
            xpos =  enzo::min(enzo::max((posx[n] - leftedge[0])*fact, half), edge1);

            i1 = (Eint) (xpos + ((FLOAT) 0.5));

            index = i1 + j1*(*dim1);
            field[index] += mass[n];
        }
    }

    if (*ndim == 2){
        for (n=0; n<np; n++){
            xpos =  enzo::min(enzo::max((posx[n] - leftedge[0])*fact, half), edge1);
            ypos =  enzo::min(enzo::max((posy[n] - leftedge[1])*fact, half), edge2);

            i1 = (Eint) (xpos + 0.5);
            j1 = (Eint) (ypos + 0.5);

            index = i1 + (j1 + k1*field_dim2)*field_dim1;
            field[index] += mass[n];
        }
    }

    if (*ndim == 3){
        for (n=0; n<np; n++){
            xpos =  enzo::min(enzo::max((posx[n] - leftedge[0])*fact, half), edge1);
            ypos =  enzo::min(enzo::max((posy[n] - leftedge[1])*fact, half), edge2);
            zpos =  enzo::min(enzo::max((posz[n] - leftedge[2])*fact, half), edge3);

            i1 = (Eint) (xpos + 0.5);
            j1 = (Eint) (ypos + 0.5);
            k1 = (Eint) (zpos + 0.5);

            index = i1 + (j1 + k1*field_dim2)*field_dim1;
            field[index] += mass[n];
        }
    }

    return 0;
}


#endif
