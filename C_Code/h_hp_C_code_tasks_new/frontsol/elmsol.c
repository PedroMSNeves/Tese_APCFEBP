#include <stdio.h>
#include <math.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "elmsol.h"

void elmsol(int Aidx, double *Ubuf, double *Bbuf, double *Xfrnt) {
    const double one = 1.0;
    int iprint = 0;

    int id = Aidx;
    int idm = id - 1;
    int idp = id + 1;

    if (iprint == 1) {
        printf("ELMSOL: Aidx = %d\n", Aidx);
    }

    double f1, f2;
    if (ISYM == 1 || ISYM == 4) {
        f1 = Ubuf[id-1];
        f2 = one;
    } else {
        f1 = one;
        f2 = Ubuf[id-1];
    }

    for (int in = 1; in <= NRHS; in++) {
        int iuu = NFW;
        int ja = (in - 1) * MFW;
        int ia = ja + NFW - 1;

        double s = Bbuf[in - 1] / f1;
        if (iprint == 1) {
            printf("ELMSOL: in,Bbuf(in) = %d, %f\n", in, Bbuf[in - 1]);
            printf("ELMSOL: f1 = %f\n", f1);
            printf("ELMSOL: s = %f\n", s);
        }

        for (int i = idp; i <= NFW; i++) {
            Xfrnt[ia] = Xfrnt[ia-1];
            s = s - Ubuf[iuu - 1] * Xfrnt[ia-1];
            ia = ia - 1;
            iuu = iuu - 1;
        }

        iuu = iuu - 1;

        for (int i = 1; i <= idm; i++) {
            s = s - Ubuf[iuu - 1] * Xfrnt[ia-1];
            ia = ia - 1;
            iuu = iuu - 1;
        }

        Xfrnt[ja + id - 1] = s / f2;
    }

    return;
}