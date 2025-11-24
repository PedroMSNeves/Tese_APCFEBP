#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "../module/data_structure1D.h"
#include "../commons/cint.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../elem_util/shape1.h"
#include "../data/exact.h"

#include "error_contr.h"

void error_contr(int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1], double Xsub[2], double *Derror, double *Dnorm, double *Dlength) {
    int nint, nrdof, l, k, ivar, iprint = 0;
    double eta, wa, xi, x, dxdxi, dxidx, aa, cc, weight;
    double vshap[NPMAX+1], dvshap[NPMAX+1];
    double zapp[MAXEQNS], zdapp[MAXEQNS], zdexa[MAXEQNS];
    double zexa[MAXEQNS], zdval1[MAXEQNS], zdval2[MAXEQNS];
    double dxideta;

    if (iprint == 1) {
        printf("error_contr: xsub = %10.5f %10.5f\n", Xsub[0], Xsub[1]);
    }

    *Derror = 0.0;
    *Dnorm = 0.0;
    *Dlength = 0.0;

    nint = Norder;
    nrdof = Norder + 1;
    dxideta = Xsub[1] - Xsub[0];

    for (l = 1; l <= nint; l++) {
        eta = XIGAUS1[l-1][nint-1]; // Changed this to have -1 on the second index 
        wa = WAGAUS1[l-1][nint-1];
        xi = Xsub[0] * (1.0 - eta) + Xsub[1] * eta;

        shape1(xi, Norder, vshap, dvshap);

        x = 0.0;
        dxdxi = 0.0;
        for (k = 1; k <= 2; k++) {
            x += Xnod[k-1] * vshap[k-1];
            dxdxi += Xnod[k-1] * dvshap[k-1];
        }

        dxidx = 1.0 / dxdxi;
        aa = dxidx * dxidx;
        cc = 1.0;

        for (ivar = 1; ivar <= MAXEQNS; ivar++) {
            zapp[ivar-1] = ZERO;
            zdapp[ivar-1] = ZERO;
        }

        for (k = 1; k <= nrdof; k++) {
            for (ivar = 1; ivar <= NREQNS; ivar++) {
                zapp[ivar-1] += Zdof[ivar-1][k-1] * vshap[k-1];
                zdapp[ivar-1] += Zdof[ivar-1][k-1] * dvshap[k-1];
            }
        }

        exact(x, zexa, zdval1, zdval2);

        for (ivar = 1; ivar <= NREQNS; ivar++) {
            zdexa[ivar-1] = zdval1[ivar-1] * dxdxi;
        }

        if (iprint == 1) {
            printf("error_contr: INTEGRATION POINT l = %3d x = %8.3f\n", l, x);
            for (ivar = 0; ivar < MAXEQNS; ivar++) {
                printf("             zdapp(%1d) = %12.5e zdexa(%1d) = %12.5e\n", ivar, zdapp[ivar], ivar, zdexa[ivar]);
            }
        }

        weight = wa * dxdxi * dxideta;

        for (ivar = 1; ivar <= NREQNS; ivar++) {
            //*Derror += (aa * pow(fabs(zdapp[ivar-1] - zdexa[ivar-1]), 2) + cc * pow(fabs(zapp[ivar-1] - zexa[ivar-1]), 2)) * weight;
            *Derror += (aa * (zdapp[ivar-1] - zdexa[ivar-1]) * (zdapp[ivar-1] - zdexa[ivar-1]) + cc * (zapp[ivar-1] - zexa[ivar-1]) * (zapp[ivar-1] - zexa[ivar-1])) * weight;
            if (iprint == 1) {
                printf("aa,abs(zdapp(ivar)-zdexa(ivar))**2 = %12.5e %12.5e\n", aa, pow(fabs(zdapp[ivar-1] - zdexa[ivar-1]), 2));
                printf("weight = %12.5e\n", weight);
            }
            //*Dnorm += (aa * pow(fabs(zdexa[ivar-1]), 2) + cc * pow(fabs(zexa[ivar-1]), 2)) * weight;
            *Dnorm += (aa * zdexa[ivar-1] * zdexa[ivar-1] + cc * zexa[ivar-1] * zexa[ivar-1]) * weight;
        }

        *Dlength += wa * dxideta;

        if (iprint == 1) {
            printf("             Derror,Dnorm,Dlength = %12.5e %12.5e %12.5e\n", *Derror, *Dnorm, *Dlength);
        }
    }

    if (iprint == 1) {
        printf("error_contr: Derror,Dnorm,Dlength = %12.5e %12.5e %12.5e\n", *Derror, *Dnorm, *Dlength);
    }

    if (fabs(*Dlength - dxideta) > 1.0e-13) {
        printf("error_contr: Dlength,dxideta = %12.5e %12.5e\n", *Dlength, dxideta);
        exit(1);
    }
}