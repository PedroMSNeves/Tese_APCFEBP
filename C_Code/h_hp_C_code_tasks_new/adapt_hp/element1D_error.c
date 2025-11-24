#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../module/data_structure1D.h"

#include "../commons/syscom.h"
#include "../commons/cint.h"
#include "../commons/cpmax.h"

#include "../elem_util/shape1.h"
#include "../utilities/pause.h"

#include "element1D_error.h"

void element1D_error(int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1], double *Derror) {
    double vshap[NPMAX+1], dvshap[NPMAX+1];
    double zdapp[MAXEQNS];
    double dxdxi, dxidx, aa, xi, wa, weight;
    int nint, nrdof, iprint = 0;

    // Initiate error
    *Derror = 0.0;
    dxdxi = Xnod[1] - Xnod[0];
    dxidx = 1.0 / dxdxi;
    aa = dxidx * dxidx;

    // Select Gaussian integration rules for the element and set number of integration points
    nint = Norder;

    // Loop through integration points
    for (int l = 1; l <= nint; l++) {
        // Use Gaussian integration
        xi = XIGAUS1[l-1][nint-1];
        wa = WAGAUS1[l-1][nint-1];
        weight = wa * dxdxi;

        // Evaluate derivatives and values of the shape functions at the point
        shape1(xi, Norder, vshap, dvshap);
        nrdof = Norder + 1;

        // Evaluate the derivatives of approximate solution wrt master element coordinates
        for (int i = 1; i <= MAXEQNS; i++) {
            zdapp[i-1] = ZERO;
        }
        for (int i = 1; i <= NREQNS; i++) {
            for (int k = 1; k <= nrdof; k++) {
                zdapp[i-1] += Zdof[i-1][k-1] * dvshap[k-1];
            }
        }

        // Accumulate for the error
        for (int ivar = 1; ivar <= NREQNS; ivar++) {
            *Derror += aa * fabs(zdapp[ivar-1]) * fabs(zdapp[ivar-1]) * weight;
        }

        if (iprint == 1) {
            printf("element1D_error: l,Derror = %2d, %12.5e\n", l, *Derror);
            for (int ivar = 1; ivar <= NREQNS; ivar++) {
                printf("                 zdapp = %12.5e\n", zdapp[ivar-1]);
            }
        }
    }

    if (iprint == 1) {
        // Pause for debugging
        pause();
    }
}