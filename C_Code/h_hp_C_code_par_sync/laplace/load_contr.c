#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../module/data_structure1D.h"
#include "../commons/cint.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../elem_util/shape1.h"
#include "../data/getf.h"
#include "../utilities/pause.h"

#include "load_contr.h"

void load_contr(int Norder, double Xnod[2], double Xsub[2], double Zdbload[NPMAX+1], double *Dlength) {
    int nrdof, nint, l, k, iprint = 0;
    double eta, wa, xi, x, dxdxi, weight, zfrhs;
    double vshap[NPMAX+1], dvshap[NPMAX+1];
    double dxideta = Xsub[1] - Xsub[0];

    if (iprint == 1) {
        printf("load_contr: xsub = %10.5f %10.5f\n", Xsub[0], Xsub[1]);
    }

    nrdof = Norder + 1;

    // Initiate the load
    for (k = 1; k <= nrdof; k++) {
        Zdbload[k-1] = ZERO;
    }
    *Dlength = 0.0;

    nint = Norder;

    // Loop through integration points within the subelement
    for (l = 1; l <= nint; l++) {
        // Use Gaussian integration
        eta = XIGAUS1[l-1][nint-1]; // Changed this to have -1 on the second index
        wa = WAGAUS1[l-1][nint-1];

        // Transform to master element coordinates
        xi = Xsub[0] * (1.0 - eta) + Xsub[1] * eta;

        // Evaluate derivatives and values of the shape functions at the point
        shape1(xi, Norder, vshap, dvshap);

        // Determine physical coordinate and its derivative wrt master coordinates
        x = 0.0;
        dxdxi = 0.0;
        for (k = 1; k <= 2; k++) {
            x += Xnod[k-1] * vshap[k-1];
            dxdxi += Xnod[k-1] * dvshap[k-1];
        }
        weight = wa * dxdxi * dxideta;

        // Get the source term
        getf(x, &zfrhs);

        // Loop through dofs
        for (k = 1; k <= nrdof; k++) {
            // Accumulate for the load vector
            Zdbload[k-1] += zfrhs * vshap[k-1] * weight;
        }

        // And for the length in terms of reference coordinates
        *Dlength += wa * dxideta;
    }

    if (iprint == 1) {
        printf("load_contr: Zdbload = ");
        for (k = 1; k <= nrdof; k++) {
            printf("%12.5e ", Zdbload[k-1]);
        }
        printf("\n");
        pause();
    }

    if (fabs(*Dlength - dxideta) > 1.0e-13) {
        printf("Norder = %d\n", Norder);
        printf("load_contr: Dlength, dxideta = %22.15e %22.15e\n", *Dlength, dxideta);
        exit(1);
    }
}