#include <stdio.h>
#include <stdlib.h>

#include "../module/control.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "exact.h"
#include "getmat.h"

#include "getf.h"

void getf(double X, double *Zf) {
    double zval, zdval1, zdval2;
    double za_coef, zda_coef, zb_coef, zc_coef;
    int iprint = 0;

    if (NEXACT == 1) {
        exact(X, &zval, &zdval1, &zdval2);
        getmat(X, &za_coef, &zda_coef, &zb_coef, &zc_coef);

        *Zf = -za_coef * zdval2 + (zb_coef - zda_coef) * zdval1 + zc_coef * zval;
    } else {
        fprintf(stderr, "getf: UNFINISHED !!\n");
        exit(1);
    }

    if (iprint == 1) {
        printf("getf: X, Zf = %12.5e  %12.5e\n", X, *Zf);
    }
}