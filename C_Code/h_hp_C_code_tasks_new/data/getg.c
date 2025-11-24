#include <stdlib.h>
#include <stdio.h>
#include "../module/control.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "exact.h"
#include "getmat.h"
#include "getc.h"

#include "getg.h"

void getg(double X, double Rn, int Iflag, double *Zgrhs) {
    double zval, zdval1, zdval2;
    double za_coef, zda_coef, zb_coef, zc_coef;
    double Zbeta;

    if (NEXACT == 1) {
        exact(X, &zval, &zdval1, &zdval2);
        getmat(X, &za_coef, &zda_coef, &zb_coef, &zc_coef);

        switch (Iflag) {
            case 2: // Neumann BC
                *Zgrhs = za_coef * zdval1 * Rn;
                break;
            case 3: // Cauchy BC
                getco(X, &Zbeta);
                *Zgrhs = za_coef * zdval1 * Rn + Zbeta * zval;
                break;
            default:
                fprintf(stderr, "getg: Invalid Iflag value\n");
                break;
        }
    } else {
        fprintf(stderr, "getg: UNFINISHED !!\n");
        exit(1);
    }
}