#include <stdio.h>
#include <stdlib.h>
#include "../module/control.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "exact.h"

#include "getd.h"

void getd(double X, double *Zval) {
    double zdval1, zdval2;

    if (NEXACT == 1) {
        exact(X, Zval, &zdval1, &zdval2);
    } else {
        fprintf(stderr, "getd: UNFINISHED !!\n");
        exit(1);
    }
}
