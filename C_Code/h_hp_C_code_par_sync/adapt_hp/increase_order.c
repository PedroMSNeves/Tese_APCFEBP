#include <stdio.h>
#include <stdlib.h>

#include "../commons/syscom.h"
#include "../utilities/findmax.h"

#include "increase_order.h"

void increase_order(int Nord[2], int Norderp, double Elerror[2], int *Nflag) {
    int nord_max = Norderp - 1;
    double error_max;
    int nvoid;
    int nrdof_added = 0;

    *Nflag = 0;

    // Determine the largest error contribution
    findmax(Elerror, 2, &error_max, &nvoid);

    // Increase order based on error distribution
    for (int is = 1; is <= 2; is++) {
        if (Elerror[is-1] > error_max * 0.7) {
            if (Nord[is-1] < nord_max) {
                Nord[is-1] += 1;
                nrdof_added += 1;
            }
        }
    }

    if (nrdof_added == 0) {
        *Nflag = 1;
    }
}