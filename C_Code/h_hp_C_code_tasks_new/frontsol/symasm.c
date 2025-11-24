#include <stdio.h>
#include <stdlib.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "symasm.h"

void symasm(double *Amdest, double *Ellhs, double *Flhs) {
    int n = 1;
    int ntemp[10000]; // Adjust size as needed

    // Check if NDOFM exceeds the size of ntemp
    if (NDOFM > 10000) {
        fprintf(NFSOUT, "THE TEMP ARRAY: ntemp MUST BE INCREASED IN SYMASM\n");
        IERR = 1;
        return;
    }

    // Loop through the degrees of freedom in the element
    for (int i = 1; i <= NDOFM; i++) {
        // Pull the dof destination vector (for this row)
        int mi = (int)Amdest[i - 1];

        // Fill a temporary vector with values
        for (int j = 1; j <= i; j++) {
            ntemp[j - 1] = n + j - 1;
        }

        // Loop through lower triangular dof for this element
        for (int j = 1; j <= i; j++) {
            // Pull the dof destination vector (for this column)
            int mj = (int)Amdest[j - 1];

            // Determine the position in the front (function locls)
            int k = (mi > mj) ? mi : mj;
            int l = (mi < mj) ? mi : mj;
            int mk = k * (k - 1) / 2 + l;

            // Assemble into the front
            Flhs[mk - 1] = Flhs[mk - 1] + Ellhs[ntemp[j - 1] - 1];
        }

        n = n + i;
    }

    return;
}