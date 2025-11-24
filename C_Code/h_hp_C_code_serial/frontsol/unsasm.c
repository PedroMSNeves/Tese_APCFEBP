#include <stdio.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "unsasm.h"

void unsasm(double *Amdest, double *Ellhs, double *Flhs) {
    int n = 1;
    int ntemp[324]; // Adjust size as needed

    // Check if NDOFM exceeds the size of ntemp
    if (NDOFM > 324) {
        fprintf(NFSOUT, "THE TEMP ARRAY: ntemp MUST BE INCREASED IN UNSASM\n");
        IERR = 1;
        return;
    }

    // Loop through the degrees of freedom in the element
    for (int i = 1; i <= NDOFM; i++) {
        // Pull the dof destination vector (for this row)
        int mdi = (int) Amdest[i - 1];

        // Fill a temporary vector with values
        for (int j = 1; j <= NDOFM; j++) {
            ntemp[j - 1] = n + j - 1;
        }

        // Loop through the degrees of freedom in the element
        for (int j = 1; j <= NDOFM; j++) {
            // Pull the dof destination vector (for this column)
            int mdj = (int) Amdest[j - 1];

            // Determine the position in the front (function loclu)
            int ml = mdj + (mdi - 1) * NFW;

            // Assemble into the front
            Flhs[ml - 1] = Flhs[ml - 1] + Ellhs[ntemp[j - 1] - 1];
        }

        n = n + NDOFM;
    }

    return;
}