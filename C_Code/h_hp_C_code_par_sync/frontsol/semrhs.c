#include <stddef.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "semrhs.h"

void semrhs(const double *Amdest, const double *Elrhs, double *Frhs) {
    int n = 1;

    // Loop over the number of rhs's
    for (int in = 1; in <= NRHS; in++) {
        // Loop through the dof in the element
        for (int i = 1; i <= NDOFM; i++) {
            // Pull the dof destination vector
            int md = (int) Amdest[i - 1];

            // Determine the position in the front (function locr)
            int j = (in - 1) * MFW + md;

            // Assemble the rhs into the front
            Frhs[j - 1] += Elrhs[n - 1];
            n++;
        }
    }
}