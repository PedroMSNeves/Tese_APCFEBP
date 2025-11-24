#include <math.h>
#include <stdio.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "commons/sml2.h"

#include "elmrhs.h"

void elmrhs(int Aid, int Inc, double *Frhs, double *Ubuf, double *Bbuf) {
    int id = Aid;
    int idm = id - 1;
    int idp = id + 1;
    int im = 0;

    // Loop over the number of rhs in the model
    for (int in = 1; in <= NRHS; in++) {
        int iuu = 1;
        int ii1, ii2;
        // Pull f(m)
        double s = Frhs[im + id-1];

        // Load the rhs elimination buffer with the last f(i)'
        Bbuf[in - 1] = s;

        // Don't operate on zero elements
        if (fabs(s) <= sml2) {
            iuu = iuu + idm * Inc;
            goto skip_elimination;
        }

        ii1 = im + 1;
        ii2 = im + idm;

        // Loop over the front dof, up to the dof we are eliminating
        for (int ii = ii1; ii <= ii2; ii++) {
            Frhs[ii-1] = Frhs[ii-1] - s * Ubuf[iuu - 1];
            iuu = iuu + Inc;
        }

    skip_elimination:
        if (ISYM == 1 || ISYM == 4) iuu = iuu + 1;

        // Loop through the dof below the elimination dof in the front
        if (idp <= NFW) {
            ii1 = im + idp;
            ii2 = im + NFW;

            // Don't operate on zero elements
            if (fabs(s) <= sml2) {
                for (int ii = ii1; ii <= ii2; ii++) {
                    Frhs[ii - 2] = Frhs[ii-1];
                }
                iuu = iuu + (NFW - idp + 1) * Inc;
            } else {
                for (int ii = ii1; ii <= ii2; ii++) {
                    Frhs[ii - 2] = Frhs[ii-1] - s * Ubuf[iuu - 1];
                    iuu = iuu + Inc;
                }
            }
        }

        im = im + MFW;
    }

    return;
}