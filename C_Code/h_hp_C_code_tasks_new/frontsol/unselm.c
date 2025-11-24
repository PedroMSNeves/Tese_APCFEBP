#include <stdio.h>
#include <math.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "commons/sml2.h"

#include "unselm.h"

void unselm(int Iel, int Aidx, double *Flhs, double *Ubuf) {
    const double sml = 1.e-30;
    const double dzero = 0.0;


    // Set up pointers into Flhs
    int id = Aidx;
    int idm = id - 1;
    int idp = id + 1;

    // Set the offset for row manipulation
    int k = idm * KFW;
    int mp = k + id;

    // Pull the diagonal entry
    double pivot = Flhs[mp - 1];

    if (IPRPIV == 1) {
        fprintf(NFSOUT, "IEL,NFW,ID,PIVOT %5d %5d %5d %11.3e\n", Iel, NFW, id, pivot);
    }

    // Check for zero pivots
    if (fabs(pivot) <= sml) {
        IERR = 2;
        return;
    }

    // Increment counters based on pivot value
    if (pivot < dzero) {
        NNEGP = NNEGP+1;
    }
    if (pivot > dzero) {
        NPOSP = NPOSP+1;
    }

    // Copy the assembled Flhs row into Ubuf
    for (int i = 1; i <= NFW; i++) {
        Ubuf[i - 1] = Flhs[k + i - 1];
    }

    // Perform the lhs elimination
    k = 0;
    int kk = 0;

    for (int i = 1; i <= idm; i++) {
        double s = Flhs[id + k - 1] / pivot;

        // Don't operate on zero elements
        if (fabs(s) <= sml2) {
            int m = k + idm;
        } else {
            // Elimination for block b1
            for (int j = 1; j <= idm; j++) {
                int m = j + k;
                Flhs[m - 1] = Flhs[m - 1] - s * Ubuf[j - 1];
            }
        }

        int m = k - 1;

        // Don't operate on zero elements
        if (fabs(s) <= sml2) {
            for (int j = idp; j <= NFW; j++) {
                Flhs[j + m - 1] = Flhs[j + k - 1];
            }
        } else {
            // Elimination for block b2
            for (int j = idp; j <= NFW; j++) {
                Flhs[j + m - 1] = Flhs[j + k - 1] - s * Ubuf[j - 1];
            }
        }

        // Store the k(i,m)/k(m,m) terms
        k = k + KFW;
        Flhs[k - KFW + NFW - 1] = s;
    }

    // Loop through the dof below the elimination dof in the front
    k = k + KFW;
    for (int i = idp; i <= NFW; i++) {
        double s = Flhs[id + k - 1] / pivot;
        int m = k - KFW;

        // Don't operate on zero elements
        if (fabs(s) <= sml2) {
            for (int j = 1; j <= idm; j++) {
                Flhs[j + m - 1] = Flhs[k + j - 1];
            }
        } else {
            // Elimination for block b3
            for (int j = 1; j <= idm; j++) {
                Flhs[j + m - 1] = Flhs[k + j - 1] - s * Ubuf[j - 1];
            }
        }

        m = m - 1;

        // Don't operate on zero elements
        if (fabs(s) <= sml2) {
            for (int j = idp; j <= NFW; j++) {
                Flhs[m + j - 1] = Flhs[k + j - 1];
            }
        } else {
            // Elimination for block b4
            for (int j = idp; j <= NFW; j++) {
                Flhs[m + j - 1] = Flhs[k + j - 1] - s * Ubuf[j - 1];
            }
        }

        // Store the k(i,m)/k(m,m) terms
        Flhs[k - KFW + NFW - 1] = s;
        k = k + KFW;
    }

    return;
}