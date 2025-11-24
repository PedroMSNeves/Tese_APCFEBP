#include <stdio.h>
#include <math.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "commons/sml2.h"

#include "symelm.h"

void symelm(int Iel, double Aidx, double *Flhs, double *Ubuf) {
    const double sml = 1.e-30;
    const double dzero = 0.0;

    int iprint = 0;
    if (iprint == 1) {
        printf("SYMELM: Iel,Aidx,Flhs,Ubuf = %d, %f\n", Iel, Aidx);
        for (int iii = 1; iii <= 10; iii++) {
            printf("%e ", Flhs[iii-1]);
        }
        printf("\n");
        for (int iii = 1; iii <= 10; iii++) {
            printf("%e ", Ubuf[iii-1]);
        }
        printf("\n");
    }

    // Set up pointers into Flhs
    int id = (int)round(Aidx);
    int mp = (id * (id + 1)) / 2;
    int idm = id - 1;
    int idp = id + 1;
    int m = mp - id + 1;
    int k = 1;

    // Pull the diagonal entry
    double pivot = Flhs[mp - 1];

    if (IPRPIV == 1) {
        fprintf(NFSOUT, "IEL,NFW,ID,PIVOT %5d %5d %5d %11.3e\n", Iel, NFW, id, pivot);
    }

    Ubuf[id - 1] = pivot;

    // Check for zero pivots
    if (fabs(pivot) <= sml) {
        int IERR = 2;
        return;
    }

    if (pivot < dzero) {
        NNEGP = NNEGP+1;
    }
    if (pivot > dzero) {
        NPOSP = NPOSP+1;
    }

    // Perform the lhs elimination
    for (int i = 1; i <= idm; i++) {
        double s = Flhs[m - 1];
        Ubuf[i - 1] = s / pivot;

        if (fabs(s) <= sml2) {
            m = m + 1;
            k = k + i;
            continue;
        }

        for (int j = 1; j <= i; j++) {
            Flhs[k - 1] = Flhs[k - 1] - s * Ubuf[j - 1];
            k = k + 1;
        }

        m = m + 1;
    }

    m = mp;
    k = 0;
    for (int i = idp; i <= NFW; i++) {
        int nn = m - id;
        m = m + id + k;
        int n = m - id;
        double s = Flhs[m - 1];
        Ubuf[i - 1] = s / pivot;

        if (fabs(s) <= sml2) {
            for (int j = 1; j <= idm; j++) {
                Flhs[nn + j - 1] = Flhs[n + j - 1];
            }
            nn = nn - 1;
            for (int j = idp; j <= i; j++) {
                Flhs[nn + j - 1] = Flhs[n + j - 1];
            }
            k = k + 1;
            continue;
        }

        for (int j = 1; j <= idm; j++) {
            Flhs[nn + j - 1] = Flhs[n + j - 1] - s * Ubuf[j - 1];
        }
        nn = nn - 1;
        for (int j = idp; j <= i; j++) {
            Flhs[nn + j - 1] = Flhs[n + j - 1] - s * Ubuf[j - 1];
        }
        k = k + 1;
    }

    return;
}