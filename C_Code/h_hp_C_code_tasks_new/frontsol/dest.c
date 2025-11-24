#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "../utilities/pause.h"
#include "../utilities/modr.h"

#include "dest.h"

void dest(int Nd, double *Aldest, int *Nee, double *Amdest, double *Andest) {
    int i, j, l, m, n, ldest, km, kn, ne;
    int iprint = 0;


    if (iprint == 1) {
        printf("DEST: Nd, Aldest = %d\n", Nd);
        for (int iii = 1; iii <= Nd; iii++) {
            printf("%10.1f", Aldest[iii-1]);
        }
        printf("\n");
        pause();
    }

    // Initialize
    NFW = 0;
    km = 1;
    kn = 1;
    NDOFM = 0;
    ne = 0;

    // Create the element dof destination vectors (Amdest)
    for (i = 1; i <= Nd; i++) {
        ldest = Aldest[i-1];
        m = modr(ldest, 10);
        n = modr(ldest, 10 * NICMUL) / 10;
        NDOFM += n;
        if (m >= 2) ne += n;
        l = ldest / (10 * NICMUL) - 1;

        for (j = 1; j <= n; j++) {
            Amdest[km - 1] = l + j;
            if (m >= 2) {
                Amdest[km - 1] = -Amdest[km - 1];
                Andest[kn - 1] = l + j;
                kn++;
            }
            km++;
        }

        l = abs((int)round(Amdest[km - 2]));
        if (l > NFW) NFW = l;
    }

    // Create the elimination destination vector array (Andest)
    for (i = 1; i <= ne; i++) {
        j = i + 1;
        for (l = j; l <= ne; l++) {
            int ndi = Andest[i-1];
            int ndl = Andest[l-1];
            if (ndi < ndl) ndl = ndl - 1;
            Andest[l-1] = ndl;
        }
    }

    *Nee = ne;

    if (IPRDES != 1) return;

    fprintf (NFSOUT,"IN DEST: NODAL DESTINATION VECTORS: ");
    for (i = 1; i <= Nd; i++) {
        fprintf(NFSOUT, "%7d", (int)round(Aldest[i-1]));
    }
    fprintf(NFSOUT, "\n");
    fprintf(NFSOUT, "DOF DESTINATION VECTORS: ");
    for (i = 1; i <= NDOFM; i++) {
        fprintf(NFSOUT, "%7d", (int)round(Amdest[i-1]));
    }
    fprintf(NFSOUT, "\n");
    if (ne != 0) {
        fprintf(NFSOUT, "ELIM. DESTINATION VECTORS: ");
        for (i = 1; i <= ne; i++) {
            fprintf(NFSOUT, "%7d", (int)round(Andest[i-1]));
        }
        fprintf(NFSOUT, "\n");
    }
}