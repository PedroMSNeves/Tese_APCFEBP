#include <stdio.h>
#include "../commons/syscom.h"

#include "zrhsub.h"

// A(N,N),Zx(N),Zb(N)
// Inline function for backward Gauss substitution
void zrhsub(double **A, double *Zx, double *Zb, int N, int M) {
    int iprint = 0;
    int i, j, m1, j1, ib;

    if (iprint == 1) {
        printf("zrhsub: Zb, A at the entry\n");
        for (i = 1; i <= M; i++) {
            printf("%12.5e ", Zb[i-1]);
            for (j = 1; j <= M; j++) {
                printf("%12.5e ", A[i-1][j-1]);
            }
            printf("\n");
        }
    }

    m1 = M - 1;

    // Forward reduction of the right hand side
    for (i = 1; i <= m1; i++) {
        j1 = i + 1;
        for (j = j1; j <= M; j++) {
            Zb[j-1] = Zb[j-1] - Zb[i-1] * A[j-1][i-1] / A[i-1][i-1];
        }
    }

    if (iprint == 1) {
        printf("zrhsub: Zb after forward reduction\n");
        for (i = 1; i <= M; i++) {
            printf("%12.5e ", Zb[i-1]);
        }
        printf("\n");
    }

    // Back substitution
    Zx[M - 1] = Zb[M - 1] / A[M - 1][M - 1];
    for (i = 1; i <= m1; i++) {
        ib = M - i;
        j1 = ib + 1;
        for (j = j1; j <= M; j++) {
            Zb[ib-1] = Zb[ib-1] - A[ib-1][j-1] * Zx[j-1];
        }
        Zx[ib-1] = Zb[ib-1] / A[ib-1][ib-1];
        if (iprint == 1) {
            printf("zrhsub: ib, Zx[ib] = %d, %12.5e\n", ib, Zx[ib-1]);
        }
    }

    if (iprint == 1) {
        printf("zrhsub: final Zb\n");
        for (i = 1; i <= M; i++) {
            printf("%12.5e ", Zb[i-1]);
        }
        printf("\n");
    }
}