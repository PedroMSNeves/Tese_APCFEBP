#include <stdio.h>
#include "../commons/syscom.h"

#include "rhsub.h"

void rhsub(double **A, double *X, double *B, int N, int M) {
    int iprint = 0;
    int i, j, j1, m1, ib;

    if (iprint == 1) {
        printf("rhsub: B,A at the entry\n");
        for (i = 1; i <= M; i++) {
            printf("%12.5e ", B[i-1]);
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
            B[j-1] = B[j-1] - B[i-1] * A[j-1][i-1] / A[i-1][i-1];
        }
    }

    if (iprint == 1) {
        printf("rhsub: B after forward reduction\n");
        for (i = 1; i <= M; i++) {
            printf("%12.5e ", B[i-1]);
        }
        printf("\n");
    }

    // Back substitution
    X[M - 1] = B[M - 1] / A[M - 1][M - 1];
    for (i = 1; i <= m1; i++) {
        ib = M - i;
        j1 = ib + 1;
        for (j = j1; j <= M; j++) {
            B[ib-1] = B[ib-1] - A[ib-1][j-1] * X[j-1];
        }
        X[ib-1] = B[ib-1] / A[ib-1][ib-1];
        if (iprint == 1) {
            printf("rhsub: ib,X(ib) = %d, %12.5e\n", ib, X[ib-1]);
        }
    }

    if (iprint == 1) {
        printf("rhsub: final B\n");
        for (i = 1; i <= M; i++) {
            printf("%12.5e ", B[i-1]);
        }
        printf("\n");
    }
}