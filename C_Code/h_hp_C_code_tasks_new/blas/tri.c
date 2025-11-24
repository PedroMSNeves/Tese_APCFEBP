#include <stdio.h>
#include <math.h>
#include "../commons/syscom.h"
#include "../utilities/pause.h"

#include "tri.h"

void tri(double **A, int N, int M) {
    int iprint = 0;
    int i, j, k, m1, j1;
    double fac;

    if (iprint == 1) {
        printf("tri: a = \n");
        for (int i1 = 1; i1 <= M; i1++) {
            for (int i2 = 1; i2 <= M; i2++) {
                printf("%6.2f ", A[i1-1][i2-1]);
            }
            printf("\n");
        }
        pause();
    }

    m1 = M - 1;

    for (i = 1; i <= m1; i++) {
        if (iprint == 1) {
            printf("tri: i, pivot = %d, %f\n", i, A[i-1][i-1]);
        }
        if (fabs(A[i-1][i-1]) < TINY) {
            printf("reduction failed due to small pivot\n");
            printf("equation no. %5d pivot %10.3e\n", i, A[i-1][i-1]);
            return;
        }
        j1 = i + 1;
        for (j = j1; j <= M; j++) {
            if (A[j-1][i-1] == 0.0) continue;
            fac = A[j-1][i-1] / A[i-1][i-1];
            for (k = j1; k <= M; k++) {
                A[j-1][k-1] -= A[i-1][k-1] * fac;
            }
        }
    }
}