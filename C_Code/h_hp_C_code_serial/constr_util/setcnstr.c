#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../commons/crrr.h"

#include "../elem_util/shape1.h"
#include "../blas/blas.h"

#include "../utilities/pause.h"

#include "setcnstr.h"

double** alloc_matrix(int rows, int cols) {
    double **matrix = (double **)malloc(rows * sizeof(double *));
    for (int i = 1; i <= rows; i++) {
        matrix[i-1] = (double *)malloc(cols * sizeof(double));
    }
    return matrix;
}
void free_matrix(double **matrix, int rows) {
    for (int i = 1; i <= rows; i++) {
        free(matrix[i-1]);
    }
    free(matrix);
}

void setcnstr() {
    //double vshapsma[NPMAX+2][NPMAX+1] = {0};
    double vshapbig[NPMAX+1][NPMAX+1];
    double dvshap[NPMAX+1];
    int ip[NPMAX+1];
    double r[NPMAX+1][NPMAX+1];
    double** vshapsma;

    if (NPMAX != MAXP) {
        printf("setcnstr: INCONSISTENT NPMAX,MAXP = %d %d\n", NPMAX, MAXP);
        exit(1);
    }
    vshapsma = alloc_matrix(NPMAX+1, NPMAX+2);
    for (int i = 1; i <= NPMAX+1; i++) {
        for (int j = 1; j <= NPMAX+2; j++) {
            vshapsma[i-1][j-1] = 0.0;
        }
    }
    for (int i = 1; i <= NPMAX+1; i++) {
        ip[i-1] = 0;
        dvshap[i-1] = 0.0;
        for (int j = 1; j <= NPMAX+1; j++) {
            r[i-1][j-1] = 0.0;
            vshapbig[i-1][j-1] = 0.0;
        }
    }
    // Clear RRR
    for (int i = 1; i <= 3; i++) {
        for (int j = 1; j <= MAXP - 1; j++) {
            for (int k = 1; k <= 3; k++) {
                for (int l = 1; l <= MAXP - 1; l++) {
                    RRR[i-1][j-1][k-1][l-1] = 0.0;
                }
            }
        }
    }

    int norder = MAXP;
    int icl = 0;

    // Small element 1 - small nodes 1 and 2
    for (int i = 1; i <= norder + 1; i++) {
        icl++;
        double xibig = (i - 1) * 0.5 / norder;
        double xisma = (i - 1) * 1.0 / norder;
        double subarray[NPMAX+1];
        double subarray2[NPMAX+1];
        shape1(xisma, norder, subarray, dvshap);
        shape1(xibig, norder, subarray2, dvshap);
        for (int j = 1; j <= NPMAX+1; j++) {
            vshapsma[j-1][icl - 1] = subarray[j-1];
            vshapbig[j-1][icl - 1] = subarray2[j-1];
        }
    }

    // Transpose vshapsma and vshapbig
    for (int i = 1; i <= norder + 1; i++) {
        for (int j = 1; j <= i; j++) {
            //double aux = vshapsma[i - 1][j - 1]; 
            //vshapsma[i - 1][j - 1] = vshapsma[j - 1][i - 1];
            //vshapsma[j - 1][i - 1] = aux;

            // nao inverto para puder usar o blas normalmente
            // fortran usa coluna/linha, c usa linha/coluna
            // tambem inverti o tamanho da matriz

            double aux = vshapbig[i - 1][j - 1];
            vshapbig[i - 1][j - 1] = vshapbig[j - 1][i - 1];
            vshapbig[j - 1][i - 1] = aux;
        }
    }

    // Solve the collocation system
    int n = norder + 1;
    int iflag = 0;
    decomp(n, NPMAX + 2, vshapsma, ip, &iflag);
    if (iflag != 0) {
        printf("setcnstr: TROUBLE WITH INVERTING THE COLLOCATION MATRIX, iflag = %d\n", iflag);
        pause();
    }

    for (int i = 1; i <= n; i++) {
        double subarray[NPMAX+1];
        double subarray2[NPMAX+1];
        for (int j = 1; j <= n; j++) {
            subarray[j-1] = vshapbig[j-1][i - 1];
            subarray2[j-1] = r[j-1][i - 1];
        }
        gauss2(n, NPMAX + 2, vshapsma, ip, subarray, subarray2);
        for (int j = 1; j <= n; j++) {
            vshapbig[j-1][i - 1] = subarray[j-1];
            r[j-1][i - 1] = subarray2[j-1];
        }
    }

    // Degrees of freedom of small node 1
    RRR[0][0][0][0] = r[1][0];
    RRR[1][0][0][0] = r[1][1];
    int nrb = 2;
    for (int j = 1; j <= norder - 1; j++) {
        RRR[2][j - 1][0][0] = r[1][nrb + j - 1];
    }

    // Degrees of freedom of small node 2
    int nrs = 2;
    for (int i = 1; i <= norder - 1; i++) {
        nrb = 2;
        for (int j = 1; j <= norder - 1; j++) {
            RRR[2][j - 1][1][i - 1] = r[nrs + i - 1][nrb + j - 1];
        }
    }

    // Small element 2 - small nodes 1 and 3
    icl = 0;
    for (int i = 1; i <= norder + 1; i++) {
        icl++;
        double xibig = (i - 1) * 0.5 / norder + 0.5;
        double xisma = (i - 1) * 1.0 / norder;
        double subarray[NPMAX+1];
        double subarray2[NPMAX+1];
        shape1(xisma, norder, subarray, dvshap);
        shape1(xibig, norder, subarray2, dvshap);
        for (int j = 1; j <= NPMAX+1; j++) {
            vshapsma[j-1][icl - 1] = subarray[j-1];
            vshapbig[j-1][icl - 1] = subarray2[j-1];
        }
    }

    // Transpose vshapsma and vshapbig
    for (int i = 1; i <= norder + 1; i++) {
        for (int j = 1; j <= i; j++) {
            //double aux = vshapsma[i - 1][j - 1];
            //vshapsma[i - 1][j - 1] = vshapsma[j - 1][i - 1];
            //vshapsma[j - 1][i - 1] = aux;

            double aux = vshapbig[i - 1][j - 1];
            vshapbig[i - 1][j - 1] = vshapbig[j - 1][i - 1];
            vshapbig[j - 1][i - 1] = aux;
        }
    }
    n = norder+1;
    // Solve the collocation system
    decomp(n, NPMAX + 2, vshapsma, ip, &iflag);
    if (iflag != 0) {
        printf("setcnstr: TROUBLE WITH INVERTING THE COLLOCATION MATRIX, iflag = %d\n", iflag);
        pause();
    }

    for (int i = 1; i <= n; i++) {
        double subarray[NPMAX+1];
        double subarray2[NPMAX+1];
        for (int j = 1; j <= n; j++) {
            subarray[j-1] = vshapbig[j-1][i - 1];
            subarray2[j-1] = r[j-1][i - 1];
        }
        gauss2(n, NPMAX + 2, vshapsma, ip, subarray, subarray2);
        for (int j = 1; j <= n; j++) {
            vshapbig[j-1][i - 1] = subarray[j-1];
            r[j-1][i - 1] = subarray2[j-1];
        }
    }

    // Degrees of freedom of small node 3
    nrs = 2;
    for (int i = 1; i <= norder - 1; i++) {
        nrb = 2;
        for (int j = 1; j <= norder - 1; j++) {
            RRR[2][j - 1][2][i - 1] = r[nrs + i - 1][nrb + j - 1];
        }
    }
    free_matrix(vshapsma, NPMAX+1);
}