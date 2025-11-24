#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "../module/data_structure1D.h"

#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../commons/crrr.h"

#include "element1D_error.h"
#include "element_ext.h"
#include "increase_order.h"

#include "../blas/tri.h"
#include "../blas/zrhsub.h"

#include "optimize.h"

double** alloc_matrix_op(int rows, int cols) {
    double **matrix = (double **)malloc(rows * sizeof(double *));
    for (int i = 1; i <= rows; i++) {
        matrix[i-1] = (double *)malloc(cols * sizeof(double));
    }
    return matrix;
}

void free_matrix_op(double **matrix, int rows) {
    for (int i = 1; i <= rows; i++) {
        free(matrix[i-1]);
    }
    free(matrix);
}

int i2(int j) {
    return j - (j - 1) / 2 * 2;
}

void optimize(int Idec, int Nref, int Norder, double Aloc[NPMAX+1][NPMAX+1][2], double Xnodhp[2][2], double Zusolhp[2][MAXEQNS][NPMAX+1], double *Error_old, double *Rate, double *Error, int Nord[2]) {
    double nord_old[2];
    double zbloc[NPMAX+1][2][MAXEQNS];
    double zusolh[2][MAXEQNS][NPMAX+1];
    double aglob[2*NPMAX+1][2*NPMAX+1], zbglob[2*NPMAX+1][MAXEQNS];
    double zbwork[2*NPMAX+1][MAXEQNS];
    double atemp[2*NPMAX+1][NPMAX+1];
    double zuglob[2*NPMAX+1][MAXEQNS], zuwork[2*NPMAX+1][MAXEQNS];
    int lcon[NPMAX+1][2];
    int nextract[2*NPMAX+1];
    double extend[2*NPMAX+1][NPMAX+1];
    double elerror[2], nord_best[2], zaux[MAXEQNS]; // elerror_min[2]
    int norderp, nrdofhp, nrdofp, nrdof;
    double rnorm, zs, s, error_best, rate_best, rate_current;
    int ivar, is, i, j, k, k1, k2, l1, l2, kmax, nrdof_added, nflag;
    int iprint = 0;

    // Initialize
    double** awork = alloc_matrix_op(2*NPMAX+1, 2*NPMAX+1);
    // Fine mesh order
    norderp = Norder + 1;

    // Subtract the linear interpolant from the projected function
    // and initiate the projection with the linear interpolant
    for (j = 1; j <= 2; j++) {
        for (ivar = 1; ivar <= MAXEQNS; ivar++) {
            for (i = 1; i <= NPMAX + 1; i++) { 
                zusolh[j-1][ivar-1][i-1] = Zusolhp[j-1][ivar-1][i-1];
            }
        }
    }

    for (ivar = 1; ivar <= NREQNS; ivar++) {
        zs = (Zusolhp[0][ivar-1][0] + Zusolhp[1][ivar-1][1]) / 2.0;
        zusolh[0][ivar-1][0] = zusolh[0][ivar-1][0] - Zusolhp[0][ivar-1][0];
        zusolh[0][ivar-1][1] = zusolh[0][ivar-1][1] - zs;
        zusolh[1][ivar-1][0] = zusolh[1][ivar-1][0] - zs;
        zusolh[1][ivar-1][1] = zusolh[1][ivar-1][1] - Zusolhp[1][ivar-1][1];
    }

    for (is = 1; is <= 2; is++) {
        element1D_error(norderp, Xnodhp[is-1], zusolh[is-1], &elerror[is-1]);
    }

    rnorm = elerror[0] + elerror[1];

    // Special case of a linear function
    if (rnorm < 1.0e-30) {
        switch (Idec) {
            case 0:
                *Error = 0.0;
                break;
            case 1:
                Nord[0] = 1;
                Nord[1] = 1;
                *Error = 0.0;
                break;
            case 2:
                Nord[0] = 1;
                Nord[1] = 1;
                break;
        }
        free_matrix_op(awork, 2*NPMAX+1);
        return;
    }
    
    // Step 1: Compute the element load vector
    for (is = 1; is <= 2; is++) {
        for (ivar = 1; ivar <= NREQNS; ivar++) {
            for (k1 = 1; k1 <= norderp + 1; k1++) {
                zs = ZERO;
                for (k2 = 1; k2 <= norderp + 1; k2++) {
                    zs += Aloc[k1-1][k2-1][is-1] * Zusolhp[is-1][ivar-1][k2-1];
                }
                zbloc[k1-1][is-1][ivar-1] = zs;
            }
        }
    }

    // Determine connectivities for the sons
    lcon[0][0] = 1;
    lcon[1][0] = 2 * norderp + 1;
    for (i = 1; i <= norderp-1; i++) {
        lcon[i+1][0] = 2 + i;
    }
    lcon[0][1] = 2 * norderp + 1;
    lcon[1][1] = 2;
    for (i = 1; i <= norderp-1; i++) {
        lcon[i+1][1] = 2 + norderp - 1 + i;
    }
    nrdofhp = 2 * norderp + 1;
    nrdofp = norderp + 1;

    // Initiate global matrices
    for (int i = 1; i <= nrdofhp; i++) {
        for (int j = 1; j <= nrdofhp; j++) {
            awork[i-1][j-1] = 0.0;
        }
        for (int j = 1; j <= NREQNS; j++) {
            zbwork[i-1][j-1] = ZERO;
        }
    }

    // Loop through the element sons
    for (is = 1; is <= 2; is++) {
        // Assemble global matrices
        for (k1 = 1; k1 <= norderp + 1; k1++) {
            l1 = lcon[k1-1][is-1];
            for (ivar = 1; ivar <= NREQNS; ivar++) {
                zbwork[l1-1][ivar-1] += zbloc[k1-1][is-1][ivar-1];
            }
            for (k2 = 1; k2 <= norderp + 1; k2++) {
                l2 = lcon[k2-1][is-1];
                awork[l1-1][l2-1] += Aloc[k1-1][k2-1][is-1];
            }
        }
    }
    #ifdef DEBUG
    if (iprint >= 1) {
        printf("optimize: ASSEMBLED FINE GRID MATRICES\n");
        for (i = 1; i <= nrdofhp; i++) {
            for (ivar = 1; ivar <= NREQNS; ivar++) {
                printf("%d %f\n", i, zbwork[i-1][ivar-1]);
            }
            for (j = 1; j <= nrdofhp; j++) {
                printf("%f ", awork[i-1][j-1]);
            }
            printf("\n");
        }
    }
    #endif
    // Select case for refinement
    if (Nref == 0) {
        // Unrefined element
        element_ext(norderp, extend);
        #ifdef DEBUG
        if (iprint >= 1) {
            printf("optimize: extend = \n");
            for (i = 1; i <= 2 * norderp + 1; i++) {
                for (j = 1; j <= norderp + 1; j++) {
                    printf("%f ", extend[i-1][j-1]);
                }
                printf("\n");
            }
        }
        #endif

        // Use constrained approximation to assemble global matrices
        for (i = 1; i <= nrdofhp; i++) {
            for (j = 1; j <= nrdofp; j++) {
                s = 0;
                for (k = 1; k <= nrdofhp; k++) {
                    s += extend[k-1][j-1] * awork[i-1][k-1];
                }
                atemp[i-1][j-1] = s;
            }
        }

        // Tricky part: Global matrix assembly
        for (i = 1; i <= nrdofp; i++) {
            if (i <= 2) {
                kmax = 2;
            } else {
                kmax = nrdofhp;
            }
            for (ivar = 1; ivar <= NREQNS; ivar++) {
                zaux[ivar-1] = ZERO;
            }
            for (k = 1; k <= kmax; k++) {
                for (ivar = 1; ivar <= NREQNS; ivar++) {
                    zaux[ivar-1] += extend[k-1][i-1] * zbwork[k-1][ivar-1];
                }
            }
            for (ivar = 1; ivar <= NREQNS; ivar++) {
                zbglob[i-1][ivar-1] = zaux[ivar-1];
            }
            for (j = 1; j <= nrdofp; j++) {
                s = 0;
                for (k = 1; k <= kmax; k++) {
                    s += extend[k-1][i-1] * atemp[k-1][j-1];
                }
                aglob[i-1][j-1] = s;
            }
        }
    } else if (Nref == 1) {
        // Refined element
        for (i = 1; i <= 2*NPMAX+1; i++) {
            for (ivar = 1; ivar <= MAXEQNS; ivar++) {
                zbglob[i-1][ivar-1] = zbwork[i-1][ivar-1];
            }
            for (j = 1; j <= 2*NPMAX+1; j++) {
                aglob[i-1][j-1] = awork[i-1][j-1];
            }
        }
    }
    #ifdef DEBUG
    if (iprint >= 1) {
        if (Nref == 0) {
            printf("optimize: zbglob AND aglob for nord = %d\n", norderp);
            nrdof = norderp + 1;
        } else if (Nref == 1) {
            printf("optimize: zbglob AND aglob for nord = %d, %d\n", norderp, norderp);
            nrdof = 2 * norderp + 1;
        }
        for (i = 1; i <= nrdof; i++) {
            for (ivar = 1; ivar <= NREQNS; ivar++) {
                printf("%d %f\n", i, zbglob[i-1][ivar-1]);
            }
            for (j = 1; j <= nrdof; j++) {
                printf("%f ", aglob[i-1][j-1]);
            }
            printf("\n");
        }
    }
    #endif
    // Step 1: Initialize iterations 
    switch (Idec) {
        case 0: 
            break;
        case 1:
            Nord[0] = Norder;
            Nord[1] = 1;
            error_best = 1.e30;
            break;
        case 2:
            break;
    }

    // Iteration process
    for (int iter = 1; iter <= 1000; iter++) {

        // Determine extraction vector
        switch (Nref) {
            case 0:
                nrdof = Nord[0] + 1;
                for (int k = 1; k <= nrdof; k++) {
                    nextract[k - 1] = k;
                }
                break;
            case 1:
                nrdof = Nord[0] + Nord[1] + 1;
                nextract[0] = 1;
                nextract[1] = 2;
                int k = 2;
                for (int j = 1; j <= Nord[0] - 1; j++) {
                    k++;
                    nextract[k-1] = 2 + j;
                }
                for (int j = 1; j <= Nord[1] - 1; j++) {
                    k++;
                    nextract[k-1] = 2+norderp-1+j;
                }
                k++;
                nextract[k-1] = 2 * norderp + 1;
                nrdof = k;
                break;
        }
        #ifdef DEBUG
        if (iprint >= 1) {
            printf("nextract = ");
            for (int k = 1; k <= nrdof; k++) {
                printf("%d ", nextract[k-1]);
            }
            printf("\n");
        }
        #endif
        // Extract global matrices
        for (int k1 = 1; k1 <= nrdof; k1++) {
            int l1 = nextract[k1-1];
            for (int ivar = 1; ivar <= NREQNS; ivar++) {
                zbwork[k1-1][ivar-1] = zbglob[l1-1][ivar-1];
            }
            for (int k2 = 1; k2 <= nrdof; k2++) {
                int l2 = nextract[k2-1];
                awork[k1-1][k2-1] = aglob[l1-1][l2-1];
            }
        }
        #ifdef DEBUG
        if (iprint >= 1) {
            if (Nref == 0) {
                printf("optimize: zbwork AND awork for nord = %d\n",  Nord[0]);
            } else if (Nref == 1) {
                printf("optimize: zbwork AND awork for nord = %d %d\n",  Nord[0],  Nord[1]);
            }
            for (int i = 1; i <= nrdof; i++) {
                printf("i=%d ", i);
                for (int ivar = 1; ivar <= NREQNS; ivar++) {
                    printf("(%.5e) ", zbwork[i-1][ivar-1]);
                }
                printf("\n");
                for (int j = 1; j <= nrdof; j++) {
                    printf("%.5e ", awork[i-1][j-1]);
                }
                printf("\n");
            }
        }
        #endif
        // Solve the projection problem
        tri(awork, 2 * NPMAX + 1, nrdof);
        for (int ivar = 1; ivar <= NREQNS; ivar++) {
            double subarray[2*NPMAX+1];
            double subarray2[2*NPMAX+1];
            for (int k = 1; k <= 2*NPMAX+1; k++) {
                subarray[k-1] = zuglob[k-1][ivar-1];
                subarray2[k-1] = zbwork[k-1][ivar-1];
            }
            zrhsub(awork, subarray, subarray2, 2 * NPMAX + 1, nrdof);
            for (int k = 1; k <= 2*NPMAX+1; k++) {
                zuglob[k-1][ivar-1] = subarray[k-1];
            }
        }
        for (int k = 1; k <= 2*NPMAX+1; k++) {
            for (int ivar = 1; ivar <= MAXEQNS; ivar++) {
                zuwork[k-1][ivar-1] = ZERO;
            }
        }
        // Use extraction vector to save the solution
        for (int k = 1; k <= nrdof; k++) {
            int l = nextract[k-1];
            for (int ivar = 1; ivar <= NREQNS; ivar++) {
                zuwork[l-1][ivar-1] = zuglob[k-1][ivar-1];
            }
        }
        #ifdef DEBUG
        if (iprint >= 1) {
            printf("optimize: zuwork = \n");
            for (int ivar = 1; ivar <= NREQNS; ivar++) {
                if (Nref == 0) {
                    for (int k = 1; k <= nrdofp; k++) {
                        printf("%.5e ", zuwork[k-1][ivar-1]);
                    }
                } else {
                    for (int k = 1; k <= nrdofhp; k++) {
                        printf("%.5e ", zuwork[k-1][ivar-1]);
                    }
                }
                printf("\n");
            }
        }
        #endif
        switch (Nref) {
            case 0:
                for (int ivar = 1; ivar <= NREQNS; ivar++) {
                    for (int k = 1; k <= nrdofhp; k++) {
                        double zs = ZERO;
                        for (int kp = 1; kp <= nrdofp; kp++) {
                            zs += extend[k-1][kp-1] * zuwork[kp-1][ivar-1];
                        }
                        zuglob[k-1][ivar-1] = zs;
                    }
                }
                break;
            case 1:
                // Direct assignment for refined element
                for (int k = 1; k <= 2*NPMAX+1; k++) {
                    for (int ivar = 1; ivar <= MAXEQNS; ivar++) {
                        zuglob[k-1][ivar-1] = zuwork[k-1][ivar-1];
                    }
                }
                break;
        }
        #ifdef DEBUG
        if (iprint >= 1) {
            printf("optimize: zuglob = \n");
            for (int ivar = 1; ivar <= NREQNS; ivar++) {
                for (int k = 1; k <= nrdofhp; k++) {
                    printf("%.5e ", zuglob[k-1][ivar-1]);
                }
                printf("\n");
            }
        }
        #endif
        for (int k = 1; k <= 2; k++) {
            for (int i = 1; i <= MAXEQNS; i++) {
                for (int j = 1; j <=  NPMAX + 1; j++) {
                    zusolh[k-1][i-1][j-1] = 0.0;
                }
            }
        }
        // Transform DOF to element fashion
        for (int is = 1; is <= 2; is++) {
            for (int k = 1; k <= norderp+1; k++) {
                int l = lcon[k-1][is-1];
                for (int ivar = 1; ivar <= NREQNS; ivar++) {
                    zusolh[is-1][ivar-1][k-1] += zuglob[l-1][ivar-1];
                }
            }
            #ifdef DEBUG
            if (iprint >= 1) {
                printf("optimize: SOLUTION FOR is = %d\n", is);
                for (int ivar = 1; ivar <= NREQNS; ivar++) {
                    for (int k = 1; k <= norderp+1; k++) {
                        printf("(%.5e) ", zusolh[is-1][ivar-1][k-1]);
                    }
                    printf("\n");
                }
            }
            #endif
        }

        // Calculate the error of the projection
        for (int is = 1; is <= 2; is++) {
            for (int ivar = 1; ivar <= MAXEQNS; ivar++) {
                for (int k = 1; k <= NPMAX+1; k++) {
                    zusolh[is-1][ivar-1][k-1] = Zusolhp[is-1][ivar-1][k-1] - zusolh[is-1][ivar-1][k-1];
                }
            }
        }
        for (int is = 1; is <= 2; is++) {
            element1D_error(norderp, Xnodhp[is-1], zusolh[is-1], &elerror[is-1]); 
        }
        *Error = elerror[0] + elerror[1];
        #ifdef DEBUG
        if (iprint >= 2) {
            printf("optimize: Nref,Nord,Error = %d, %d %d, %.5e\n", Nref, Nord[0], Nord[1], *Error);
        }
        #endif
        // Update based on case
        switch (Idec) {
            case 0:
                free_matrix_op(awork, 2*NPMAX+1);
                return;
            case 1:
                if (iter <= Norder) {
                    if (*Error < error_best) {
                        nord_best[0] = Nord[0];
                        nord_best[1] = Nord[1];
                        error_best = *Error;
                    }
                    rate_best = *Error_old - error_best;
                } else {
                    nrdof_added = Nord[0] + Nord[1] - Norder;
                    rate_current = (*Error_old - *Error) / nrdof_added;
                    rate_best = fmax(rate_current, rate_best);
                }

                if (iter < Norder) {
                    Nord[0]--;
                    Nord[1]++;
                } else {
                    increase_order(Nord, norderp, elerror, &nflag);
                    if (nflag == 1) {
                        Nord[0] = nord_best[0];
                        Nord[1] = nord_best[1];
                        *Error = error_best;
                        *Rate = rate_best;
                        free_matrix_op(awork, 2*NPMAX+1);
                        return;
                    }
                }
                break;
            case 2:
                if (*Error <= *Error_old * 1.00000001) {
                    nord_old[0] = Nord[0];
                    nord_old[1] = Nord[1];
                    nrdof_added = Nord[0] + Nord[1] - Norder;
                    rate_current = (*Error_old - *Error) / nrdof_added;
                    if (rate_current >= *Rate) {
                        nord_old[0] = Nord[0];
                        nord_old[1] = Nord[1];
                    } else {
                        Nord[0] = nord_old[0];
                        Nord[1] = nord_old[1];
                        free_matrix_op(awork, 2*NPMAX+1);
                        return;
                    }
                }
                increase_order(Nord, norderp, elerror, &nflag);
                if (nflag == 1) {
                    free_matrix_op(awork, 2*NPMAX+1);
                    return;
                } 
                break;
        }
    }
    free_matrix_op(awork, 2*NPMAX+1);
}