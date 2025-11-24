#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../module/interpolation.h"

#include "../commons/cint.h"
#include "../commons/syscom.h"

#include "../elem_util/shape1.h"
#include "../utilities/pause.h"

#include "precompute.h"

void precompute() {
    double vshap1[NPMAX+1], dvshap1[NPMAX+1];
    double xnodi[2] = {0.0, 1.0};
    int mtesti[3][2] = {{0, 1}, {1, 0}, {1, 1}};
    int jtest, nrdofl, nint;
    int iprint = 0;

    // Initiate the stiffness matrices
    for (int i = 1; i <= MDOFI; i++) {
        for (int j = 1; j <= MDOFI; j++) {
            for (int k = 1; k <= 2; k++) {
                AINTI[i-1][j-1][k-1] = 0.0;
            }
        }
    }

    // Loop through sons
    for (int is = 1; is <= 2; is++) {
        int na = 0;

        // Loop through element nodes
        for (int inod = 1; inod <= 3; inod++) {
            // The number of testing functions is
            switch (inod) {
                case 1:
                case 2:
                    jtest = 1;
                    break;
                case 3:
                    jtest = NPMAX - 1;
                    break;
            }
            double xi1;
            // Select the testing action
            switch (mtesti[inod-1][is-1]) {
                // Interpolating at a vertex node
                case 0:
                    xi1 = xnodi[inod-1];
                    shape1(xi1, NPMAX, vshap1, dvshap1);
                    nrdofl = NPMAX + 1;
                    for (int j = 1; j <= jtest; j++) {
                        for (int k2 = 1; k2 <= nrdofl; k2++) {
                            AINTI[na + j-1][k2-1][is-1] = vshap1[na + j-1] * vshap1[k2-1];
                        }
                    }
                    break;

                // Projecting over the element
                case 1:
                    nint = NPMAX;
                    for (int l = 1; l <= nint; l++) {
                        xi1 = XIGAUS1[l-1][nint-1];
                        double wa1 = WAGAUS1[l-1][nint-1];
                        shape1(xi1, NPMAX, vshap1, dvshap1);
                        nrdofl = NPMAX + 1;
                        for (int j = 1; j <= jtest; j++) {
                            for (int k2 = 1; k2 <= nrdofl; k2++) {
                                AINTI[na + j-1][k2-1][is-1] += dvshap1[na + j-1] * dvshap1[k2-1] * wa1;
                            }
                        }
                    }
                    break;
            }
            na += jtest;
        }
    }

    // Clean up machine zeros
    for (int is = 1; is <= 2; is++) {
        for (int k1 = 1; k1 <= nrdofl; k1++) {
            for (int k2 = 1; k2 <= nrdofl; k2++) {
                if (fabs(AINTI[k1-1][k2-1][is-1]) <= 1.0e-14) {
                    AINTI[k1-1][k2-1][is-1] = 0.0;
                }
            }
        }
    }

    if (iprint == 1) {
        for (int is = 1; is <= 2; is++) {
            printf("precompute: AINTI for is = %d\n", is);
            for (int k1 = 1; k1 <= nrdofl; k1++) {
                printf("%3d ", k1);
                for (int k2 = 1; k2 <= nrdofl; k2++) {
                    printf("%12.5e ", AINTI[k1-1][k2-1][is-1]);
                }
                printf("\n");
            }
            pause();
        }
    }
}