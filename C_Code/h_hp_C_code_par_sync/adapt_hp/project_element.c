#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../module/interpolation.h"
#include "../module/data_structure1D.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cint.h"

#include "optimize.h"

#include "../utilities/pause.h"

#include "project_element.h"

void project_element(int Idec, int Norder, double Xnodhp[2][2], double Zusolhp[2][MAXEQNS][NPMAX + 1], int *Nref, int Nord[2], double *Rate, double *Error_old) {
    double aloc[NPMAX + 1][NPMAX + 1][2];
    int nord_loc[2];
    int Norderhp = Norder + 1;
    int nrdof = Norderhp + 1;
    double h = 0.5;
    int iprint = 0;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("project_element: ******************************\n");
        for (int ivar = 1; ivar <= NREQNS; ivar++) {
            printf("project_element: ivar = %d\n", ivar);
            for (int is = 1; is <= 2; is++) {
                printf("project_element: Zusolhp FOR is = %d\n", is);
                for (int j = 1; j <= Norder + 2; j++) {
                    printf("%12.5e  ", Zusolhp[is - 1][ivar - 1][j - 1]);
                }
                printf("\n");
            }
        }
        // call pause equivalent in C
        pause();
    }
    #endif

    for (int i = 1; i <= nrdof; i++) {
        for (int j = 1; j <= nrdof; j++) {
            for (int is = 1; is <= 2; is++) {
                aloc[i-1][j-1][is - 1] = AINTI[i-1][j-1][is - 1] / h;
            }
        }
    }

    switch (Idec) {
        case 1:
            nord_loc[0] = Norder;
            nord_loc[1] = Norder;
            optimize(0, 0, Norder, aloc, Xnodhp, Zusolhp, NULL, NULL, Error_old, nord_loc);

            nord_loc[0] = Norder + 1;
            nord_loc[1] = Norder + 1;
            double error_p;
            optimize(0, 0, Norder, aloc, Xnodhp, Zusolhp, NULL, NULL, &error_p, nord_loc);
            double error_h, rate_h;
            optimize(1, 1, Norder, aloc, Xnodhp, Zusolhp, Error_old, &rate_h, &error_h, nord_loc);

            double rate_p = *Error_old - error_p;
            Nord[0] = nord_loc[0];
            Nord[1] = nord_loc[1];
            if (error_h < error_p) {
                *Nref = 1;
                *Rate = rate_h;
            } else {
                *Nref = 0;
                *Rate = fmax(rate_h, rate_p);
            }
            #ifdef DEBUG
            if (iprint >= 2) {
                printf("project_element: Error_old, error_p, error_h, Rate = %12.5e %12.5e %12.5e %12.5e\n", *Error_old, error_p, error_h, *Rate);
                printf("project_element: Nord = %d %d\n", Nord[0], Nord[1]);
                pause();
            }
            #endif
            break;

        case 2:
            if (*Nref != 1) {
                printf("project_element: INCONSISTENT DATA Nref = %d\n", *Nref);
                exit(1);
            }

            nord_loc[0] = Nord[0];
            nord_loc[1] = Nord[1];
            double err;
            optimize(2, 1, Norder, aloc, Xnodhp, Zusolhp, Error_old, Rate, &err, nord_loc);
            Nord[0] = nord_loc[0];
            Nord[1] = nord_loc[1];
            #ifdef DEBUG
            if (iprint >= 2) {
                printf("project_element: Nord = %d %d\n", Nord[0], Nord[1]);
            }
            #endif
            break;
    }
}
