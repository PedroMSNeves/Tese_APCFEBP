#include <stdio.h>
#include <stdlib.h>

#include "../module/frsolmod.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "../frontsol/commons/surfsc1.h"
#include "../frontsol/commons/surfsc2.h"

#include "../datstrs/nelcon.h"
#include "../datstrs/findap.h"
#include "../laplace/elem.h"
#include "../utilities/pause.h"

#include "solin2.h"

void solin2(int Iel, double *Zalhs, double *Zarhs) {
    int iprint = 0;
    int mdle = 0;
    int norder, nrdof;
    int k1, k2, k;
    
    // Find the actual element number
    for (int i = 1; i <= Iel; i++) {
        nelcon(mdle, &mdle);
    }
    
    // Evaluate the element load vector and stiffness matrix
    elem(mdle, MAXDOF, ZALOC, ZBLOC);

    // Copy the matrices into the frontal solver area
    findap(mdle, &norder);
    nrdof = norder + 1;
    
    if (iprint == 1) {
        printf("solin2: mdle = %d\n", mdle);
        for (int i = 1; i <= nrdof; i++) {
            printf("%12.5e  ", ZBLOC[i-1]);
            for (int j = 1; j <= nrdof; j++) {
                printf("%12.5e  ", ZALOC[i-1][j-1]);
            }
            printf("\n");
        }
        pause();
    }
    
    // Symmetric stiffness matrix
    switch (ISYM) {
        case 1:
            for (k1 = 1; k1 <= nrdof; k1++) {
                Zarhs[k1-1] = ZBLOC[k1-1];
                for (k2 = k1; k2 <= nrdof; k2++) {
                    k = (k2 - 1) * k2 / 2 + k1;
                    Zalhs[k-1] = ZALOC[k1-1][k2-1];
                }
            }
            break;
        case 2:
            for (k1 = 1; k1 <= nrdof; k1++) {
                Zarhs[k1-1] = ZBLOC[k1-1];
                for (k2 = 1; k2 <= nrdof; k2++) {
                    k = (k1 - 1) * nrdof + k2;
                    Zalhs[k-1] = ZALOC[k1-1][k2-1];
                }
            }
            break;
        default:
            printf("solin2: WRONG OPTION !! ISYM = %d\n", ISYM);
            exit(1);
    }
}