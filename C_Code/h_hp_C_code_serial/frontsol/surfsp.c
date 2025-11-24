#include <stdio.h>
#include <math.h>
#include <time.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "zecond.h"
#include "desvec.h"

#include "surfsp.h"

void surfsp(int *In, int *Ia, int *Ms, int *Mu, int *Mr) {
    int iprint = 0;
    if (iprint == 1) {
        printf("surfsp: DEBUGGING...\n");
    }

    // Initialize the timers
    double t0, t1, dt;
    zecond(&t0);

    IERR = 0;
    NFN = 0;
    MLDEST = 0;

    // Determine the maximum number of destination vectors associated with any element
    for (int i = 1; i <= NUMELM; i++) {
        if (In[i-1] > MLDEST) MLDEST = In[i-1];
        NFN += In[i-1];
    }

    // Check if there is enough space in Ia to perform the prefront
    int maxia = 2 * (NFN + MLDEST);
    if (maxia > MA) {
        fprintf(NFSOUT, "ERROR IN SURFSP: NOT ENOUGH ROOM IN ARRAY IA\n");
        fprintf(NFSOUT, "     STORAGE REQUIRED %7d\n", maxia);
        fprintf(NFSOUT, "     STORAGE AVAILABLE %7d\n", MA);
        IERR = 1;
        return;
    }

    // Calculate the destination vectors
    if (iprint == 1) {
        printf("surfsp: NFN,MLDEST = %d,%d\n", NFN, MLDEST);
    }
    int ntot;
    desvec(In, Ia, &Ia[NFN], &Ia[2 * NFN], &ntot);

    // Set the minimum storage requirements
    *Mr = IASSEM * MDOF + MFW + 1;
    *Ms = NUMELM + MLDEST + 2 * MDOF + IASSEM * MDOF * (MDOF + 1) / 2
          + MFW * (MFW + 1) / 2 + MFW;
    *Mu = NUMELM + MLDEST + 2 * MDOF + IASSEM * MDOF * MDOF + MFW * MFW + MFW;

    // Pick up the final time
    zecond(&t1);
    dt = t1 - t0;

    // Print the prefront summary
    if (iprint == 1) {
        fprintf(NFSOUT, "COMPLETED PREFRONT\n");
        fprintf(NFSOUT, "     MAXIMUM FRONT WIDTH =  %5d\n", MFW);
        fprintf(NFSOUT, "     MAXIMUM ELEMENT DOF =  %5d\n", MDOF);
        fprintf(NFSOUT, "     MAXIMUM ELEMENT DESTINATION VECTORS =  %2d\n", MLDEST);

        if (ISYM == 1 || ISYM == 4) {
            fprintf(NFSOUT, "     SYMMETRIC PROBLEM MIN. STORAGE =  %6d + %4d*NRHS\n", *Ms, *Mr);
        }
        if (ISYM == 2 || ISYM == 3) {
            fprintf(NFSOUT, "     UNSYMMETRIC PROBLEM MIN. STORAGE =  %6d + %4d*NRHS\n", *Mu, *Mr);
        }

        fprintf(NFSOUT, "     TIME IN PREFRONT =   %6.3f\n", dt);
    }

    return;
}