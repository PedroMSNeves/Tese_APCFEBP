#include <stdio.h>

#include "../commons/syscom.h"
#include "commons/surfsc1.h"

#include "complt.h"

#include "surfss.h"

void surfss(double *Awrk) {
    // Debug print
    if (IPFSS1 == 1) {
        fprintf(NFSOUT,"SURFSS:  ISYM,NUMELM,IRESOL,NRHS,MA,IWRT,IASSEM,NICMUL\n");
        fprintf(NFSOUT,"%8d%8d%8d%8d%8d%8d%8d%8d\n", ISYM, NUMELM, IRESOL, NRHS, MA, IWRT, IASSEM, NICMUL);
    }

    // Print IRESOL value
    //printf("surfss: IRESOL = %d\n", IRESOL);

    // For no resolution, solve the system of equations
    if (IRESOL == 0) {
        complt(Awrk);
    }

    // With resolution, solve the system of equations
    //if (IRESOL == 1) {
    //    resol(Awrk);
    //}
}