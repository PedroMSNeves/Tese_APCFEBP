#include <stdio.h>

#include "../module/frsolmod.h"
#include "../commons/syscom.h"

#include "preout.h"

void preout(int Iel, int *N, int *Ia, int *Ib) {
    int iaux;
    int np;

    iaux = IDESVE[0]; // why is this needed??

    NDESVE[0][Iel-1] = *N;
    NDESVE[1][Iel-1] = NPDESV;

    for (int i = 1; i <= *N; i++) {
        np = NPDESV; // why is this needed??
        IDESVE[NPDESV-1] = Ib[i-1];
        NPDESV = NPDESV + 1;
    }

    iaux = IDESVE[0]; // why is this needed??
}