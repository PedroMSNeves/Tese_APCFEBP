#include <stdio.h>
#include "../module/frsolmod.h"
#include "../commons/syscom.h"
#include "../utilities/pause.h"

#include "solin1.h"

void solin1(int Iel, int *Numdes, double *Zaldest) {
    int iprint = 0;
    int np;
    int iaux;
    double aux;

    *Numdes = NDESVE[0][Iel-1];
    np = NDESVE[1][Iel-1];

    for (int i = 1; i <= *Numdes; i++) {
        iaux = IDESVE[np + i-1-1];  // why is this needed??
        aux = (double) IDESVE[np + i-1-1];  // why is this needed??
        Zaldest[i-1] = (double) IDESVE[np + i-1-1];
    }

    if (iprint == 1) {
        printf("IN SOLIN1 DESTINATION VECTORS FOR Iel = %d\n", Iel);
        for (int i = 1; i <= *Numdes; i++) {
            printf("%8.1f  ", Zaldest[i-1]);
            if ((i + 1) % 6 == 0) printf("\n");
        }
        printf("\n");
        pause();
    }
}