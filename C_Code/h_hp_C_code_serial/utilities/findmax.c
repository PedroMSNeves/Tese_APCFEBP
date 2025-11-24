#include <stdio.h>
#include "../commons/syscom.h"

#include "findmax.h"

void findmax(const double* array, int n, double* valmax, int* loc){
    *valmax = -1.0e-30;
    *loc = 0;

    for (int i = 1; i <= n; i++) {
        if (array[i-1] > *valmax) {
            *valmax = array[i-1];
            *loc = i;
        }
    }

    if (*loc == 0) {
        printf("findmax: ERROR !!\n");
        printf("         N = %d\n", n);
        for (int k = 1; k <= n; k++) {
            printf("%12.5e ", array[k-1]);
            if ((k) % 10 == 0) printf("\n");
        }
        printf("\n");
    }
}