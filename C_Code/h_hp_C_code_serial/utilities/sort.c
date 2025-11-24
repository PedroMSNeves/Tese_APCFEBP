#include <stdio.h>

#include "sort.h"

void sort(double* array, int na, int* index) {
    int i, j, l, ir, ind;
    double q;

    // Initialize index array
    for (i = 1; i <= na; i++) {
        index[i-1] = i;
    }
    if (na <= 1) return;

    // Start sorting (heapsort algorithm)
    l = na / 2 +1;
    ir = na;

    while (1) {
        if (l > 1) {
            l--;
            ind = index[l-1];
            q = array[ind-1];
        } else {
            ind = index[ir-1];
            q = array[ind-1];
            index[ir-1] = index[0];
            ir--;
            if (ir == 1) {
                index[0] = ind;
                return;
            }
        }
        i = l;
        j = 2 * l;
        while (1) {
            if (j > ir) break;
            if (j < ir && array[index[j-1]-1] < array[index[j]-1]) j++;
            if (q < array[index[j-1]-1]) {
                index[i-1] = index[j-1];
                i = j;
                j = j + j;
            } else {
                j=ir+1;
            }
        }
        index[i-1] = ind;
    }
}