#include <stdio.h>
#include <stdlib.h>
#include "../commons/syscom.h"
#include "../module/data_structure1D.h"

#include "deallocds.h"

int is_associated(void *ptr) {
    return ptr != NULL;
}

// Inline function to deallocate memory
void deallocds() {
    // Deallocate elements array
    if (ELEMS != NULL) {
        free(ELEMS);
        ELEMS = NULL;
    } else {
        printf("deallocds: MEMORY NOT DEALLOCATED !!\n");
        exit(1);
    }

    // Deallocate the vertex nodes array
    if (NVERS != NULL) {
        free(NVERS);
        NVERS = NULL;
    } else {
        printf("deallocds: MEMORY NOT DEALLOCATED !!\n");
        exit(1);
    }

    // Deallocate the pointers in the ho nodes array
    if (NODES != NULL) {
        for (int nod = 1; nod <= MAXNODS; nod++) {
            if (is_associated(NODES[nod-1].zdofs)) {
                for (int k = 1; k <= MAXEQNS; k++) {
                    if (is_associated(NODES[nod-1].zdofs[k-1])) {
                        free(NODES[nod-1].zdofs[k-1]);
                        NODES[nod-1].zdofs[k-1] = NULL;
                    }
                }
                free(NODES[nod-1].zdofs);
                NODES[nod-1].zdofs = NULL;
            }
        }

        // Deallocate the array itself
        free(NODES);
        NODES = NULL;
    } else {
        printf("deallocds: MEMORY NOT DEALLOCATED !!\n");
        exit(1);
    }
}