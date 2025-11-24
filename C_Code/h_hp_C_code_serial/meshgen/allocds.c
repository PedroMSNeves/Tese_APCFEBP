#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../module/data_structure1D.h"
#include "deallocds.h"

#include "allocds.h"

void allocds() {

    // Check if the data structure arrays have been allocated
    if (ELEMS != NULL) {
        deallocds();
    }

    // Allocate memory for the initial mesh elements array
    ELEMS = (element *)malloc(NRELIS * sizeof(element));
    if (ELEMS == NULL) {
        printf("meshgen: ELEMS NOT allocated\n");
        exit(1);
    }

    // Initialize
    for (int i = 1; i <= NRELIS; i++) {
        ELEMS[i-1].nodes[0] = 0;
        ELEMS[i-1].nodes[1] = 0;
        ELEMS[i-1].nodes[2] = 0;
        ELEMS[i-1].neig[0] = 0;
        ELEMS[i-1].neig[1] = 0;
    }

    // Allocate memory for the vertex nodes array
    NVERS = (vertex *)malloc(MAXVERS * sizeof(vertex));
    if (NVERS == NULL) {
        printf("meshgen: NVERS NOT allocated\n");
        exit(1);
    }

    // Initialize
    for (int i = 1; i <= MAXVERS; i++) {
        NVERS[i-1].bcond = 0;
        NVERS[i-1].father = 0;
        NVERS[i-1].coord = 0.0;
        for (int j = 1; j <= MAXEQNS; j++) {
            NVERS[i-1].zdofs[j-1] = ZERO;
        }
    }

    // Allocate memory for the nodes array
    NODES = (node *)malloc(MAXNODS * sizeof(node));
    if (NODES == NULL) {
        printf("meshgen: NODES NOT allocated\n");
        exit(1);
    }

    // Initialize
    for (int i = 1; i <= MAXNODS; i++) {
        NODES[i-1].order = 0;
        NODES[i-1].father = 0;
        NODES[i-1].sons[0] = 0;
        NODES[i-1].sons[1] = 0;
        NODES[i-1].sons[2] = 0;
        NODES[i-1].zdofs = NULL;
    }
}