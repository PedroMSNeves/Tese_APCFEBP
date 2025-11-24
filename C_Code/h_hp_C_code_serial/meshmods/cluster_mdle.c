#include <stdio.h>
#include <stdlib.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"

#include "cluster_mdle.h"

void cluster_mdle(int Mdle) {
    int i, nod;
    int iprint = 0;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("cluster_mdle: Mdle = %d\n", Mdle);
    }
    #endif
    // Check input
    if (NODES[Mdle-1].sons[0] == 0) {
        printf("cluster_mdle: WRONG INPUT !! Mdle = %d\n", Mdle);
        exit(1);
    }

    // Delete the middle nodes
    for (i = 1; i <= 2; i++) {
        nod = NODES[Mdle-1].sons[i-1];
        if (NODES[nod-1].sons[0] != 0) {
            printf("cluster_mdle: INCONSISTENCY !\n");
            exit(1);
        }
        if (NODES[nod-1].zdofs != NULL) {
            for (int k = 1; k <= MAXEQNS; k++) {
                if (NODES[nod-1].zdofs[k-1] != NULL) {
                    free(NODES[nod-1].zdofs[k-1]);
                    NODES[nod-1].zdofs[k-1] = NULL;
                }
            }
            free(NODES[nod-1].zdofs);
            NODES[nod-1].zdofs = NULL;
        }

        // Update pointer
        NODES[nod-1].father = NPNODS;
        NPNODS = nod;

        // Update the number of active dof
        NRDOFS -= (NODES[nod-1].order - 1);

        // Clean up
        NODES[nod-1].order = 0;

        // Update number of nodes
        NRNODS -= 1;
    }

    // Delete the vertex node
    nod = NODES[Mdle-1].sons[2];

    // Update pointer
    NVERS[nod-1].father = NPVERS;
    NPVERS = nod;
    

    // Clean up
    NVERS[nod-1].bcond = -10;
    NVERS[nod-1].coord = 0.0;
    for (i = 1; i <= MAXEQNS; i++) {
        NVERS[nod-1].zdofs[i-1] = ZERO;
    }

    // Update the number of active dof
    NRDOFS -= 1;
    NRDOFS += (NODES[Mdle-1].order - 1);

    // Update number of nodes
    NRVERS -= 1;

    // Clean up
    for (i = 1; i <= 3; i++) {
        NODES[Mdle-1].sons[i-1] = 0;
    }

    // Update number of active elements
    NRELES -= 1;
}