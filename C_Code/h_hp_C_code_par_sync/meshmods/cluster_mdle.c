#include <stdio.h>
#include <stdlib.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../adapt_hp/alloc_node.h"

#include "cluster_mdle.h"

void cluster_mdle_reduct(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES) {
    int i, nod;
    int iprint = 0;

    #ifdef DEBUG
    #pragma omp single nowait
    {
        if (iprint == 1) {
            printf("cluster_mdle: Mdle = %d\n", Mdle);
        }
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
        /*#pragma omp atomic capture 
        { //Confirm that works
            NODES[nod-1].father = NPNODS;
            NPNODS = nod;
        }*/
        
        // Update the number of active dof
        *local_NRDOFS -= (NODES[nod-1].order - 1);

        // Clean up
        NODES[nod-1].order = 0;

        // Update number of nodes
        *local_NRNODS -= 1;

        free_node(nod);
    }

    // Delete the vertex node
    nod = NODES[Mdle-1].sons[2];

    // Update pointer
    /*#pragma omp atomic capture
    {
        NVERS[nod-1].father = NPVERS;
        NPVERS = nod;
    }*/

    // Clean up
    NVERS[nod-1].bcond = -10;
    NVERS[nod-1].coord = 0.0;
    for (i = 1; i <= MAXEQNS; i++) {
        NVERS[nod-1].zdofs[i-1] = ZERO;
    }
    
    free_vers(nod);

    // Update the number of active dof
    *local_NRDOFS -= 1;
    *local_NRDOFS += (NODES[Mdle-1].order - 1);

    // Update number of nodes
    *local_NRVERS -= 1;

    // Clean up
    for (i = 1; i <= 3; i++) {
        NODES[Mdle-1].sons[i-1] = 0;
    }

    // Update number of active elements
    *local_NRELES -= 1;
}

void cluster_mdle(int Mdle) {
    int i, nod;
    int iprint = 0;
    #ifdef DEBUG
    #pragma omp single nowait
    {
        if (iprint == 1) {
            printf("cluster_mdle: Mdle = %d\n", Mdle);
        }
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
        /*#pragma omp atomic capture 
        { //Confirm that works
            NODES[nod-1].father = NPNODS;
            NPNODS = nod;
        }*/
        free_node(nod);

        // Update the number of active dof
        #pragma omp atomic
        NRDOFS -= (NODES[nod-1].order - 1);

        // Clean up
        NODES[nod-1].order = 0;

        // Update number of nodes
        #pragma omp atomic
        NRNODS -= 1;
    }

    // Delete the vertex node
    nod = NODES[Mdle-1].sons[2];

    // Update pointer
    /*#pragma omp atomic capture
    {
        NVERS[nod-1].father = NPVERS;
        NPVERS = nod;
    }*/
    free_vers(nod);
    

    // Clean up
    NVERS[nod-1].bcond = -10;
    NVERS[nod-1].coord = 0.0;
    for (i = 1; i <= MAXEQNS; i++) {
        NVERS[nod-1].zdofs[i-1] = ZERO;
    }

    // Update the number of active dof
    #pragma omp atomic
    NRDOFS -= 1;
    #pragma omp atomic
    NRDOFS += (NODES[Mdle-1].order - 1);

    // Update number of nodes
    #pragma omp atomic
    NRVERS -= 1;

    // Clean up
    for (i = 1; i <= 3; i++) {
        NODES[Mdle-1].sons[i-1] = 0;
    }

    // Update number of active elements
    #pragma omp atomic
    NRELES -= 1;
}