#include <stdio.h>
#include <stdlib.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../commons/crrr.h"
#include "../adapt_hp/alloc_node.h"

#include "break_mdle.h"

// Breaks middle node of an element
// Args:
// -IN:
//      -Mdle: element to be broken
//      -Norder: new polynomial order
//      -Xnod: vertex coordinates (element geometry dof)
//      -Zdof: solution dof (element actual dof)
void break_mdle_reduct(int Mdle, int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1], int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS) {
    double zdof_vert[MAXEQNS];
    double zdof_mdle[MAXEQNS][NPMAX-1][2];
    double zs[MAXEQNS];
    int i, j, jp, nod, ndof;

    // Check input
    if (NODES[Mdle-1].sons[0] != 0) {
        printf("break_mdle: WRONG INPUT !! Mdle = %d\n", Mdle);
        exit(1);
    }

    // Update the total number of active dof
    (*local_NRDOFS) -= (Norder - 1);

    // Determine the new nodes dof
    for (i = 1; i <= MAXEQNS; i++){
        // New vertex node
        zs[i-1] = ZERO;

        // Parent vertex nodes
        zs[i-1] += Zdof[i-1][0] * RRR[0][0][0][0];
        zs[i-1] += Zdof[i-1][1] * RRR[1][0][0][0];
    }

    // Parent middle node
    for (i = 1; i <= MAXEQNS; i++) {
        for (jp = 1; jp <= Norder - 1; jp++) {
            zs[i-1] += Zdof[i-1][1 + jp] * RRR[2][jp-1][0][0];
        }
    }

    for (i = 1; i <= MAXEQNS; i++) {
        zdof_vert[i-1] = zs[i-1];
    }

    // New middle nodes
    for (i = 1; i <= 2; i++) {
        for (j = 1; j <= Norder - 1; j++) {
            for (int k = 1; k <= MAXEQNS; k++) {
                zs[k-1] = ZERO;
            } 

            // Parent middle node
            for (int k = 1; k <= MAXEQNS; k++) {
                for (jp = 1; jp <= Norder - 1; jp++) {
                    zs[k-1] += Zdof[k-1][1 + jp] * RRR[2][jp-1][i][j-1];
                }
            }
            for (int k = 1; k <= MAXEQNS; k++) {
                zdof_mdle[k-1][j-1][i-1] = zs[k-1];
            }
        }
    }

    // Generate the new middle nodes
    // atomics are needed for the global variables
    // no need to protect the index tho
    for (i = 1; i <= 2; i++) {
        // New node number
        /*#pragma omp critical (bmiddle)
        {
            nod = NPNODS;
            if (nod == 0) {
                printf("break_mdle: NO ROOM FOR A NEW MIDDLE NODE !\n");
                exit(1);
            }
            NPNODS = NODES[nod-1].father;
        }*/
        nod = alloc_node();
        if (nod == -1) {
            printf("break_mdle: NO ROOM FOR A NEW MIDDLE NODE !\n");
            exit(1);
        }
        /*#pragma omp atomic capture
        {
            nod = NPNODS;

            NPNODS = NODES[nod-1].father;
        }
        if (nod == 0) {
            printf("break_mdle: NO ROOM FOR A NEW MIDDLE NODE !\n");
            exit(1);
        }*/
        (*local_NRNODS)++;

        // Store the new son number
        //#pragma omp atomic write
        NODES[Mdle-1].sons[i-1] = nod;

        // Store node information
        NODES[nod-1].order = Norder;
        //#pragma omp atomic write
        NODES[nod-1].father = Mdle;

        // Allocate memory for solution dof
        ndof = Norder - 1;
        if (ndof > 0) {
            NODES[nod-1].zdofs = (double **)malloc(MAXEQNS* sizeof(double*));
            for (j = 1; j <= MAXEQNS; j++) {
                NODES[nod-1].zdofs[j-1] = (double *) malloc(ndof * sizeof(double));
            }
            for (int k = 1; k <= MAXEQNS; k++) {
                for (j = 1; j <= ndof; j++) {
                    NODES[nod-1].zdofs[k-1][j-1] = zdof_mdle[k-1][j-1][i-1];
                }
            }

            // Update the number of active dof
            (*local_NRDOFS) += ndof;
        }
    }

    // Generate the new vertex node
    /*#pragma omp critical (bvert)
    {
        nod = NPVERS;
        if (nod == 0) {
            printf("break_mdle: NO ROOM FOR A NEW VERTEX !\n");
            exit(1);
        }
        NPVERS = NVERS[nod-1].father;
    }*/
    nod = alloc_vers();
    if (nod == -1) {
        printf("break_mdle: NO ROOM FOR A NEW VERTEX !\n");
        exit(1);
    }
    /*#pragma omp atomic capture
    {
        nod = NPVERS;
        NPVERS = NVERS[nod-1].father;
    }
    if (nod == 0) {
        printf("break_mdle: NO ROOM FOR A NEW VERTEX !\n");
        exit(1);
    }*/
    (*local_NRVERS)++;

    // Store the new son number
    NODES[Mdle-1].sons[2] = nod;

    // Store the vertex node information
    NVERS[nod-1].bcond = 0;
    NVERS[nod-1].father = Mdle;
    NVERS[nod-1].coord = (Xnod[0] + Xnod[1]) / 2.0;
    for (i = 1; i <= MAXEQNS; i++) {
        NVERS[nod-1].zdofs[i-1] = zdof_vert[i-1];
    }

    // Update the number of active dof
    (*local_NRDOFS)++;
}


void break_mdle(int Mdle, int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1]) {
    double zdof_vert[MAXEQNS];
    double zdof_mdle[MAXEQNS][NPMAX-1][2];
    double zs[MAXEQNS];
    int i, j, jp, nod, ndof;

    // Check input
    if (NODES[Mdle-1].sons[0] != 0) {
        printf("break_mdle: WRONG INPUT !! Mdle = %d\n", Mdle);
        exit(1);
    }

    // Update the total number of active dof
    #pragma omp atomic
    NRDOFS -= (Norder - 1);

    // Determine the new nodes dof
    for (i = 1; i <= MAXEQNS; i++){
        // New vertex node
        zs[i-1] = ZERO;

        // Parent vertex nodes
        zs[i-1] += Zdof[i-1][0] * RRR[0][0][0][0];
        zs[i-1] += Zdof[i-1][1] * RRR[1][0][0][0];
    }

    // Parent middle node
    for (i = 1; i <= MAXEQNS; i++) {
        for (jp = 1; jp <= Norder - 1; jp++) {
            zs[i-1] += Zdof[i-1][1 + jp] * RRR[2][jp-1][0][0];
        }
    }

    for (i = 1; i <= MAXEQNS; i++) {
        zdof_vert[i-1] = zs[i-1];
    }

    // New middle nodes
    for (i = 1; i <= 2; i++) {
        for (j = 1; j <= Norder - 1; j++) {
            for (int k = 1; k <= MAXEQNS; k++) {
                zs[k-1] = ZERO;
            } 

            // Parent middle node
            for (int k = 1; k <= MAXEQNS; k++) {
                for (jp = 1; jp <= Norder - 1; jp++) {
                    zs[k-1] += Zdof[k-1][1 + jp] * RRR[2][jp-1][i][j-1];
                }
            }
            for (int k = 1; k <= MAXEQNS; k++) {
                zdof_mdle[k-1][j-1][i-1] = zs[k-1];
            }
        }
    }

    // Generate the new middle nodes
    // atomics are needed for the global variables
    // no need to protect the index tho
    for (i = 1; i <= 2; i++) {
        // New node number
        #pragma omp critical (bmiddle)
        {
            nod = NPNODS;
            if (nod == 0) {
                printf("break_mdle: NO ROOM FOR A NEW MIDDLE NODE !\n");
                exit(1);
            }
            NPNODS = NODES[nod-1].father;
        }
        /*#pragma omp atomic capture
        {
            nod = NPNODS;

            NPNODS = NODES[nod-1].father;
        }
        if (nod == 0) {
            printf("break_mdle: NO ROOM FOR A NEW MIDDLE NODE !\n");
            exit(1);
        }*/
        #pragma omp atomic
        NRNODS++;

        // Store the new son number
        //#pragma omp atomic write
        NODES[Mdle-1].sons[i-1] = nod;

        // Store node information
        NODES[nod-1].order = Norder;
        //#pragma omp atomic write
        NODES[nod-1].father = Mdle;

        // Allocate memory for solution dof
        ndof = Norder - 1;
        if (ndof > 0) {
            NODES[nod-1].zdofs = (double **)malloc(MAXEQNS* sizeof(double*));
            for (j = 1; j <= MAXEQNS; j++) {
                NODES[nod-1].zdofs[j-1] = (double *) malloc(ndof * sizeof(double));
            }
            for (int k = 1; k <= MAXEQNS; k++) {
                for (j = 1; j <= ndof; j++) {
                    NODES[nod-1].zdofs[k-1][j-1] = zdof_mdle[k-1][j-1][i-1];
                }
            }

            // Update the number of active dof
            #pragma omp atomic
            NRDOFS += ndof;
        }
    }

    // Generate the new vertex node
    #pragma omp critical (bvert)
    {
        nod = NPVERS;
        if (nod == 0) {
            printf("break_mdle: NO ROOM FOR A NEW VERTEX !\n");
            exit(1);
        }
        NPVERS = NVERS[nod-1].father;
    }
    /*#pragma omp atomic capture
    {
        nod = NPVERS;
        NPVERS = NVERS[nod-1].father;
    }
    if (nod == 0) {
        printf("break_mdle: NO ROOM FOR A NEW VERTEX !\n");
        exit(1);
    }*/
    #pragma omp atomic
    NRVERS++;

    // Store the new son number
    NODES[Mdle-1].sons[2] = nod;

    // Store the vertex node information
    NVERS[nod-1].bcond = 0;
    NVERS[nod-1].father = Mdle;
    NVERS[nod-1].coord = (Xnod[0] + Xnod[1]) / 2.0;
    for (i = 1; i <= MAXEQNS; i++) {
        NVERS[nod-1].zdofs[i-1] = zdof_vert[i-1];
    }

    // Update the number of active dof
    #pragma omp atomic
    NRDOFS++;
}