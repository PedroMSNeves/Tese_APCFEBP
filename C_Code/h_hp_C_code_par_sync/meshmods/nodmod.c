#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"

#include "nodmod.h"

// Modifies a middle node (changes polynomial order)
// Args:
// -IN:
//      -Nod: middle node to be modified	
//      -New_order: new polynomial order

void nodmod_reduct(int Nod, int New_order, int *local_NRDOFS) {
    double zdof[MAXEQNS][NPMAX-1];
    int iprint = 0;
    int norder = NODES[Nod-1].order;
    if (New_order == norder) return;
    for (int k = 1; k <= MAXEQNS; k++) {
        for (int l = 1; l <= NPMAX-1; l++) {
            zdof[k-1][l-1] = ZERO;
        }
    }
    if (NODES[Nod-1].zdofs != NULL) {
        for (int k = 1; k <= MAXEQNS; k++) {
            if(NODES[Nod-1].zdofs[k-1] == NULL) continue;
            for (int l = 1; l <= fmin(norder, New_order) - 1; l++) {
                zdof[k-1][l-1] = NODES[Nod-1].zdofs[k-1][l-1];
            }
        }
    }

    int ndofo = norder - 1;
    int ndofn = New_order - 1;

    NODES[Nod-1].order = New_order;

    if (ndofo > 0) {
        if(NODES[Nod-1].zdofs != NULL){
            for (int k = 1; k <= MAXEQNS; k++) {
                if(NODES[Nod-1].zdofs[k-1] != NULL) free(NODES[Nod-1].zdofs[k-1]);
            }
            // free(NODES[Nod].zdofs); no need to free this
        }
    }

    if (ndofn > 0) {
        // Allocate memory for new order
        if (ndofn > NPMAX-1) {
            printf("nodmod: NODES(Nod)%%* NOT allocated Nod = %d\n", Nod);
            exit(1);
        }
        if (NODES[Nod-1].zdofs == NULL) {
            NODES[Nod-1].zdofs = (double**)malloc(MAXEQNS * sizeof(double*));
        }
        for (int k = 1; k <= MAXEQNS; k++) {
            NODES[Nod-1].zdofs[k-1] = (double*)malloc(ndofn * sizeof(double));
            for (int l = 1; l <= ndofn; l++) {
                NODES[Nod-1].zdofs[k-1][l-1] = zdof[k-1][l-1];
            }
        }
    }
    *local_NRDOFS += (ndofn - ndofo);
    #ifdef DEBUG
    if (iprint == 1) {
        printf("nodmod: Nod = %d HAS BEEN MODIFIED\n", Nod);
    }
    #endif
}


void nodmod(int Nod, int New_order) {
    double zdof[MAXEQNS][NPMAX-1];
    int iprint = 0;
    int norder = NODES[Nod-1].order;
    if (New_order == norder) return;
    for (int k = 1; k <= MAXEQNS; k++) {
        for (int l = 1; l <= NPMAX-1; l++) {
            zdof[k-1][l-1] = ZERO;
        }
    }
    if (NODES[Nod-1].zdofs != NULL) {
        for (int k = 1; k <= MAXEQNS; k++) {
            if(NODES[Nod-1].zdofs[k-1] == NULL) continue;
            for (int l = 1; l <= fmin(norder, New_order) - 1; l++) {
                zdof[k-1][l-1] = NODES[Nod-1].zdofs[k-1][l-1];
            }
        }
    }

    int ndofo = norder - 1;
    int ndofn = New_order - 1;

    NODES[Nod-1].order = New_order;

    if (ndofo > 0) {
        if(NODES[Nod-1].zdofs != NULL){
            for (int k = 1; k <= MAXEQNS; k++) {
                if(NODES[Nod-1].zdofs[k-1] != NULL) free(NODES[Nod-1].zdofs[k-1]);
            }
            // free(NODES[Nod].zdofs); no need to free this
        }
    }

    if (ndofn > 0) {
        // Allocate memory for new order
        if (ndofn > NPMAX-1) {
            printf("nodmod: NODES(Nod)%%* NOT allocated Nod = %d\n", Nod);
            exit(1);
        }
        if (NODES[Nod-1].zdofs == NULL) {
            NODES[Nod-1].zdofs = (double**)malloc(MAXEQNS * sizeof(double*));
        }
        for (int k = 1; k <= MAXEQNS; k++) {
            NODES[Nod-1].zdofs[k-1] = (double*)malloc(ndofn * sizeof(double));
            for (int l = 1; l <= ndofn; l++) {
                NODES[Nod-1].zdofs[k-1][l-1] = zdof[k-1][l-1];
            }
        }
    }
    #pragma omp atomic
    NRDOFS += (ndofn - ndofo);
    #ifdef DEBUG
    if (iprint == 1) {
        printf("nodmod: Nod = %d HAS BEEN MODIFIED\n", Nod);
    }
    #endif
}