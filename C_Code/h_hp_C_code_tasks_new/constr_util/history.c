#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "../module/data_structure1D.h"
#include "../module/tree.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../datstrs/faminf.h"
#include "../utilities/pause.h"

#include "history.h"

void history(int Mdle, TREE* tree) {
    //int nbros[2];
    int nodesl[3];
    int PARENT_NODES[2][3][2] = {
        { {0, 3}, {3, 0}, {3, 3} },
        { {0, 3}, {3, 0}, {1, 2} }
    };
    int iprint = 0;
    int nfath, nson, i, j, nel, igen, ip, is, nodp;


    /*if (Mdle == 8) {
        iprint = 0;
    } else {
        iprint = 0;
    }*/
    #ifdef DEBUG
    if (iprint == 1) {
        printf("history: DEBUGGING FOR Mdle = %d\n", Mdle);
    }
    #endif

    if (tree->ELEM_NODES[2] == Mdle) return;

    //memset(tree->NEL_HIST, 0, MAXGEN*sizeof(int));
    //memset(tree->NSON_HIST, 0, MAXGEN*sizeof(int));
    for (i = 0; i < MAXGEN; i++) {
        tree->NEL_HIST[i] = 0;
        tree->NSON_HIST[i] = 0;
    }
    for (i = 0; i < 3; i++) {
        tree->ELEM_NODES[i] = 0;
    }
    //memset(tree->ELEM_NODES, 0, 3*sizeof(int));  
    i = MAXGEN;
    tree->NGEN = 1;
    tree->NEL_HIST[i-1] = Mdle;
    faminf(Mdle, &nfath, &tree->NSON_HIST[i-1]);

    while (nfath > 0) {
        tree->NGEN++;
        i--;
        tree->NEL_HIST[i-1] = nfath;
        nson = nfath;
        faminf(nson, &nfath, &tree->NSON_HIST[i-1]);
    }

    for (j = 1; j <= tree->NGEN; j++) {
        tree->NEL_HIST[j-1] = tree->NEL_HIST[i+j-1-1];
        tree->NSON_HIST[j-1] = tree->NSON_HIST[i+j-1-1];
    }
    #ifdef DEBUG
    if (iprint == 1) {
        for (j = 1; j <= tree->NGEN; j++) {
            printf("history: j,tree->NEL_HIST(j),tree->NSON_HIST(j) = %d %d %d\n", j, tree->NEL_HIST[j-1], tree->NSON_HIST[j-1]);
        }
        pause();
    }
    #endif
    nel = -nfath;
    tree->ELEM_NODES[0] = ELEMS[nel-1].nodes[0];
    tree->ELEM_NODES[1] = ELEMS[nel-1].nodes[1];
    tree->ELEM_NODES[2] = ELEMS[nel-1].nodes[2];

    for (igen = 2; igen <= tree->NGEN; igen++) {
        nson = tree->NSON_HIST[igen-1];
        for (j = 1; j <= 3; j++) {
            ip = PARENT_NODES[0][j-1][nson-1];
            is = PARENT_NODES[1][j-1][nson-1];

            if (ip == 0) {
                nodesl[j-1] = tree->ELEM_NODES[j-1];
                continue;
            }

            nodp = tree->ELEM_NODES[ip - 1];
            #ifdef DEBUG
            if (iprint == 1) {
                printf("history: j,ip,is,nodp = %d %d %d %d\n", j, ip, is, nodp);
            }
            #endif
            if (ip == 3) {
                //#pragma omp atomic read 
                nodesl[j-1] = NODES[nodp-1].sons[is - 1];
            } else {
                printf("history: INCONSISTENCY !!\n");
                exit(1);
            }
        }
        tree->ELEM_NODES[0] = nodesl[0];
        tree->ELEM_NODES[1] = nodesl[1];
        tree->ELEM_NODES[2] = nodesl[2];
    }
    #ifdef DEBUG
    if (iprint == 1) {
        printf("history: tree->ELEM_NODES = ");
        for (i = 1; i <= 3; i++) {
            printf("%d ", tree->ELEM_NODES[i-1]);
        }
        printf("\n");
        pause();
    }
    #endif
}