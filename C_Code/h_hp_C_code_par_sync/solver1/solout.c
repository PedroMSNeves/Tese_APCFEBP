#include <stdio.h>
#include <stdlib.h>

#include "../module/tree.h"
#include "../module/data_structure1D.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "../datstrs/nelcon.h"
#include "../constr_util/history.h"

#include "solout.h"

void solout(int Iel, int Ndof, int Nrhs, double *Zele) {
    int iprint = 0;
    int mdle = 0;
    int nod1[2];
    int nod2, ndof2, nn, nod;
    TREE* tree;
    // Find the sequential element number
    for (int i = 1; i <= Iel; i++) {
        nelcon(mdle, &mdle);
    }
    if (iprint == 1) {
        printf("solout: mdle = %d\n", mdle);
    }

    // Get the element nodes
    tree = (TREE*) malloc(sizeof(TREE));
    history(mdle, tree);
    nod1[0] = tree->ELEM_NODES[0];
    nod1[1] = tree->ELEM_NODES[1];
    nod2 = tree->ELEM_NODES[2];
    ndof2 = NODES[nod2-1].order - 1;
    free(tree);
    tree = NULL;
    // Store the dof
    nn = 0;

    // Loop through the vertices
    for (int i = 1; i <= 2; i++) {
        nod = nod1[i-1];
        nn++;
        NVERS[nod-1].zdofs[0] = Zele[nn - 1];
        if (iprint == 1) {
            printf("nn,Zele(nn) = %d, %f\n", nn, Zele[nn - 1]);
        }
    }

    // Middle node
    for (int j = 1; j <= ndof2; j++) {
        nn++;
        NODES[nod2-1].zdofs[0][j-1] = Zele[nn - 1];
    }
}