#include <stdio.h>
#include <stdlib.h>
#include "../module/tree.h"
#include "../module/data_structure1D.h"
#include "../constr_util/history.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"

#include "solelm.h"

void solelm_extra_mem(int Mdle, double Zdof[MAXEQNS][NPMAX + 1], int* verts) {
    int nod, norder, ndof, i;
    // Determine nodal connectivities
    //history(Mdle, tree);// now this is done outside the function

    // Vertex nodes dof
    nod = verts[0];//tree->ELEM_NODES[0];
    for (i = 1; i <= MAXEQNS; i++) {
        Zdof[i-1][0] = NVERS[nod-1].zdofs[i-1];
    }

    nod = verts[1];//tree->ELEM_NODES[1];
    for (i = 1; i <= MAXEQNS; i++) {
        Zdof[i-1][1] = NVERS[nod-1].zdofs[i-1];
    }

    // Middle node dofs
    nod = Mdle;//tree->ELEM_NODES[2];
    norder = NODES[nod-1].order;
    if (norder > 1) {
        ndof = norder - 1;
        for (i = 1; i <= MAXEQNS; i++) {
            for (int j = 1; j <= ndof; j++) {
                if(NODES[nod-1].zdofs[i-1] == NULL) break;
                Zdof[i-1][1 + j] = NODES[nod-1].zdofs[i-1][j-1];
            }
        }
    }
}

void solelm(int Mdle, double Zdof[MAXEQNS][NPMAX + 1], TREE* tree) {
    int nod, norder, ndof, i;
    // Determine nodal connectivities
    //history(Mdle, tree);// now this is done outside the function

    // Vertex nodes dof
    nod = tree->ELEM_NODES[0];
    for (i = 1; i <= MAXEQNS; i++) {
        Zdof[i-1][0] = NVERS[nod-1].zdofs[i-1];
    }

    nod = tree->ELEM_NODES[1];
    for (i = 1; i <= MAXEQNS; i++) {
        Zdof[i-1][1] = NVERS[nod-1].zdofs[i-1];
    }

    // Middle node dofs
    nod = tree->ELEM_NODES[2];
    norder = NODES[nod-1].order;
    if (norder > 1) {
        ndof = norder - 1;
        for (i = 1; i <= MAXEQNS; i++) {
            for (int j = 1; j <= ndof; j++) {
                if(NODES[nod-1].zdofs[i-1] == NULL) break;
                Zdof[i-1][1 + j] = NODES[nod-1].zdofs[i-1][j-1];
            }
        }
    }
}