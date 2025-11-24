#include <stdio.h>
#include <stdlib.h>
#include "../module/tree.h"
#include "../module/data_structure1D.h"
#include "../constr_util/history.h"
#include "../commons/syscom.h"

#include "nodcor.h"

void nodcor_extra_mem(double Xnod[2], int* verts){
    // Determine nodal connectivities

    // The end points coordinates
    int nod = verts[0];
    Xnod[0] = NVERS[nod-1].coord;
    nod = verts[1];
    Xnod[1] = NVERS[nod-1].coord;
}

void nodcor(int Mdle, double Xnod[2], TREE* tree) {
    // Determine nodal connectivities
    //history(Mdle, tree);// now this is done outside the function

    // The end points coordinates
    int nod = tree->ELEM_NODES[0];
    Xnod[0] = NVERS[nod-1].coord;
    nod = tree->ELEM_NODES[1];
    Xnod[1] = NVERS[nod-1].coord;
}