#include <stdio.h>
#include <stdlib.h>

#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../datstrs/nodcor.h"
#include "../datstrs/solelm.h"
#include "../constr_util/history.h"
#include "break_mdle.h"

#include "break.h"

// Breaks an element
// Args:
// -IN:
//      -Mdle: element to be broken
void break_el_extra_mem(int Mdle, int* verts) {
    // Vertex coordinates and solution dof
    double xnod[2];
    double zdof[MAXEQNS][NPMAX+1];
    int iprint = 0;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("break: Mdle = %d\n", Mdle);
    }
    #endif
    // Determine nodal connectivities
    /*for(int i = 0; i < 3; i++) {
        Tree->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree);*/
    // Get vertex coordinates
    //nodcor(Mdle, xnod, Tree);
    nodcor_extra_mem(xnod, verts);

    // Get solution dof
    //solelm(Mdle, zdof, Tree);
    solelm_extra_mem(Mdle, zdof, verts);

    // Set the vertices of the element
    //verts[0] = Tree->ELEM_NODES[0];
    //verts[1] = Tree->ELEM_NODES[1];

    // Break the middle node
    break_mdle(Mdle, NODES[Mdle-1].order, xnod, zdof);

    // Update the number of active elements
    NRELES++;
}

void break_el(int Mdle) {
    // Vertex coordinates and solution dof
    double xnod[2];
    double zdof[MAXEQNS][NPMAX+1];
    int iprint = 0;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("break: Mdle = %d\n", Mdle);
    }
    #endif
    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree);
    // Get vertex coordinates
    nodcor(Mdle, xnod, Tree);

    // Get solution dof
    solelm(Mdle, zdof, Tree);

    // Break the middle node
    break_mdle(Mdle, NODES[Mdle-1].order, xnod, zdof);

    // Update the number of active elements
    NRELES++;
}