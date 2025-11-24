#include <stdio.h>
#include <stdlib.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"
#include "../constr_util/history.h"

#include "logic.h"

void logic_extra_mem_first_1(TREE* tree, element_refined* elem_out) {
    int mdle = elem_out->middle_node;
    //elem->mdle = mdle;
    //elem->nod2[0] = mdle;
    //elem->ndof2[0] = NODES[mdle-1].order - 1; // Middle node order = p-1
    //elem->nrvert = 2;
    //elem->nrnod = 1;
    for (int i = 0; i < 3; i++) {
        tree->ELEM_NODES[i] = 0;
    }
    history(mdle, tree);
    //elem->nod1[0] = tree->ELEM_NODES[0];
    //elem->nod1[1] = tree->ELEM_NODES[1];
    elem_out->vert[0] = tree->ELEM_NODES[0]; //elem->nod1[0];
    elem_out->vert[1] = tree->ELEM_NODES[1]; //elem->nod1[1];
}

void logic_extra_mem_first(elem_node* elem, element_refined* elem_out) {
    int mdle = elem_out->middle_node;
    elem->mdle = mdle;
    elem->nod2[0] = mdle;
    elem->ndof2[0] = NODES[mdle-1].order - 1; // Middle node order = p-1
    elem->nrvert = 2;
    elem->nrnod = 1;
    /*for (int i = 0; i < 3; i++) {
        tree->ELEM_NODES[i] = 0;
    }
    history(mdle, tree);*/
    elem->nod1[0] = elem_out->vert[0]; //tree->ELEM_NODES[0];
    elem->nod1[1] = elem_out->vert[1]; //tree->ELEM_NODES[1];
    //elem_out->vert[0] = elem->nod1[0];
    //elem_out->vert[1] = elem->nod1[1];
}

void logic_extra_mem_second(elem_node* elem1, elem_node* elem2, element_refined* elem_out) {
    int mdle0 = elem_out->middle_node;
    int mdle, vertex;

    // New vertex node
    vertex = NODES[mdle0-1].sons[2];

    // Process the first sub-element
    mdle = NODES[mdle0-1].sons[0];
    
    elem1->mdle = mdle;
    elem1->nod2[0] = mdle;
    elem1->ndof2[0] = NODES[mdle-1].order - 1; // Middle node order = p-1
    elem1->nrvert = 2;
    elem1->nrnod = 1;

    elem1->nod1[0] = elem_out->vert[0];
    elem1->nod1[1] = vertex;

    // Process the second sub-element
    mdle = NODES[mdle0-1].sons[1];

    elem2->mdle = mdle;
    elem2->nod2[0] = mdle;
    elem2->ndof2[0] = NODES[mdle-1].order - 1; // Middle node order = p-1
    elem2->nrvert = 2;
    elem2->nrnod = 1;

    elem2->nod1[0] = vertex;
    elem2->nod1[1] = elem_out->vert[1];
}


void logic_extra_mem(TREE* tree, elem_node* elem_solver) {
    int mdle = elem_solver->mdle;
    elem_solver->nod2[0] = mdle;
    elem_solver->ndof2[0] = NODES[mdle-1].order - 1; // Middle node order = p-1
    elem_solver->nrvert = 2;
    elem_solver->nrnod = 1;
    for (int i = 0; i < 3; i++) {
        tree->ELEM_NODES[i] = 0;
    }
    history(mdle, tree);
    elem_solver->nod1[0] = tree->ELEM_NODES[0];
    elem_solver->nod1[1] = tree->ELEM_NODES[1];
}

void logic(int mdle, TREE* tree, int nod1[2], int nod2[1], int ndof2[1], int* nrvert, int *nrnod){
    nod2[0] = mdle;
    ndof2[0] = NODES[mdle-1].order - 1; // Middle node order = p-1
    *nrvert = 2;
    *nrnod = 1;
    for (int i = 0; i < 3; i++) {
        tree->ELEM_NODES[i] = 0;
    }
    history(mdle, tree);
    nod1[0] = tree->ELEM_NODES[0];
    nod1[1] = tree->ELEM_NODES[1];
}