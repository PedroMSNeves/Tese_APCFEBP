#include <stdio.h>
#include <stdlib.h>

#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../datstrs/nodcor.h"
#include "../datstrs/solelm.h"
#include "../constr_util/history.h"
#include "break_mdle.h"
#include "../adapt_hp/id.h"

#include "break.h"

// Breaks an element
// Args:
// -IN:
//      -Mdle: element to be broken
void break_el_reduct_extra_mem_first(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES, int *verts) {
    // Vertex coordinates and solution dof
    double xnod[2];
    double zdof[MAXEQNS][NPMAX+1];
    //int id = omp_get_thread_num();
    //TREE* tree;
    #ifdef DEBUG
    int iprint = 0;
    if (iprint == 1) {
        printf("break: Mdle = %d\n", Mdle);
    }
    #endif
    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    /*for(int i = 0; i < 3; i++) {
        Tree[id_thread]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id_thread]);*/
    // Get vertex coordinates
    //nodcor(Mdle, xnod, Tree[id_thread]);
    nodcor_extra_mem(xnod, verts);

    // Get solution dof
    //solelm(Mdle, zdof, Tree[id_thread]);
    solelm_extra_mem(Mdle, zdof, verts);

    // Set the vertices of the element
    //verts[0] = Tree[id_thread]->ELEM_NODES[0];
    //verts[1] = Tree[id_thread]->ELEM_NODES[1];
    
    // Break the middle node
    //break_mdle(Mdle, NODES[Mdle-1].order, xnod, zdof);
    break_mdle_reduct(Mdle, NODES[Mdle-1].order, xnod, zdof, local_NRDOFS, local_NRNODS, local_NRVERS);

    // Update the number of active elements
    (*local_NRELES)++;
    //free(tree);
    //tree = NULL;
}


void break_el_reduct_extra_mem(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES, int *verts) {
    // Vertex coordinates and solution dof
    double xnod[2];
    double zdof[MAXEQNS][NPMAX+1];
    int iprint = 0;
    //int id = omp_get_thread_num();
    //TREE* tree;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("break: Mdle = %d\n", Mdle);
    }
    #endif
    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree[id_thread]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id_thread]);
    // Get vertex coordinates
    nodcor(Mdle, xnod, Tree[id_thread]);

    // Get solution dof
    solelm(Mdle, zdof, Tree[id_thread]);

    // Set the vertices of the element
    verts[0] = Tree[id_thread]->ELEM_NODES[0];
    verts[1] = Tree[id_thread]->ELEM_NODES[1];
    
    // Break the middle node
    //break_mdle(Mdle, NODES[Mdle-1].order, xnod, zdof);
    break_mdle_reduct(Mdle, NODES[Mdle-1].order, xnod, zdof, local_NRDOFS, local_NRNODS, local_NRVERS);

    // Update the number of active elements
    (*local_NRELES)++;
    //free(tree);
    //tree = NULL;
}

void break_el_reduct(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES) {
    // Vertex coordinates and solution dof
    double xnod[2];
    double zdof[MAXEQNS][NPMAX+1];
    int iprint = 0;
    //int id = omp_get_thread_num();
    //TREE* tree;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("break: Mdle = %d\n", Mdle);
    }
    #endif
    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree[id_thread]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id_thread]);
    // Get vertex coordinates
    nodcor(Mdle, xnod, Tree[id_thread]);

    // Get solution dof
    solelm(Mdle, zdof, Tree[id_thread]);

    // Break the middle node
    //break_mdle(Mdle, NODES[Mdle-1].order, xnod, zdof);
    break_mdle_reduct(Mdle, NODES[Mdle-1].order, xnod, zdof, local_NRDOFS, local_NRNODS, local_NRVERS);

    // Update the number of active elements
    (*local_NRELES)++;
    //free(tree);
    //tree = NULL;
}

void break_el(int Mdle) {
    // Vertex coordinates and solution dof
    double xnod[2];
    double zdof[MAXEQNS][NPMAX+1];
    int iprint = 0;
    //int id = omp_get_thread_num();
    //TREE* tree;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("break: Mdle = %d\n", Mdle);
    }
    #endif
    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree[id_thread]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id_thread]);
    // Get vertex coordinates
    nodcor(Mdle, xnod, Tree[id_thread]);

    // Get solution dof
    solelm(Mdle, zdof, Tree[id_thread]);

    // Break the middle node
    break_mdle(Mdle, NODES[Mdle-1].order, xnod, zdof);

    // Update the number of active elements
    #pragma omp atomic
    NRELES++;
    //free(tree);
    //tree = NULL;
}