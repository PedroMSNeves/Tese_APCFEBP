#ifndef SOLVER_H
#define SOLVER_H

#include "../module/hp_refinements.h"

extern double TIME_SOLVER;
extern int ITERATION;

struct el_node {
    int mdle; // Middle node number of element
    int nod1[2]; // Vertex nodes of the Element, 2 in 1D
    int nod2[1]; // Middle nodes of the Element, 1 in 1D
    int ndof2[1]; // Number of degrees of freedom per middle node
    int nrvert; // Number of vertex nodes, 2 in 1D
    int nrnod; // Number of middle nodes, 1 in 1D
};
typedef struct el_node elem_node;

void solver_init_extra_mem_hillis_1setup();

void solver_extra_mem_hillis_1setup_first_1_preparation(element_refined* ELEMENTS);
void solver_extra_mem_hillis_1setup_first_preparation(element_refined* ELEMENTS);
void solver_extra_mem_hillis_1setup_first_solve(element_refined* ELEMENTS);
void solver_extra_mem_hillis_1setup_first_store(element_refined* ELEMENTS);

void solver_extra_mem_hillis_1setup_second_preparation(element_refined* ELEMENTS);
void solver_extra_mem_hillis_1setup_second_solve(element_refined* ELEMENTS);
void solver_extra_mem_hillis_1setup_second_store(element_refined* ELEMENTS);

#endif // SOLVER_H