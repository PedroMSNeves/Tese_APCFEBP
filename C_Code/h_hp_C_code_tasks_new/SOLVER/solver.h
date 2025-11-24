#ifndef SOLVER_H
#define SOLVER_H

#include "../module/hp_refinements.h"
//#define CHUNKS 16
//#define STORE_DEPS 1
//#define HPREF_DEPS 1
//#define HPREF_DEPS2 1
//#define COMP_ERR_DEPS 1

extern double TIME_SOLVER;
extern int ITERATION;
//extern int chunks;
//extern int chunks2;
//extern char *store_deps[STORE_DEPS];
//extern char *hpref_deps[HPREF_DEPS];
//extern char *hpref_deps2[HPREF_DEPS2];
//extern char *comp_err_deps[COMP_ERR_DEPS];

extern int *dofs1;
extern int *dofs2;

struct el_node {
    int mdle; // Middle node number of element
    int nod1[2]; // Vertex nodes of the Element, 2 in 1D
    int nod2[1]; // Middle nodes of the Element, 1 in 1D
    int ndof2[1]; // Number of degrees of freedom per middle node
    int nrvert; // Number of vertex nodes, 2 in 1D
    int nrnod; // Number of middle nodes, 1 in 1D
};
typedef struct el_node elem_node;

void solver_init_extra_mem_hillis();
void solver_single_chunks_first_1_preparation(element_refined *ELEMENTS);
void solver_single_chunks_first_1_solve(element_refined *ELEMENTS);

void solver_single_chunks_first_preparation(element_refined *ELEMENTS);
void solver_single_chunks_first_solve(element_refined *ELEMENTS);
void solver_single_chunks_first_store(element_refined *ELEMENTS);

void solver_single_chunks_second_preparation(element_refined *ELEMENTS);
void solver_single_chunks_second_solve(element_refined *ELEMENTS);
void solver_single_chunks_second_store(element_refined *ELEMENTS);

#endif // SOLVER_H