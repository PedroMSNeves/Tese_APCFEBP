#ifndef LOGIC_H
#define LOGIC_H

#include "../module/tree.h"
#include "../module/hp_refinements.h"
#include "../SOLVER/solver.h"

void logic_extra_mem_first_1(TREE* tree, element_refined* elem_out);
void logic_extra_mem_first(elem_node* elem, element_refined* elem_out);
void logic_extra_mem_second(elem_node* elem1, elem_node* elem2, element_refined* elem_out);
void logic_extra_mem(TREE* tree, elem_node* elem);
void logic(int mdle, TREE* tree, int nod1[2], int nod2[1], int ndof2[1], int* nrvert, int *nrnod);
void hillis_steele_on_dofs(int* dofs, int* dofs_tmp, int NRELES);

#endif // LOGIC_H