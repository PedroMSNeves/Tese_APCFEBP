#ifndef RESULT_H
#define RESULT_H

#include "../module/hp_refinements.h"

void result();
void result_DOFS();
void result_ELEMENTS(int nod);
#ifdef JSON
void result_to_json(element_refined *elements);
#endif

#endif // RESULT_H