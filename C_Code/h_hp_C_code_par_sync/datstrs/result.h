#ifndef RESULT_H
#define RESULT_H

#include "../module/hp_refinements.h"

void result();
#ifdef JSON
void result_to_json(element_refined* ELEMENTS);
#endif
//void result_DOFS();
//void result_ELEMENTS(int nod);

#endif // RESULT_H