#ifndef ELEM_LOAD_H
#define ELEM_LOAD_H

#include "../commons/cpmax.h"

void elem_load_extra_mem(int Mdle, double Zbload[NPMAX + 1], int* verts);
void elem_load_extra_mem_sing(int Mdle, double Zbload[NPMAX + 1], int* verts);
void elem_load(int Mdle, double Zbload[NPMAX + 1]);

#endif // ELEM_LOAD_H