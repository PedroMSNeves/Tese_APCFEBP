#ifndef SOLELM_H
#define SOLELM_H

#include "../module/data_structure1D.h"
#include "../commons/cpmax.h"
#include "../module/tree.h"

void solelm_extra_mem(int Mdle, double Zdof[MAXEQNS][NPMAX + 1], int* verts);
void solelm(int Mdle, double Zdof[MAXEQNS][NPMAX + 1], TREE* tree);

#endif // SOLELM_H