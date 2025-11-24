#ifndef NODCOR_H
#define NODCOR_H

#include "../module/tree.h"

void nodcor_extra_mem(double Xnod[2], int* verts);
void nodcor(int Mdle, double Xnod[2], TREE* tree);

#endif // NODCOR_H