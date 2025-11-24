#ifndef LOAD_CONTR_H
#define LOAD_CONTR_H

#include "../commons/cpmax.h"

// Inline function for load_contr
void load_contr(int Norder, double Xnod[2], double Xsub[2], double Zdbload[NPMAX+1], double *Dlength);

#endif // LOAD_CONTR_H