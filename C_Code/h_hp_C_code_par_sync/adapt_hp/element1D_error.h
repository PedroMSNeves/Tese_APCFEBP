#ifndef ELEMENT1D_ERROR_H
#define ELEMENT1D_ERROR_H

#include "../commons/cpmax.h"
#include "../module/data_structure1D.h"

void element1D_error(int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1], double *Derror);

#endif // ELEMENT1D_ERROR_H