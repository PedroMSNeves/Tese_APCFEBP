#ifndef OPTIMIZE_H
#define OPTIMIZE_H

#include "../commons/cpmax.h"
#include "../module/data_structure1D.h"

void optimize(int Idec, int Nref, int Norder, double Aloc[NPMAX+1][NPMAX+1][2], double Xnodhp[2][2], double Zusolhp[2][MAXEQNS][NPMAX+1], double *Error_old, double *Rate, double *Error, int Nord[2]);

#endif // OPTIMIZE_H