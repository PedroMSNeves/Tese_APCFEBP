#ifndef BREAK_MDLE_H
#define BREAK_MDLE_H

#include "../module/data_structure1D.h"
#include "../commons/cpmax.h"

void break_mdle_reduct(int Mdle, int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1], int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS);
void break_mdle(int Mdle, int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1]);

#endif // BREAK_MDLE_H