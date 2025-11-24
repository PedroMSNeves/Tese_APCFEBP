#ifndef EVAL_SOL_H
#define EVAL_SOL_H

#include "../module/data_structure1D.h"

void eval_sol(int Norder, double Xi, double Xnod[2], double Dof[MAXEQNS][10], double *Dxdxi, double *Val, double *Dval);

#endif // EVAL_SOL_H