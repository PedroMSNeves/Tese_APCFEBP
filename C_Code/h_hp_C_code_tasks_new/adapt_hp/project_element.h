#ifndef PROJECT_ELEMENT_H
#define PROJECT_ELEMENT_H

#include "../module/data_structure1D.h"
#include "../commons/cpmax.h"

void project_element(int Idec, int Norder, double Xnodhp[2][2], double Zusolhp[2][MAXEQNS][NPMAX + 1], int *Nref, int Nord[2], double *Rate, double *Error_old);

#endif // PROJECT_ELEMENT_H