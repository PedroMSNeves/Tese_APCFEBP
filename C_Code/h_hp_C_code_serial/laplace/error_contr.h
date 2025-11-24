#ifndef ERROR_CONTR_H
#define ERROR_CONTR_H

#include "../module/data_structure1D.h"
#include "../commons/cpmax.h"

// Inline function for error_contr
void error_contr(int Norder, double Xnod[2], double Zdof[MAXEQNS][NPMAX+1], double Xsub[2], double *Derror, double *Dnorm, double *Dlength);

#endif // ERROR_CONTR_H