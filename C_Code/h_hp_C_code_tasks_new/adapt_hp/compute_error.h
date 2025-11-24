#ifndef COMPUTE_ERROR_H
#define COMPUTE_ERROR_H

void innit_compute_error();
void compact_error(double *Error, double *Rnorm);
void compute_error_extra_mem(element_refined *ELEMENTS);

#endif // COMPUTE_ERROR_H