#ifndef BLAS_H
#define BLAS_H

void decomp(int n, int na, double **a, int *ip, int *Iflag);

void gauss2(int n, int na, double **a, int *ip, double *b, double *x);

int isamax(int n, const double *sx, int Incx);

void saxpy(int n, double sa, const double *sx, int Incx, double *sy, int Incy);

void scopy(int n, const double *sx, int Incx, double *sy, int Incy);

double sdot1(int n, const double *sx, int incx, const double *sy, int incy);

double snrm2(int n, const double *sx, int incx);

double snrm21(int n, const double *sx, int incx);

void sscal(int n, double sa, double *sx, int incx);

void sswap(int n, double *sx, int Incx, double *sy, int Incy);

#endif // BLAS_H