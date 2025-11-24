#include <stdio.h>
#include <math.h>
#include "../commons/syscom.h"
#include "../utilities/pause.h"

#include "blas.h"

void decomp(int n, int na, double **a, int *ip, int *Iflag) {
    double pivmin = 1.0e30;
    *Iflag = 0;
    int inc = 1;

    for (int k = 1; k <= n; k++) {
        int imax = isamax(n-k+1, &a[k-1][k-1], inc);
        ip[k-1] = k + imax - 1;

        if (fabs(a[k-1][ip[k-1]-1]) <= 1.0e-10) {
            printf("K,PIVOT= %d %f\n", k, fabs(a[k-1][ip[k-1]-1]));
            pause(); // pause
        }

        pivmin = fmin(pivmin, fabs(a[k-1][ip[k-1]-1]));
        //printf( "PIVMIN= %f\n", pivmin);
        if (fabs(a[k-1][ip[k-1]-1]) != 0.0) {
            double c = a[k-1][ip[k-1]-1];
            a[k-1][ip[k-1]-1] = a[k-1][k-1];
            a[k-1][k-1] = c;
            c = 1.0 / c;

            sscal(n-k, c, &a[k-1][k], inc);

            for (int j = k + 1; j <= n; j++) {
                c = a[j-1][ip[k-1]-1];
                a[j-1][ip[k-1]-1] = a[j-1][k-1];
                a[j-1][k-1] = c;

                saxpy(n-k, -a[j-1][k-1], &a[k-1][k], inc, &a[j-1][k], inc);
            }
        } else {
            *Iflag = 1;
            return;
        }
    }

    // printf("PIVMIN= %f\n", pivmin);
}

void gauss2(int n, int na, double **a, int *ip, double *b, double *x) {
    int inc = 1;

    for (int k = 1; k <= n - 1; k++) {
        double c = b[ip[k-1]-1];
        b[ip[k-1]-1] = b[k-1];
        b[k-1] = c;
        saxpy(n - k, -b[k-1], &a[k-1][k], inc, &b[k], inc);
    }

    for (int j = n; j >= 1; j--) {
        x[j-1] = b[j-1] / a[j-1][j-1];
        saxpy(j-1, -x[j-1], &a[j-1][0], inc, b, inc);
    }
}


int isamax(int n, const double *sx, int Incx) {
    if (n <= 0 || Incx <= 0) return 0;

    int isamax = 1;
    double am = fabs(sx[0]);
    int jx = 1;

    for (int i = 1; i <= n; i++) {
        double bm = fabs(sx[jx-1]);
        if (am < bm) {
            am = bm;
            isamax = i;
        }
        jx += Incx;
    }

    return isamax;
}

void saxpy(int n, double sa, const double *sx, int Incx, double *sy, int Incy) {
    if (n <= 0 || sa == 0.0) return;

    int jx, jy;
    double sax;

    if (Incx < 0) goto L2;
    else if (Incx == 0) goto L3;
    else goto L4;

L2:
    if (Incy < 0) goto L5;
    else if (Incy == 0) goto L6;
    else goto L7;

L5: // Case 1,1
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1 + (n - 1) * (-Incx); jx >= 1; jx += Incx) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jy += Incy;
    }
    return;

L6: // Case 2,1
    sax = 0.0;
    for (jx = 1 + (n - 1) * (-Incx); jx >= 1; jx += Incx) {
        sax += sx[jx-1];
    }
    sy[0] = sy[0] + sa * sax;
    return;

L7:
    if (Incy - 1 <= 0) goto L10;
    else goto L11;

L10: // Case 3,1
    jx = 1 + (n - 1) * (-Incx);
    for (jy = 1; jy <= n; jy++) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jx += Incx;
    }
    return;

L11: // Case 4,1
    jx = 1 + (n - 1) * (-Incx);
    for (jy = 1; jy <= 1 + (n - 1) * Incy; jy += Incy) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jx += Incx;
    }
    return;

L3:
    if (Incy < 0) goto L14;
    else if (Incy == 0) goto L15;
    else goto L16;

L14: // Case 1,2
    sax = sa * sx[0];
    for (jy = 1 + (n - 1) * (-Incy); jy >= 1; jy += Incy) {
        sy[jy-1] = sy[jy-1] + sax;
    }
    return;

L15: // Case 2,2
    sy[0] = sy[0] + sa * sx[0] * n;
    return;

L16:
    if (Incy - 1 <= 0) goto L17;
    else goto L18;

L17: // Case 3,2
    sax = sa * sx[0];
    for (jy = 1; jy <= n; jy++) {
        sy[jy-1] = sy[jy-1] + sax;
    }
    return;

L18: // Case 4,2
    sax = sa * sx[0];
    for (jy = 1; jy <= 1 + (n - 1) * Incy; jy += Incy) {
        sy[jy-1] = sy[jy-1] + sax;
    }
    return;

L4:
    if (Incx - 1 <= 0) goto L21;
    else goto L22;

L21:
    if (Incy < 0) goto L23;
    else if (Incy == 0) goto L24;
    else goto L25;

L23: // Case 1,3
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1; jx <= n; jx++) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jy += Incy;
    }
    return;

L24: // Case 2,3
    sax = 0.0;
    for (jx = 1; jx <= n; jx++) {
        sax += sx[jx-1];
    }
    sy[0] = sy[0] + sa * sax;
    return;

L25:
    if (Incy - 1 <= 0) goto L28;
    else goto L29;

L28: // Case 3,3
    for (jx = 1; jx <= n; jx++) {
        sy[jx-1] = sy[jx-1] + sa * sx[jx-1];
    }
    return;

L29: // Case 4,3
    jy = 1;
    for (jx = 1; jx <= n; jx++) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jy += Incy;
    }
    return;

L22:
    if (Incy < 0) goto L32;
    else if (Incy == 0) goto L33;
    else goto L34;

L32: // Case 1,4
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jy += Incy;
    }
    return;

L33: // Case 2,4
    sax = 0.0;
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        sax += sx[jx-1];
    }
    sax = sax * sa;
    sy[0] = sy[0] + sax;
    return;

L34:
    if (Incy - 1 <= 0) goto L37;
    else goto L38;

L37: // Case 3,4
    jx = 1;
    for (jy = 1; jy <= n; jy++) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jx += Incx;
    }
    return;

L38: // Case 4,4
    jy = 1;
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        sy[jy-1] = sy[jy-1] + sa * sx[jx-1];
        jy += Incy;
    }
    return;
}

void scopy(int n, const double *sx, int Incx, double *sy, int Incy) {
    if (n <= 0) return;

    int jx, jy;

    if (Incx < 0) goto L2;
    else if (Incx == 0) goto L3;
    else goto L4;

L2:
    if (Incy < 0) goto L5;
    else if (Incy == 0) goto L6;
    else goto L7;

L5: // Case 1,1
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1 + (n - 1) * (-Incx); jx >= 1; jx += Incx) {
        sy[jy-1] = sx[jx-1];
        jy += Incy;
    }
    return;

L6: // Case 2,1
    sy[0] = sx[0];
    return;

L7:
    if (Incy - 1 <= 0) goto L10;
    else goto L11;

L10: // Case 3,1
    jx = 1 + (n - 1) * (-Incx);
    for (jy = 1; jy <= n; jy++) {
        sy[jy-1] = sx[jx-1];
        jx += Incx;
    }
    return;

L11: // Case 4,1
    jx = 1 + (n - 1) * (-Incx);
    for (jy = 1; jy <= 1 + (n - 1) * Incy; jy += Incy) {
        sy[jy-1] = sx[jx-1];
        jx += Incx;
    }
    return;

L3:
    if (Incy < 0) goto L14;
    else if (Incy == 0) goto L15;
    else goto L16;

L14: // Case 1,2
    for (jy = 1 + (n - 1) * (-Incy); jy >= 1; jy += Incy) {
        sy[jy-1] = sx[0];
    }
    return;

L15: // Case 2,2
    sy[0] = sx[0];
    return;

L16:
    if (Incy - 1 <= 0) goto L17;
    else goto L18;

L17: // Case 3,2
    for (jy = 1; jy <= n; jy++) {
        sy[jy-1] = sx[0];
    }
    return;

L18: // Case 4,2
    for (jy = 1; jy <= 1 + (n - 1) * Incy; jy += Incy) {
        sy[jy-1] = sx[0];
    }
    return;

L4:
    if (Incx - 1 <= 0) goto L21;
    else goto L22;

L21:
    if (Incy < 0) goto L23;
    else if (Incy == 0) goto L24;
    else goto L25;

L23: // Case 1,3
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1; jx <= n; jx++) {
        sy[jy-1] = sx[jx-1];
        jy += Incy;
    }
    return;

L24: // Case 2,3
    sy[0] = sx[n-1];
    return;

L25:
    if (Incy - 1 <= 0) goto L28;
    else goto L29;

L28: // Case 3,3
    for (jx = 1; jx <= n; jx++) {
        sy[jx-1] = sx[jx-1];
    }
    return;

L29: // Case 4,3
    jy = 1;
    for (jx = 1; jx <= n; jx++) {
        sy[jy-1] = sx[jx-1];
        jy += Incy;
    }
    return;

L22:
    if (Incy < 0) goto L32;
    else if (Incy == 0) goto L33;
    else goto L34;

L32: // Case 1,4
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        sy[jy-1] = sx[jx-1];
        jy += Incy;
    }
    return;

L33: // Case 2,4
    sy[0] = sx[1 + (n - 1) * Incx -1];
    return;

L34:
    if (Incy - 1 <= 0) goto L37;
    else goto L38;

L37: // Case 3,4
    jx = 1;
    for (jy = 1; jy <= n; jy++) {
        sy[jy-1] = sx[jx-1];
        jx += Incx;
    }
    return;

L38: // Case 4,4
    jy = 1;
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        sy[jy-1] = sx[jx-1];
        jy += Incy;
    }
    return;
}

double sdot1(int n, const double *sx, int incx, const double *sy, int incy) {
    double sdot1 = 0.0;
    int jx = 1, jy = 1;

    if (n <= 0) return 0.0;

    if (incx < 0) jx =1+(n-1)*(-incx);
    if (incy < 0) jy =1+(n-1)*(-incy);

    for (int i = 1; i <= n; i++) {
        sdot1 += sx[jx-1] * sy[jy-1];
        jx += incx;
        jy += incy;
    }

    return sdot1;
}

double snrm2(int n, const double *sx, int incx) {
    double sn = 0.0;

    if (n <= 0 || incx <= 0) return 0.0;

    for (int jx = 1; jx <= 1+(n-1)*incx; jx += incx) {
        sn += sx[jx-1] * sx[jx-1];
    }

    return sqrt(sn);
}

double snrm21(int n, const double *sx, int incx) {
    double sn = 0.0;
    int jx = 1;

    if (incx < 0) jx =1+(n - 1)*(-incx);

    for (int i = 1; i <= n; i++) {
        sn += sx[jx-1] * sx[jx-1];
        jx += incx;
    }

    return sqrt(sn);
}

void sscal(int n, double sa, double *sx, int incx) {
    if (n <= 0 || incx <= 0 || sa == 1.0) return;

    if (sa == 0.0) {
        for (int jx = 1; jx <= 1+(n-1)*incx; jx += incx) {
            sx[jx-1] = 0.0;
        }
        return;
    }

    if (sa == -1.0) {
        for (int jx = 1; jx <= 1+(n-1)*incx; jx += incx) {
            sx[jx-1] = -sx[jx-1];
        }
        return;
    }

    for (int jx = 1; jx <= 1+(n-1)*incx; jx += incx) {
        sx[jx-1] = sa * sx[jx-1];
    }
}


void sswap(int n, double *sx, int Incx, double *sy, int Incy) {
    if (n <= 0) return;

    double c;
    int jx, jy;

    if (Incx < 0) goto L2;
    else if (Incx == 0) goto L3;
    else goto L4;

L2:
    if (Incy < 0) goto L5;
    else if (Incy == 0) goto L6;
    else goto L7;

L5: // Case 1,1
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1 + (n - 1) * (-Incx); jx >= 1; jx += Incx) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jy += Incy;
    }
    return;

L6: // Case 2,1
    for (jx = 1 + (n - 1) * (-Incx); jx >= 1; jx += Incx) {
        c = sy[0];
        sy[0] = sx[jx-1];
        sx[jx-1] = c;
    }
    return;

L7:
    if (Incy - 1 <= 0) goto L10;
    else goto L11;

L10: // Case 3,1
    jx = 1 + (n - 1) * (-Incx);
    for (jy = 1; jy <= n; jy++) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jx += Incx;
    }
    return;

L11: // Case 4,1
    jx = 1 + (n - 1) * (-Incx);
    for (jy = 1; jy <= 1 + (n - 1) * Incy; jy += Incy) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jx += Incx;
    }
    return;

L3:
    if (Incy < 0) goto L14;
    else if (Incy == 0) goto L15;
    else goto L16;

L14: // Case 1,2
    for (jy = 1 + (n - 1) * (-Incy); jy >= 1; jy += Incy) {
        c = sy[jy-1];
        sy[jy-1] = sx[0];
        sx[0] = c;
    }
    return;

L15: // Case 2,2
    if (n - (n / 2) * 2 <= 0) return; // If n is odd
    c = sy[0];
    sy[0] = sx[0];
    sx[0] = c;
    return;

L16:
    if (Incy - 1 <= 0) goto L17;
    else goto L18;

L17: // Case 3,2
    for (jy = 1; jy <= n; jy++) {
        c = sy[jy-1];
        sy[jy-1] = sx[0];
        sx[0] = c;
    }
    return;

L18: // Case 4,2
    for (jy = 1; jy <= 1 + (n - 1) * Incy; jy += Incy) {
        c = sy[jy-1];
        sy[jy-1] = sx[0];
        sx[0] = c;
    }
    return;

L4:
    if (Incx - 1 <= 0) goto L21;
    else goto L22;

L21:
    if (Incy < 0) goto L23;
    else if (Incy == 0) goto L24;
    else goto L25;

L23: // Case 1,3
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1; jx <= n; jx++) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jy += Incy;
    }
    return;

L24: // Case 2,3
    for (jx = 1; jx <= n; jx++) {
        c = sy[0];
        sy[0] = sx[jx-1];
        sx[jx-1] = c;
    }
    return;

L25:
    if (Incy - 1 <= 0) goto L28;
    else goto L29;

L28: // Case 3,3
    for (jx = 1; jx <= n; jx++) {
        c = sy[jx-1];
        sy[jx-1] = sx[jx-1];
        sx[jx-1] = c;
    }
    return;

L29: // Case 4,3
    jy = 1;
    for (jx = 1; jx <= n; jx++) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jy += Incy;
    }
    return;

L22:
    if (Incy < 0) goto L32;
    else if (Incy == 0) goto L33;
    else goto L34;

L32: // Case 1,4
    jy = 1 + (n - 1) * (-Incy);
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jy += Incy;
    }
    return;

L33: // Case 2,4
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        c = sy[0];
        sy[0] = sx[jx-1];
        sx[jx-1] = c;
    }
    return;

L34:
    if (Incy - 1 <= 0) goto L37;
    else goto L38;

L37: // Case 3,4
    jx = 1;
    for (jy = 1; jy <= n; jy++) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jx += Incx;
    }
    return;

L38: // Case 4,4
    jy = 1;
    for (jx = 1; jx <= 1 + (n - 1) * Incx; jx += Incx) {
        c = sy[jy-1];
        sy[jy-1] = sx[jx-1];
        sx[jx-1] = c;
        jy += Incy;
    }
    return;
}