#include <stdio.h>
#include "../commons/syscom.h"

#include "shape1.h"

void shape1(double Xi, int Norder, double Vshap[10], double Dvshap[10]) {
    const double rzero = 0.0;
    const double one = 1.0;
    const double half = 0.5;

    // Check data
    if (Xi < rzero || Xi > one) {
        printf("shape1:  WARNING !!  Xi = %f\n", Xi);
    }

    double xi1 = one - Xi;

    // k=1
    Vshap[0] = xi1;
    Dvshap[0] = -one;

    // k=2
    Vshap[1] = Xi;
    Dvshap[1] = one;

    if (Norder >= 2) {
        int k = 3;
        Vshap[k-1] = xi1 * Xi;
        Dvshap[k-1] = -Xi + xi1;
        if (Norder >= 3) {
            double aux = Xi - half;
            for (int j = 3; j <= Norder; j++) {
                k++;
                Vshap[k-1] = Vshap[k - 2] * aux;
                Dvshap[k-1] = Dvshap[k - 2] * aux + Vshap[k - 2];
            }
        }
    }
}