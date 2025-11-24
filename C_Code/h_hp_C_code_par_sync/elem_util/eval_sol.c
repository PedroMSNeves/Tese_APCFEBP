#include <stdio.h>
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../module/data_structure1D.h"
#include "shape1.h"

#include "eval_sol.h"

void eval_sol(int Norder, double Xi, double Xnod[2], double Dof[MAXEQNS][10], double *Dxdxi, double *Val, double *Dval) {
    double vshap[10], dvshap[10], dvshdx[10];
    double dxidx;
    int nrdof, iprint = 0;

    if (iprint == 1) {
        printf("eval_sol: Norder = %d\n", Norder);
        printf("eval_sol: Dof = \n");
        for (int k = 0; k <= Norder; k++) {
            printf("%8.3f ", Dof[0][k]);
        }
        printf("\n");
    }

    // Determine the number of element dof
    nrdof = Norder + 1;

    // Evaluate derivatives and values of the shape functions at the point
    shape1(Xi, Norder, vshap, dvshap);

    // Determine the derivative of the physical coordinate wrt the master element coordinate
    *Dxdxi = 0.0;

    // Loop wrt geometry dof
    for (int k = 1; k <= 2; k++) {
        // Accumulate for the physical coordinate and its derivative wrt master element coordinate
        *Dxdxi += Xnod[k-1] * dvshap[k-1];
    }

    // Evaluate the inverse derivative
    dxidx = 1.0 / *Dxdxi;
    if (iprint == 1) {
        printf("eval_sol: Xi,Dxdxi,dxidx = %8.3f %8.3f %8.3f\n", Xi, *Dxdxi, dxidx);
    }

    // Evaluate derivatives of the shape functions wrt physical coordinate x
    for (int k = 1; k <= nrdof; k++) {
        dvshdx[k-1] = dvshap[k-1] * dxidx;
    }

    // Accumulate for the solution and its derivative
    *Val = 0.0;
    *Dval = 0.0;
    for (int k = 1; k <= nrdof; k++) {
        *Val += Dof[0][k-1] * vshap[k-1];
        *Dval += Dof[0][k-1] * dvshdx[k-1];
    }

    if (iprint == 1) {
        // Pause functionality is not directly translatable to C, so we use a placeholder
        printf("Press Enter to continue...");
        getchar();
    }
}