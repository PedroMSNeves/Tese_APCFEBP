#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#include "../module/control.h"
#include "../module/tree.h"
#include "../module/data_structure1D.h"

#include "../commons/syscom.h"
#include "../commons/cint.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "../constr_util/history.h"
#include "../datstrs/findap.h"
#include "../datstrs/nodcor.h"
#include "../elem_util/shape1.h"
#include "../data/getf.h"
#include "../data/getd.h"
#include "../data/getg.h"
#include "../data/getc.h"
#include "../data/getmat.h"
#include "elem_load.h"
#include "../utilities/pause.h"

#include "elem.h"

void elem_extra_mem(int Mdle, int Maxdof, double **Zaloc, double *Zbloc, int* verts, int position) { //Zaloc[Maxdof][Maxdof], Zbloc[Maxdof]
    int iprint = 0;
    int norder, nrdof, nint;
    double xnod[2], vshap[NPMAX+1], dvshap[NPMAX+1], ibc[2], zbloc_new[NPMAX+1];
    double xi, wa, x, dxdxi, dxidx, zfrhs, za_coef, zb_coef, zc_coef, weight;
    double zval, zgrhs, zbeta, xp, rn;
    //int id = omp_get_thread_num();
    //TREE* tree;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("elem: DEBUGGING FOR Mdle = %d\n", Mdle);
    }
    #endif
    //tree = (TREE *)malloc(sizeof(TREE));
    // Determine nodal connectivities
    /*for(int i = 0; i < 3; i++) {
        Tree[id]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id]);*/

    // Determine order of approximation for the element
    findap(Mdle, &norder);

    // Determine the number of element dof
    nrdof = norder + 1;

    // Determine nodes coordinates
    //nodcor(Mdle, xnod, Tree[id]);
    nodcor_extra_mem(xnod, verts); // Use the extra memory version

    // Initiate element matrices with zeros~
    for (int i = 1; i <= Maxdof; i++) {
        Zbloc[i-1] = 0.0;
        for (int j = 1; j <= Maxdof; j++) {
            Zaloc[i-1][j-1] = 0.0;
        }
    }

    // Number of integration points
    nint = norder + 1;

    // Loop through integration points
    for (int l = 1; l <= nint; l++) {
        // Use Gaussian integration
        xi = XIGAUS1[l-1][nint-1];
        wa = WAGAUS1[l-1][nint-1];

        // Evaluate derivatives and values of the shape functions at the point
        shape1(xi, norder, vshap, dvshap);

        // Determine physical coordinate and the derivative of the physical coordinate wrt the master element coordinate
        x = 0.0;
        dxdxi = 0.0;

        // Loop wrt geometry dof
        for (int k = 1; k <= 2; k++) {
            // Accumulate for the physical coordinate and its derivative wrt master element coordinate
            x += xnod[k-1] * vshap[k-1];
            dxdxi += xnod[k-1] * dvshap[k-1];
        }

        // Evaluate the inverse derivative
        dxidx = 1.0 / dxdxi;
        if (iprint == 1) {
            printf("elem: l,xi,x,dxdxi,dxidx = %d %f %f %f %f\n", l, xi, x, dxdxi, dxidx);
        }

        // Get the source term
        getf(x, &zfrhs);

        // Get coefficients of the differential operator
        double a;
        getmat(x, &za_coef, &a, &zb_coef, &zc_coef);

        // Total weight
        weight = dxdxi * wa;

        // First loop through dofs
        for (int k1 = 1; k1 <= nrdof; k1++) {
            // Accumulate for the load vector
            if(!INT_FLAG) Zbloc[k1-1] += zfrhs * vshap[k1-1] * weight; // Use the if only when INT_FLAG is not set

            // Second loop through dofs
            for (int k2 = 1; k2 <= nrdof; k2++) {
                // Accumulate for the stiffness matrix
                Zaloc[k1-1][k2-1] += (za_coef * dvshap[k2-1] * dvshap[k1-1] * (dxidx * dxidx)
                                    + zb_coef * dvshap[k2-1] * vshap[k1-1] * dxidx
                                    + zc_coef * vshap[k2-1] * vshap[k1-1]) * weight;
            }
        }
    }

    if (INT_FLAG == 1) {
        // Use adaptive integration to calculate the load vector
        //elem_load(Mdle, zbloc_new);
        if (position) elem_load_extra_mem_sing(Mdle, zbloc_new, verts);
        else elem_load_extra_mem(Mdle, zbloc_new, verts);
        //memcpy(Zbloc, zbloc_new, nrdof * sizeof(double));
        for (int i = 0; i < nrdof; i++) {
            Zbloc[i] = zbloc_new[i];
        }
    }

    // Print the element matrices
    if (iprint == 2) {
        printf("elem: Zbloc AND Zaloc BEFORE BC MODIFICATION\n");
        for (int i = 1; i <= nrdof; i++) {
            printf("%f ", Zbloc[i-1]);
            for (int j = 1; j <= nrdof; j++) {
                printf("%f ", Zaloc[i-1][j-1]);
            }
            printf("\n");
        }
        pause();
    }
    // Decode element boundary flags
    for (int i = 1; i <= 2; i++) {
        int nod = verts[i-1]; //Tree[id]->ELEM_NODES[i-1];
        ibc[i-1] = NVERS[nod-1].bcond;
    }
    // Loop through element endpoints
    for (int iend = 1; iend <= 2; iend++) {
        // Dirichlet BC
        if (ibc[iend-1] == 1) {
            if (iend == 1) {
                // The boundary value is...
                getd(xnod[0], &zval);
                Zaloc[0][0] = 1.0;
                for (int j = 2; j <= nrdof; j++) {
                    Zaloc[0][j-1] = ZERO;
                }
                Zbloc[0] = zval;
                for (int k = 2; k <= nrdof; k++) {
                    Zbloc[k-1] -= Zaloc[k-1][0] * zval;
                }
                for (int k = 2; k <= nrdof; k++) {
                    Zaloc[k-1][0] = ZERO;
                }
            } else if (iend == 2) {
                // The boundary value is...
                getd(xnod[1], &zval);
                for (int k = 1; k <= nrdof; k++) {
                    Zbloc[k-1] -= Zaloc[k-1][1] * zval;
                }
                Zbloc[1] = zval;
                for (int j = 1; j <= nrdof; j++) {
                    Zaloc[1][j-1] = ZERO;
                }
                for (int i = 1; i <= nrdof; i++) {
                    Zaloc[i-1][1] = ZERO;
                }
                Zaloc[1][1] = 1.0;
            }
        }
        // Neumann BC
        else if (ibc[iend-1] == 2) {
            if (iend == 1) {
                xi = 0.0;
                rn = -1.0;
                xp = xnod[0];
            } else {
                xi = 1.0;
                rn = 1.0;
                xp = xnod[1];
            }
            // Get Neumann data
            getg(xp, rn, 2, &zgrhs);
            if (iend == 1) {
                Zbloc[0] += zgrhs;
            } else {
                Zbloc[1] += zgrhs;
            }
        }
        // Cauchy BC
        else if (ibc[iend-1] == 3) {
            if (iend == 1) {
                xi = 0.0;
                rn = -1.0;
                xp = xnod[0];
            } else {
                xi = 1.0;
                rn = 1.0;
                xp = xnod[1];
            }
            // Get the Cauchy material data
            getco(xp, &zbeta);
            // Get Cauchy load data
            getg(xp, rn, 3, &zgrhs);
            if (iend == 1) {
                Zaloc[0][0] += zbeta;
                Zbloc[0] += zgrhs;
            } else {
                Zaloc[1][1] += zbeta;
                Zbloc[1] += zgrhs;
            }
        }
    }

    if (iprint == 2) {
        printf("elem: Zbloc AND Zaloc AFTER BC MODIFICATION\n");
        for (int i = 0; i < Maxdof; i++) {
            printf("%f ", Zbloc[i]);
            for (int j = 0; j < Maxdof; j++) {
                printf("%f ", Zaloc[i][j]);
            }
            printf("\n");
        }
        pause();
    }
    //free(tree);
    //tree = NULL;
}

void elem(int Mdle, int Maxdof, double **Zaloc, double *Zbloc) { //Zaloc[Maxdof][Maxdof], Zbloc[Maxdof]
    int iprint = 0;
    int norder, nrdof, nint;
    double xnod[2], vshap[NPMAX+1], dvshap[NPMAX+1], ibc[2], zbloc_new[NPMAX+1];
    double xi, wa, x, dxdxi, dxidx, zfrhs, za_coef, zb_coef, zc_coef, weight;
    double zval, zgrhs, zbeta, xp, rn;
    int id = omp_get_thread_num();
    //TREE* tree;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("elem: DEBUGGING FOR Mdle = %d\n", Mdle);
    }
    #endif
    //tree = (TREE *)malloc(sizeof(TREE));
    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree[id]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id]);

    // Determine order of approximation for the element
    findap(Mdle, &norder);

    // Determine the number of element dof
    nrdof = norder + 1;

    // Determine nodes coordinates
    nodcor(Mdle, xnod, Tree[id]);

    // Initiate element matrices with zeros~
    for (int i = 1; i <= Maxdof; i++) {
        Zbloc[i-1] = 0.0;
        for (int j = 1; j <= Maxdof; j++) {
            Zaloc[i-1][j-1] = 0.0;
        }
    }

    // Number of integration points
    nint = norder + 1;

    // Loop through integration points
    for (int l = 1; l <= nint; l++) {
        // Use Gaussian integration
        xi = XIGAUS1[l-1][nint-1];
        wa = WAGAUS1[l-1][nint-1];

        // Evaluate derivatives and values of the shape functions at the point
        shape1(xi, norder, vshap, dvshap);

        // Determine physical coordinate and the derivative of the physical coordinate wrt the master element coordinate
        x = 0.0;
        dxdxi = 0.0;

        // Loop wrt geometry dof
        for (int k = 1; k <= 2; k++) {
            // Accumulate for the physical coordinate and its derivative wrt master element coordinate
            x += xnod[k-1] * vshap[k-1];
            dxdxi += xnod[k-1] * dvshap[k-1];
        }

        // Evaluate the inverse derivative
        dxidx = 1.0 / dxdxi;
        if (iprint == 1) {
            printf("elem: l,xi,x,dxdxi,dxidx = %d %f %f %f %f\n", l, xi, x, dxdxi, dxidx);
        }

        // Get the source term
        getf(x, &zfrhs);

        // Get coefficients of the differential operator
        double a;
        getmat(x, &za_coef, &a, &zb_coef, &zc_coef);

        // Total weight
        weight = dxdxi * wa;

        // First loop through dofs
        for (int k1 = 1; k1 <= nrdof; k1++) {
            // Accumulate for the load vector
            if(!INT_FLAG) Zbloc[k1-1] += zfrhs * vshap[k1-1] * weight; // Use the if only when INT_FLAG is not set

            // Second loop through dofs
            for (int k2 = 1; k2 <= nrdof; k2++) {
                // Accumulate for the stiffness matrix
                Zaloc[k1-1][k2-1] += (za_coef * dvshap[k2-1] * dvshap[k1-1] * (dxidx * dxidx)
                                    + zb_coef * dvshap[k2-1] * vshap[k1-1] * dxidx
                                    + zc_coef * vshap[k2-1] * vshap[k1-1]) * weight;
            }
        }
    }

    if (INT_FLAG == 1) {
        // Use adaptive integration to calculate the load vector
        elem_load(Mdle, zbloc_new);
        //memcpy(Zbloc, zbloc_new, nrdof * sizeof(double));
        for (int i = 0; i < nrdof; i++) {
            Zbloc[i] = zbloc_new[i];
        }
    }

    // Print the element matrices
    if (iprint == 2) {
        printf("elem: Zbloc AND Zaloc BEFORE BC MODIFICATION\n");
        for (int i = 1; i <= nrdof; i++) {
            printf("%f ", Zbloc[i-1]);
            for (int j = 1; j <= nrdof; j++) {
                printf("%f ", Zaloc[i-1][j-1]);
            }
            printf("\n");
        }
        pause();
    }
    // Decode element boundary flags
    for (int i = 1; i <= 2; i++) {
        int nod = Tree[id]->ELEM_NODES[i-1];
        ibc[i-1] = NVERS[nod-1].bcond;
    }
    // Loop through element endpoints
    for (int iend = 1; iend <= 2; iend++) {
        // Dirichlet BC
        if (ibc[iend-1] == 1) {
            if (iend == 1) {
                // The boundary value is...
                getd(xnod[0], &zval);
                Zaloc[0][0] = 1.0;
                for (int j = 2; j <= nrdof; j++) {
                    Zaloc[0][j-1] = ZERO;
                }
                Zbloc[0] = zval;
                for (int k = 2; k <= nrdof; k++) {
                    Zbloc[k-1] -= Zaloc[k-1][0] * zval;
                }
                for (int k = 2; k <= nrdof; k++) {
                    Zaloc[k-1][0] = ZERO;
                }
            } else if (iend == 2) {
                // The boundary value is...
                getd(xnod[1], &zval);
                for (int k = 1; k <= nrdof; k++) {
                    Zbloc[k-1] -= Zaloc[k-1][1] * zval;
                }
                Zbloc[1] = zval;
                for (int j = 1; j <= nrdof; j++) {
                    Zaloc[1][j-1] = ZERO;
                }
                for (int i = 1; i <= nrdof; i++) {
                    Zaloc[i-1][1] = ZERO;
                }
                Zaloc[1][1] = 1.0;
            }
        }
        // Neumann BC
        else if (ibc[iend-1] == 2) {
            if (iend == 1) {
                xi = 0.0;
                rn = -1.0;
                xp = xnod[0];
            } else {
                xi = 1.0;
                rn = 1.0;
                xp = xnod[1];
            }
            // Get Neumann data
            getg(xp, rn, 2, &zgrhs);
            if (iend == 1) {
                Zbloc[0] += zgrhs;
            } else {
                Zbloc[1] += zgrhs;
            }
        }
        // Cauchy BC
        else if (ibc[iend-1] == 3) {
            if (iend == 1) {
                xi = 0.0;
                rn = -1.0;
                xp = xnod[0];
            } else {
                xi = 1.0;
                rn = 1.0;
                xp = xnod[1];
            }
            // Get the Cauchy material data
            getco(xp, &zbeta);
            // Get Cauchy load data
            getg(xp, rn, 3, &zgrhs);
            if (iend == 1) {
                Zaloc[0][0] += zbeta;
                Zbloc[0] += zgrhs;
            } else {
                Zaloc[1][1] += zbeta;
                Zbloc[1] += zgrhs;
            }
        }
    }

    if (iprint == 2) {
        printf("elem: Zbloc AND Zaloc AFTER BC MODIFICATION\n");
        for (int i = 0; i < Maxdof; i++) {
            printf("%f ", Zbloc[i]);
            for (int j = 0; j < Maxdof; j++) {
                printf("%f ", Zaloc[i][j]);
            }
            printf("\n");
        }
        pause();
    }
    //free(tree);
    //tree = NULL;
}