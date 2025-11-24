#include <stdio.h>
#include <math.h>
#include "../commons/syscom.h"
#include "../commons/cint.h"
#include "../commons/cinout.h"
#include "../module/data_structure1D.h"
#include "../datstrs/findap.h"
#include "../datstrs/nodcor.h"
#include "../datstrs/solelm.h"
#include "../constr_util/history.h"
#include "../data/exact.h"
#include "shape1.h"

#include "comp_error.h"

void comp_error(int Nel, double *Error) {
    int iprint = 0;
    int is, nson, norder, nrdofl, nint, l, k;
    double xnod[2], vshap[10], dvshap[10], dvshdx[10], dof[MAXEQNS][10];
    double xi, wa, x, dxdxi, dxidx, weight, usol1, dsol1, dsol2, uexact, dexact, void_ptr;
    int id = omp_get_thread_num();
    //TREE* tree;
    *Error = 0.0;
    //tree = (TREE *)malloc(sizeof(TREE));

    for (is = 1; is <= 2; is++) {
        nson = NODES[Nel-1].sons[is-1]; // changed from fortran (nson = ELEMS(Nel)%sons(is)) which is impossibel

        // Determine nodal connectivities
        for(int i = 0; i < 3; i++) {
            Tree[id]->ELEM_NODES[i] = 0;
        }
        history(nson, Tree[id]);

        findap(nson, &norder);
        nrdofl = norder + 1;

        nodcor(nson, xnod, Tree[id]);

        solelm(nson, dof, Tree[id]);

        nint = norder + 1;

        for (l = 1; l <= nint; l++) {
            xi = XIGAUS1[l-1][nint-1];
            wa = WAGAUS1[l-1][nint-1];

            shape1(xi, norder, vshap, dvshap);

            x = 0.0;
            dxdxi = 0.0;

            for (k = 1; k <= 2; k++) {
                x += xnod[k-1] * vshap[k-1];
                dxdxi += xnod[k-1] * dvshap[k-1];
            }

            dxidx = 1.0 / dxdxi;

            for (k = 1; k <= nrdofl; k++) {
                dvshdx[k-1] = dvshap[k-1] * dxidx;
            }

            weight = dxdxi * wa;

            usol1 = 0.0;
            dsol1 = 0.0;
            dsol2 = 0.0;

            for (k = 1; k <= nrdofl; k++) {
                usol1 += vshap[k-1] * dof[0][k-1];
                dsol1 += dvshdx[k-1] * dof[0][k-1];
                dsol2 += dvshdx[k-1] * dof[1][k-1];
            }

            exact(x, &uexact, &dexact, &void_ptr);

            if (iprint == 1) {
                printf("comp_error: Nel,is,l = %d,%d,%d\n", Nel, is, l);
                printf("comp_error: usol1,uexact, dsol1,dexact,dsol2 = %12.5e, %12.5e, %12.5e, %12.5e, %12.5e\n",
                       usol1, uexact, dsol1, dexact, dsol2);
            }

            //*Error += pow(dsol2 - dsol1, 2) * weight;
            *Error += (dsol2 - dsol1) * (dsol2 - dsol1) * weight;
        }
    }

    *Error = sqrt(*Error);
    //free(tree);
    //tree = NULL;
    if (iprint == 1) {
        printf("comp_error: Error,norder = %12.5e, %d\n", *Error, norder);
    }
}