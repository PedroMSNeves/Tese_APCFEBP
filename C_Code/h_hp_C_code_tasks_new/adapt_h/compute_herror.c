#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#include "../module/data_structure1D.h"
#include "../module/tree.h"
#include "../module/h_refinements.h"

#include "../commons/cint.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "../constr_util/history.h"
#include "../datstrs/findap.h"
#include "../datstrs/nodcor.h"
#include "../datstrs/solelm.h"

#include "../elem_util/shape1.h"

#include "compute_herror.h"

void compute_herror(double *Error, double *Rnorm) {
    int iprint = 0;
    TREE* tree;
    if (iprint == 1) {
        printf("compute_herror: DEBUGGING.......\n");
    }

    *Error = 0.0;
    *Rnorm = 0.0;
    tree = (TREE*) malloc(sizeof(TREE));
    for (int iel = 1; iel <= NR_ELEM; iel++) {
        int mdle0 = ELEMENTS_H[iel - 1].middle_node;
        double element_error = 0.0;
        double elem_norm = 0.0;

        for (int is = 1; is <= 2; is++) {
            int mdle = NODES[mdle0 - 1].sons[is - 1];
            history(mdle, tree);

            int norder;
            findap(mdle, &norder);

            double xnod[2];
            nodcor(mdle, xnod, tree);

            double zdof[MAXEQNS][NPMAX + 1];
            solelm(mdle, zdof, tree);

            double derror = 0.0;
            double dnorm = 0.0;

            int nint = norder + 1;
            int nrdof = norder + 1;

            for (int l = 1; l <= nint; l++) {
                double xi = XIGAUS1[l-1][nint-1];
                double wa = WAGAUS1[l-1][nint-1];

                double vshap[NPMAX + 1];
                double dvshap[NPMAX + 1];
                shape1(xi, norder, vshap, dvshap);

                double x = 0.0;
                double dxdxi = 0.0;
                for (int k = 1; k <= 2; k++) {
                    x += xnod[k-1] * vshap[k-1];
                    dxdxi += xnod[k-1] * dvshap[k-1];
                }
                double dxidx = 1.0 / dxdxi;

                double aa = dxidx * dxidx;
                double cc = 0.0;
                double weight = wa * dxdxi;

                double zdif[NREQNS];
                double zsol[NREQNS];
                double zddif[NREQNS];
                double zdsol[NREQNS];
                for (int ivar = 1; ivar <= NREQNS; ivar++) {
                    zdif[ivar-1] = ZERO;
                    zsol[ivar-1] = ZERO;
                    zddif[ivar-1] = ZERO;
                    zdsol[ivar-1] = ZERO;
                }
                for (int k = 1; k <= nrdof; k++) {
                    for (int ivar = 1; ivar <= NREQNS; ivar++) {
                        zdif[ivar-1] += (zdof[ivar-1][k-1] - zdof[NREQNS + ivar-1][k-1]) * vshap[k-1];
                        zsol[ivar-1] += zdof[ivar-1][k-1] * vshap[k-1];
                        zddif[ivar-1] += (zdof[ivar-1][k-1] - zdof[NREQNS + ivar-1][k-1]) * dvshap[k-1];
                        zdsol[ivar-1] += zdof[ivar-1][k-1] * dvshap[k-1];
                    }
                }

                for (int ivar = 1; ivar <= NREQNS; ivar++) {
                    derror += (aa * fabs(zddif[ivar-1]) * fabs(zddif[ivar-1]) + cc * fabs(zdif[ivar-1]) * fabs(zdif[ivar-1])) * weight;
                    dnorm += (aa * fabs(zdsol[ivar-1]) * fabs(zdsol[ivar-1]) + cc * fabs(zsol[ivar-1]) * fabs(zsol[ivar-1])) * weight;
                }

                if (iprint == 1) {
                    printf("compute_herror: derror, dnorm = %f, %f\n", derror, dnorm);
                    printf("compute_herror: l, zddif, weight = %d, %f %f, %f\n", l, zddif[0], zddif[1], weight);
                }
            }

            element_error += derror;
            elem_norm += dnorm;
        }

        ELEMENTS_H[iel - 1].error = element_error;
        *Error += element_error;
        *Rnorm += elem_norm;

        if (iprint == 1) {
            printf("compute_herror: mdle0, element_error, elem_norm = %d, %f, %f\n", mdle0, element_error, elem_norm);
        }
    }
    free(tree);
    tree = NULL;
}