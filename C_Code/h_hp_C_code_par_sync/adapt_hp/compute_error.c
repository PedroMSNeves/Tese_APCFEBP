#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"

#include "../commons/cint.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "../constr_util/history.h"
#include "../datstrs/findap.h"
#include "../datstrs/nodcor.h"
#include "../datstrs/solelm.h"

#include "../elem_util/shape1.h"

#include "compute_error.h"

//double local_error = 0.0, local_norm = 0.0;

void compute_error_extra_mem(element_refined* ELEMENTS, double *Error, double *Rnorm) {
    double xnod[2], zdof[MAXEQNS][NPMAX+1];
    double vshap[NPMAX+1], dvshap[NPMAX+1];
    double zsol[MAXEQNS], zdif[MAXEQNS];
    double zdsol[MAXEQNS], zddif[MAXEQNS];
    int verts[2];
    int norder, nrdof, nint, mdle0, mdle;
    double element_error, elem_norm, derror, dnorm, xi, wa, x, dxdxi, dxidx, aa, cc, weight;
    //double local_error = 0.0, local_norm = 0.0;
    //int id = omp_get_thread_num();
    //TREE* tree;
    int iprint = 0;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("compute_error: DEBUGGING.......\n");
    }
    #endif
    /*#pragma omp single
    {
        *Error = 0.0;
        *Rnorm = 0.0;
    }*/
    
    //Tree[0] = (TREE *)malloc(sizeof(TREE));
    #pragma omp for schedule(dynamic) reduction(+:Error[:1], Rnorm[:1])
    for (int iel = 0; iel < NR_ELEM; iel++) {
        mdle0 = ELEMENTS[iel].middle_node;
        nrdof = ELEMENTS[iel].order + 2;

        /*ELEMENTS[iel].zusolhp = (double ***)malloc(2 * sizeof(double**));
        if (ELEMENTS[iel].zusolhp == NULL) {
            printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
            exit(1);
        }
        for (int i = 0; i < 2; i++) {
            ELEMENTS[iel].zusolhp[i] = (double **)malloc(NREQNS * sizeof(double*));
            if (ELEMENTS[iel].zusolhp[i] == NULL) {
                printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
                exit(1);
            }
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                ELEMENTS[iel].zusolhp[i][ivar] = (double *) malloc(nrdof * sizeof(double));
                if (ELEMENTS[iel].zusolhp[i][ivar] == NULL) {
                    printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
                    exit(1);
                }
            }
        }
        if (ELEMENTS[iel].zusolhp == NULL) {
            printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
            exit(1);
        }*/

        element_error = 0.0;
        elem_norm = 0.0;

        for (int is = 0; is < 2; is++) {
            mdle = NODES[mdle0-1].sons[is];
            /*for(int i = 0; i < 3; i++) {
                Tree[id]->ELEM_NODES[i] = 0;
            }
            history(mdle, Tree[id]);*/
            findap(mdle, &norder);

            if (ELEMENTS[iel].order + 1 != norder) {
                exit(1);
            }
            if (is == 0) {
                verts[0] = ELEMENTS[iel].vert[0];
                verts[1] = NODES[mdle0-1].sons[2];
            } else {
                verts[0] = NODES[mdle0-1].sons[2];
                verts[1] = ELEMENTS[iel].vert[1];
            }
            
            //nodcor(mdle, xnod, Tree[id]);
            nodcor_extra_mem(xnod, verts); // Get vertex coordinates
            //solelm(mdle, zdof, Tree[id]);
            solelm_extra_mem(mdle, zdof, verts); // Get solution dof

            for (int k = 0; k < 2; k++) {
                ELEMENTS[iel].xnodhp[is][k] = xnod[k];
            }
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < nrdof; j++) {
                    ELEMENTS[iel].zusolhp[is][ivar][j] = zdof[ivar][j];
                }
            }

            derror = 0.0;
            dnorm = 0.0;
            nint = norder + 1;
            nrdof = norder + 1;

            for (int l = 0; l < nint; l++) {
                xi = XIGAUS1[l][nint-1];
                wa = WAGAUS1[l][nint-1];
                shape1(xi, norder, vshap, dvshap);

                x = 0.0;
                dxdxi = 0.0;
                for (int k = 0; k < 2; k++) {
                    x += xnod[k] * vshap[k];
                    dxdxi += xnod[k] * dvshap[k];
                }
                dxidx = 1.0 / dxdxi;
                aa = dxidx * dxidx;
                cc = 0.0;
                weight = wa * dxdxi;

                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    zdif[ivar] = ZERO;
                    zsol[ivar] = ZERO;
                    zddif[ivar] = ZERO;
                    zdsol[ivar] = ZERO;
                }

                for (int k = 0; k < nrdof; k++) {
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        zdif[ivar] += (zdof[ivar][k] - zdof[NREQNS + ivar][k]) * vshap[k];
                        zsol[ivar] += zdof[ivar][k] * vshap[k];

                        zddif[ivar] += (zdof[ivar][k] - zdof[NREQNS + ivar][k]) * dvshap[k];
                        zdsol[ivar] += zdof[ivar][k] * dvshap[k];
                    }
                }

                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    derror += (aa * fabs(zddif[ivar]) * fabs(zddif[ivar]) + cc * fabs(zdif[ivar]) * fabs(zdif[ivar])) * weight;
                    dnorm += (aa * fabs(zdsol[ivar]) * fabs(zdsol[ivar]) + cc * fabs(zsol[ivar]) * fabs(zsol[ivar])) * weight;
                }
                #ifdef DEBUG
                if (iprint == 1) {
                    printf("compute_error: derror,dnorm = %f,%f\n", derror, dnorm);
                    printf("compute_error: l,zddif,weight = %d, %f, %f, %f\n", l+1, zddif[0], zddif[1], weight);
                }
                #endif
            }

            element_error += derror;
            elem_norm += dnorm;
        }

        ELEMENTS[iel].error = element_error;
        //local_error += element_error;
        //local_norm += elem_norm;
        Error[0] += element_error;
        Rnorm[0] += elem_norm;
        
        #if DEBUG
        if (iprint == 1) {
            printf("compute_error:mdle0,element_error,elem_norm= %d, %e, %e\n", mdle0, element_error, elem_norm);
        }
        #endif
    }

    /*#pragma omp single
    {
        *Error = local_error;
        *Rnorm = local_norm;
    }*/
    //free(Tree[0]);
    //Tree[0] = NULL;
}

#if 0
void compute_error(double *Error, double *Rnorm) {
    double xnod[2], zdof[MAXEQNS][NPMAX+1];
    double vshap[NPMAX+1], dvshap[NPMAX+1];
    double zsol[MAXEQNS], zdif[MAXEQNS];
    double zdsol[MAXEQNS], zddif[MAXEQNS];
    int norder, nrdof, nint, mdle0, mdle;
    double element_error, elem_norm, derror, dnorm, xi, wa, x, dxdxi, dxidx, aa, cc, weight;
    //double local_error = 0.0, local_norm = 0.0;
    int id = omp_get_thread_num();
    //TREE* tree;
    int iprint = 0;
    #ifdef DEBUG
    if (iprint == 1) {
        printf("compute_error: DEBUGGING.......\n");
    }
    #endif
    /*#pragma omp single
    {
        *Error = 0.0;
        *Rnorm = 0.0;
    }*/
    
    //Tree[0] = (TREE *)malloc(sizeof(TREE));
    #pragma omp for schedule(dynamic) reduction(+:Error[:1], Rnorm[:1])
    for (int iel = 0; iel < NR_ELEM; iel++) {
        mdle0 = ELEMENTS[iel].middle_node;
        nrdof = ELEMENTS[iel].order + 2;

        ELEMENTS[iel].zusolhp = (double ***)malloc(2 * sizeof(double**));
        if (ELEMENTS[iel].zusolhp == NULL) {
            printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
            exit(1);
        }
        for (int i = 0; i < 2; i++) {
            ELEMENTS[iel].zusolhp[i] = (double **)malloc(NREQNS * sizeof(double*));
            if (ELEMENTS[iel].zusolhp[i] == NULL) {
                printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
                exit(1);
            }
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                ELEMENTS[iel].zusolhp[i][ivar] = (double *) malloc(nrdof * sizeof(double));
                if (ELEMENTS[iel].zusolhp[i][ivar] == NULL) {
                    printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
                    exit(1);
                }
            }
        }
        if (ELEMENTS[iel].zusolhp == NULL) {
            printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
            exit(1);
        }

        element_error = 0.0;
        elem_norm = 0.0;

        for (int is = 0; is < 2; is++) {
            mdle = NODES[mdle0-1].sons[is];
            for(int i = 0; i < 3; i++) {
                Tree[id]->ELEM_NODES[i] = 0;
            }
            history(mdle, Tree[id]);
            findap(mdle, &norder);

            if (ELEMENTS[iel].order + 1 != norder) {
                exit(1);
            }

            nodcor(mdle, xnod, Tree[id]);
            solelm(mdle, zdof, Tree[id]);

            for (int k = 0; k < 2; k++) {
                ELEMENTS[iel].xnodhp[is][k] = xnod[k];
            }
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < nrdof; j++) {
                    ELEMENTS[iel].zusolhp[is][ivar][j] = zdof[ivar][j];
                }
            }

            derror = 0.0;
            dnorm = 0.0;
            nint = norder + 1;
            nrdof = norder + 1;

            for (int l = 0; l < nint; l++) {
                xi = XIGAUS1[l][nint-1];
                wa = WAGAUS1[l][nint-1];
                shape1(xi, norder, vshap, dvshap);

                x = 0.0;
                dxdxi = 0.0;
                for (int k = 0; k < 2; k++) {
                    x += xnod[k] * vshap[k];
                    dxdxi += xnod[k] * dvshap[k];
                }
                dxidx = 1.0 / dxdxi;
                aa = dxidx * dxidx;
                cc = 0.0;
                weight = wa * dxdxi;

                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    zdif[ivar] = ZERO;
                    zsol[ivar] = ZERO;
                    zddif[ivar] = ZERO;
                    zdsol[ivar] = ZERO;
                }

                for (int k = 0; k < nrdof; k++) {
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        zdif[ivar] += (zdof[ivar][k] - zdof[NREQNS + ivar][k]) * vshap[k];
                        zsol[ivar] += zdof[ivar][k] * vshap[k];

                        zddif[ivar] += (zdof[ivar][k] - zdof[NREQNS + ivar][k]) * dvshap[k];
                        zdsol[ivar] += zdof[ivar][k] * dvshap[k];
                    }
                }

                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    derror += (aa * fabs(zddif[ivar]) * fabs(zddif[ivar]) + cc * fabs(zdif[ivar]) * fabs(zdif[ivar])) * weight;
                    dnorm += (aa * fabs(zdsol[ivar]) * fabs(zdsol[ivar]) + cc * fabs(zsol[ivar]) * fabs(zsol[ivar])) * weight;
                }
                #ifdef DEBUG
                if (iprint == 1) {
                    printf("compute_error: derror,dnorm = %f,%f\n", derror, dnorm);
                    printf("compute_error: l,zddif,weight = %d, %f, %f, %f\n", l+1, zddif[0], zddif[1], weight);
                }
                #endif
            }

            element_error += derror;
            elem_norm += dnorm;
        }

        ELEMENTS[iel].error = element_error;
        //local_error += element_error;
        //local_norm += elem_norm;
        Error[0] += element_error;
        Rnorm[0] += elem_norm;
        
        #if DEBUG
        if (iprint == 1) {
            printf("compute_error:mdle0,element_error,elem_norm= %d, %e, %e\n", mdle0, element_error, elem_norm);
        }
        #endif
    }

    /*#pragma omp single
    {
        *Error = local_error;
        *Rnorm = local_norm;
    }*/
    //free(Tree[0]);
    //Tree[0] = NULL;
}
#endif