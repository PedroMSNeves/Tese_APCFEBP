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

#include "id.h"
#include "dependencies.h"

#include "compute_error.h"

double *_err, *_rnorm;

void innit_compute_error() {
    int threads = omp_get_max_threads();
    _err = (double *)malloc(threads * sizeof(double));
    if (_err == NULL) {
        printf("compute_error_innit: MEMORY FOR ERROR NOT ALLOCATED !!\n");
        exit(1);
    }
    _rnorm = (double *)malloc(threads * sizeof(double));
    if (_rnorm == NULL) {
        printf("compute_error_innit: MEMORY FOR NORM NOT ALLOCATED !!\n");
        exit(1);
    }
    for (int i = 0; i < threads; i++) {
        _err[i] = 0.0;
        _rnorm[i] = 0.0;
    }
}

void compact_error(double *Error, double *Rnorm) {
    for (int i = 0; i < omp_get_num_threads(); i++) {
        Error[0] += _err[i];
        Rnorm[0] += _rnorm[i];
        _err[i] = 0.0;
        _rnorm[i] = 0.0;
    }
}


void compute_error_extra_mem(element_refined *ELEMENTS) {
    int ch, end_chunk;

    end_chunk = base + min(1, rest);
    #pragma omp task depend(in: comp_err_deps[0][0]) depend(out: err_elem_deps[0][0])
    {
        for (int iel = 0; iel < end_chunk; iel++) {
            double xnod[2], zdof[MAXEQNS][NPMAX+1];
            double vshap[NPMAX+1], dvshap[NPMAX+1];
            double zsol[MAXEQNS], zdif[MAXEQNS];
            double zdsol[MAXEQNS], zddif[MAXEQNS];
            int verts[2];
            int norder, nrdof, nint, mdle0, mdle;
            double element_error, elem_norm, derror, dnorm, xi, wa, x, dxdxi, dxidx, aa, cc, weight;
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
                
                nodcor_extra_mem(xnod, verts); // Get vertex coordinates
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

            _err[id_thread] += element_error;
            _rnorm[id_thread] += elem_norm;
        }
    }

    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        int ch = chunk_id * base + min(chunk_id, rest);
        int end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: comp_err_deps[0][chunk_id-1], comp_err_deps[0][chunk_id]) depend(out: err_elem_deps[0][chunk_id])
        {
            for (int iel = ch; iel < end_chunk; iel++) {
                double xnod[2], zdof[MAXEQNS][NPMAX+1];
                double vshap[NPMAX+1], dvshap[NPMAX+1];
                double zsol[MAXEQNS], zdif[MAXEQNS];
                double zdsol[MAXEQNS], zddif[MAXEQNS];
                int verts[2];
                int norder, nrdof, nint, mdle0, mdle;
                double element_error, elem_norm, derror, dnorm, xi, wa, x, dxdxi, dxidx, aa, cc, weight;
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
                    
                    nodcor_extra_mem(xnod, verts); // Get vertex coordinates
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

                _err[id_thread] += element_error;
                _rnorm[id_thread] += elem_norm;
            }
        }
    }
}