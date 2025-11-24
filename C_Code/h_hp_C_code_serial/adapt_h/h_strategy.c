#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../module/control.h"
#include "../module/data_structure1D.h"
#include "../module/h_refinements.h"
#include "../module/tree.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "../datstrs/nelcon.h"
#include "../solver1/solve1.h"
#include "../SOLVER/solver.h"
#include "../laplace/elem_error.h"
#include "../meshmods/break.h"
#include "../meshmods/cluster_mdle.h"
#include "compute_herror.h"
#include "../utilities/pause.h"

#include "h_strategy.h"

void h_strategy(int Iter, double Tol, int *Idec) {
    int iprint = 0;

    // Step 0: save info about the current mesh
    ELEMENTS_H = (element_h_refined *)malloc(NRELES * sizeof(element_h_refined));
    if (ELEMENTS_H == NULL) {
        printf("h_strategy: MEMORY NOT ALLOCATED !!\n");
        exit(1);
    }
    NR_ELEM = NRELES;
    int mdle = 0;
    for (int iel = 1; iel <= NRELES; iel++) {
        nelcon(mdle, &mdle);
        ELEMENTS_H[iel - 1].middle_node = mdle;
    }

    // Step 1: solve the problem on the current mesh
    if (iprint == 1) {
        printf("NPVERS = %d\n", NPVERS);
        printf("NPNODS = %d\n", NPNODS);
        printf("NRVERS = %d\n", NRVERS);
        printf("NRNODS = %d\n", NRNODS);
        printf("NRELES = %d\n", NRELES);
    }
    //solver_extra_mem();

    // Step 2: calculate the norm and the error of the solution
    double error_exact = 0.0;
    double rnorm_exact = 0.0;
    double relative_exact_error = -1;
    if (NEXACT == 1) {
        for (int iel = 1; iel <= NR_ELEM; iel++) {
            mdle = ELEMENTS_H[iel - 1].middle_node;
            double derror, dnorm;
            elem_error(mdle, &derror, &dnorm);
            if (iprint == 1) {
                printf("h_strategy: iel,mdle,derror,dnorm = %d %d %e %e\n", iel, mdle, derror, dnorm);
            }
            error_exact += derror;
            rnorm_exact += dnorm;
        }
        if (iprint == 1) {
            printf("h_strategy: error_exact,rnorm_exact = %f %f\n", error_exact, rnorm_exact);
        }
        relative_exact_error = sqrt(error_exact / rnorm_exact);
    }

    printf("*************************************************\n");
    printf("h_strategy: ITERATION %d\n", Iter);
    if (NEXACT == 1) {
        printf("        NRDOFS = %d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %10.5f\n", NRDOFS, relative_exact_error * 100.0);
        fprintf(NRESULT, "%f %f\n", (float)NRDOFS, relative_exact_error);
        fprintf(NOUT, "%f %f\n", (float)NRDOFS, relative_exact_error*100.0);
    }
    if (iprint == 1) pause();

    // Step 3: Perform global h-refinement and estimate the error
    int nrdofs_old = NRDOFS;
    int nr_elem_to_refine = NRELES;
    for (int iel = 1; iel <= nr_elem_to_refine; iel++) {
        mdle = ELEMENTS_H[iel - 1].middle_node;
        break_el(mdle);
    }

    // Save current dof by shifting them to the second position
    for (int nod = 1; nod <= NRVERS; nod++) {
        for (int ivar = 1; ivar <= NREQNS; ivar++) {
            NVERS[nod - 1].zdofs[NREQNS + ivar - 1] = NVERS[nod - 1].zdofs[ivar - 1];
        }
    }

    for (int nod = 1; nod <= NRNODS; nod++) {
        int ndof = NODES[nod - 1].order - 1;
        if (ndof > 0) {
            for (int ivar = 1; ivar <= NREQNS; ivar++) {
                for (int j = 1; j <= ndof; j++) {
                    NODES[nod - 1].zdofs[NREQNS + ivar - 1][j-1] = NODES[nod - 1].zdofs[ivar - 1][j-1];
                }
            }
        }
    }

    // Solve the global problem on the h-refined mesh
    if (iprint == 1) {
        printf("NPVERS = %d\n", NPVERS);
        printf("NPNODS = %d\n", NPNODS);
        printf("NRVERS = %d\n", NRVERS);
        printf("NRNODS = %d\n", NRNODS);
        printf("NRELES = %d\n", NRELES);
    }
    //solver_extra_mem();

    // Compute the norm of the difference between the two solutions that serves as an error estimate
    double error_est, rnorm;
    compute_herror(&error_est, &rnorm);
    if (iprint == 1) {
        printf("h_strategy: error_est,rnorm = %f %f\n", error_est, rnorm);
    }

    // Compute the relative error
    double err = sqrt(error_est / rnorm);
    printf("        NRDOFS = %d ERROR ESTIMATE IN PERCENT OF NORM = %8.3f\n", nrdofs_old, err * 100.0);
    printf("error_est, rnorm, error_exact = %.15f %f %f\n", error_est, rnorm, error_exact);
    if (NEXACT == 1) {
        if (error_exact != 0) {
            printf("        EFFICIENCY INDEX = %8.3f\n", sqrt(error_est / error_exact));
        }
    }
    if (error_est < 0) {
        printf("h_strategy: ERROR ESTIMATE IS NEGATIVE !!\n");
        exit(1);
    }
    if (iprint == 1) pause();
    double error_max = 0.0;

    // Check the global error
    if (err * 100.0 < Tol) {
        *Idec = 1;
        printf("h_strategy: NO REFINEMENTS NEEDED !!\n");
        goto cleanup;
    } else {
        *Idec = 0;
    }

    // Step 4: Decide which elements to refine and unrefine the mesh
    for (int iel = 1; iel <= NR_ELEM; iel++) {
        error_max = fmax(error_max, ELEMENTS_H[iel - 1].error);
    }
    for (int iel = 1; iel <= NR_ELEM; iel++) {
        mdle = ELEMENTS_H[iel - 1].middle_node;
        if (ELEMENTS_H[iel - 1].error < 0.33 * error_max) {
            cluster_mdle(mdle);
        }
    }

cleanup:
    // Deallocate memory
    free(ELEMENTS_H);
    ELEMENTS_H = NULL;
    if (ELEMENTS_H != NULL) {
        printf("h_strategy: MEMORY NOT DEALLOCATED\n");
        exit(1);
    }
}