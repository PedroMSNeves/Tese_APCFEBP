#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "../module/control.h"
#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "store_coarse_grid.h"
#include "global_hpref.h"
#include "compute_error.h"
#include "hp_elements.h"
#include "dealloc_coarse_grid.h"

//#include "../solver1/solve1.h"
#include "../SOLVER/solver.h"
#include "../laplace/elem_error.h"
#include "../meshmods/cluster_mdle.h"
#include "../meshmods/nodmod.h"

#include "../utilities/pause.h"
#include <omp.h>

#include "hp_strategy.h"


// Aux variable to account for the time spent in the solver
double TIME;

// Exact error and norm
double error_exact, rnorm_exact, error_est, rnorm;
int local_NRDOFS = 0, local_NRNODS = 0, local_NRVERS = 0, local_NRELES = 0;
int nrdofs_old = 0;
int nreles_old = 0;
int iter_min = 0;
double err_min = 300000;

#ifdef STEP2
double relative_exact_error = -1;
#endif

int *arr;
int *arr_tmp;

void innit_hp_strategy() {
    //ELEMENTS = (element_refined *)malloc(MAXNODS * sizeof(element_refined));
    arr = (int *)malloc(MAXNODS * sizeof(int));
    arr_tmp = (int *)malloc(MAXNODS * sizeof(int));
}

void innit_elements(element_refined **ELEMENTS) {
    (*ELEMENTS) = (element_refined *)malloc(MAXNODS * sizeof(element_refined));
    if ((*ELEMENTS) == NULL) {
        printf("compute_error: MEMORY FOR ELEMENTS NOT ALLOCATED !!\n");
        exit(1);
    }
    for (int iel = 0; iel < MAXNODS; iel++) {
        (*ELEMENTS)[iel].zusolhp = (double ***)malloc(2 * sizeof(double**));
        if ((*ELEMENTS)[iel].zusolhp == NULL) {
            printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
            exit(1);
        }
        for (int i = 0; i < 2; i++) {
            (*ELEMENTS)[iel].zusolhp[i] = (double **)malloc(NREQNS * sizeof(double*));
            if ((*ELEMENTS)[iel].zusolhp[i] == NULL) {
                printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
                exit(1);
            }
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                (*ELEMENTS)[iel].zusolhp[i][ivar] = (double *) malloc(NPMAX * sizeof(double));
                if ((*ELEMENTS)[iel].zusolhp[i][ivar] == NULL) {
                    printf("compute_error: MEMORY FOR %d NOT ALLOCATED !!\n", iel+1);
                    exit(1);
                }
            }
        }
    }
}

void hillis_steele_scan2(int* arr_f, int* arr_tmp, int nr_elem) {
    int passes = ceil(log2(nr_elem));

    int* src = arr_f;
    int* dst = arr_tmp;

    for (int i = 0; i < passes; ++i) {
        int gap = 1 << i;

        #pragma omp for
        for (int j = 0; j < nr_elem; ++j) {
            if (j < gap) {
                dst[j] = src[j];
            } else {
                dst[j] = src[j] + src[j - gap];
            }
        }

        // Swap pointers
        int* tmp = src;
        src = dst;
        dst = tmp;
    }

    // Ensure the result ends up in `arr_f`
    if (src != arr_f) {
        #pragma omp for
        for (int i = 0; i < nr_elem; ++i) {
            arr_f[i] = src[i];
        }
    }
}

// Execute the hp refinement strategy
// Args:
// -IN: 
//      -Iter: iteration number
//      -Tol: acceptable error in terms of percent of energy norm
// -OUT:
//      -Idec: 1 if no refinements are needed, 0 otherwise

// Only needed for the first iteration
void hp_strategy_1_1(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    #pragma omp single nowait
    {
        #ifdef STEP2
        error_exact = 0.0;
        rnorm_exact = 0.0;
        #endif
        error_est = 0.0;
        rnorm = 0.0;
        innit_rate_max();
    }
    // Step 0: Allocate memory for data structure supporting 
    //         the hp mesh optimization and store the information 
    //         about the current coarse grid
    #pragma omp single
    store_coarse_grid_1(ELEMENTS);

    // Step 1.1: Prepare the arrays of the current mesh for the solver
    solver_extra_mem_hillis_1setup_first_1_preparation(ELEMENTS);
}

void hp_strategy_1(element_refined* ELEMENTS, element_refined* ELEMENTS_OLD, int Iter, double Tol, int *Idec) {
    #pragma omp single nowait
    {
        #ifdef STEP2
        error_exact = 0.0;
        rnorm_exact = 0.0;
        #endif
        error_est = 0.0;
        rnorm = 0.0;
        innit_rate_max();
    }
    // Step 0: Allocate memory for data structure supporting 
    //         the hp mesh optimization and store the information 
    //         about the current coarse grid

    store_coarse_grid(ELEMENTS, ELEMENTS_OLD, arr);

    // Step 1.1: Prepare the arrays of the current mesh for the solver
    solver_extra_mem_hillis_1setup_first_preparation(ELEMENTS);
}

// Needs to be sequential
void hp_strategy_solve1(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    // Step 1.2: Solve the problem on the current mesh
    solver_extra_mem_hillis_1setup_first_solve(ELEMENTS);
}

void hp_strategy_2(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    #ifdef DEBUG
    int iprint = 0;
    #endif

    // Step 1.3: Save the solution on the disk
    solver_extra_mem_hillis_1setup_first_store(ELEMENTS);


    // Step 2 (optional): Calculate the norm and the error of the solution
    #ifdef STEP2
    if (NEXACT == 1) {
        // Fully parallelizable since we are looking individually per element
        #pragma omp for schedule(dynamic) reduction(+:error_exact,rnorm_exact)
        for (int iel = 1; iel <= NR_ELEM; iel++) {
            int mdle = ELEMENTS[iel - 1].middle_node;
            double derror, dnorm;
            // Compute the element contributions to norm and error
            elem_error(mdle, &derror, &dnorm);
            #ifdef DEBUG
            if (iprint >= 2) {
                printf("hp_strategy: iel,mdle,derror,dnorm = %4d %4d %12.5e %12.5e\n", iel, mdle, derror, dnorm);
            }
            #endif
            error_exact += derror;
            rnorm_exact += dnorm;
        }
        #ifdef DEBUG
        #pragma omp single nowait
        {
            if (iprint == 1) {
                printf("hp_strategy: error_exact,rnorm_exact = %12.5e %12.5e\n", error_exact, rnorm_exact);
            }
        }
        #endif
        // Compute the relative error
        relative_exact_error = sqrt(error_exact / rnorm_exact);
    }

    #pragma omp single nowait
    {
        if (NEXACT == 1) {
            printf("        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %20.15f\n", NRDOFS, relative_exact_error * 100.0);
            //fprintf(NRESULT, "%f %f\n", (float)NRDOFS, relative_exact_error);
            //fprintf(NOUT, "        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %10.5f\n", NRDOFS, relative_exact_error * 100.0);
        }
        #ifdef DEBUG
        if (iprint >= 2) pause();
        #endif
    }
    #endif

    // Step 3: 
    // Step 3.1: Perform the global hp-refinement and estimate the error
    #pragma omp single
    {
        nrdofs_old = NRDOFS;
        nreles_old = NRELES;
    }

    global_hpref_reduct(ELEMENTS);

    // Step 3.2.1: Prepare the global problem on the hp-refined mesh 
    solver_extra_mem_hillis_1setup_second_preparation(ELEMENTS);
}

// Needs to be sequential
void hp_strategy_solve2(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    // Step 3.2.2: Solve the global problem on the hp-refined mesh
    solver_extra_mem_hillis_1setup_second_solve(ELEMENTS);
}

void hp_strategy_3(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    double err;

    // Step 3.2.3: Store the solution on the hp-refined mesh
    solver_extra_mem_hillis_1setup_second_store(ELEMENTS);

    #ifdef DEBUG
    #pragma omp master
    TIME += omp_get_wtime();
    #endif

    // Step 3.3: Compute the norm of the difference between the two solutions
    //           that serves as an error estimate, save the dof for the
    //           hp-refined mesh in module hp_refinements
    //compute_error(&error_est, &rnorm);
    compute_error_extra_mem(ELEMENTS, &error_est, &rnorm); // Compute the error estimate and the norm of the solution

    #ifdef DEBUG
    #pragma omp single nowait
    {
        if (iprint >= 1) {
            printf("hp_strategy: error_est,rnorm = %12.5e %12.5e\n", error_est, rnorm);
            fprintf(NOUT, "hp_strategy: error_est,rnorm = %12.5e %12.5e\n", error_est, rnorm);
            if (error_est < 0) {
                printf("hp_strategy: ERROR ESTIMATE IS NEGATIVE !!\n");
                exit(1);
            }
        }
    }
    #endif

    // Compute the relative error
    err = sqrt(error_est / rnorm);
    #pragma omp single nowait
    {
        printf("        NRELES = %d NRDOFS = %5d ERROR ESTIMATE IN PERCENT OF NORM = %20.15f\n", nreles_old, nrdofs_old, err * 100.0);
        if (err_min > err) {
            err_min = err;
            iter_min = Iter;
        }
        printf("        MINIMUM ERROR IN ITER %d PERCENT OF NORM = %20.15f\n", iter_min, err_min * 100.0);
        #ifdef DEBUG
        if (NEXACT != 1) {
            fprintf(NRESULT, "%f %f\n", (float)nrdofs_old, err);
        } else {
            // Compute the efficiency index
            #ifdef STEP2
            if (iprint >= 1)
                printf("        EFFICIENCY INDEX = %8.3f %8.3f\n", sqrt(err / relative_exact_error), sqrt(error_est / error_exact));
            #endif
        }
        if (iprint >= 2) pause();
        #endif
    }

    // Check the global error
    if (err * 100.0 < Tol) {
        #pragma omp single nowait
        {
            *Idec = 1;
        }
        #pragma omp single nowait
        printf("hp_strategy: NO REFINEMENTS NEEDED !!\n");

        // Unrefine the whole mesh
        #pragma omp for schedule(dynamic) reduction(+:local_NRDOFS, local_NRNODS, local_NRVERS, local_NRELES)
        for (int iel = 0; iel < NR_ELEM; iel++) {
            int mdle = ELEMENTS[iel].middle_node;
            //cluster_mdle(mdle);
            cluster_mdle_reduct(mdle, &local_NRDOFS, &local_NRNODS, &local_NRVERS, &local_NRELES);
        }
        #pragma omp single
        {
            NRDOFS += local_NRDOFS;
            NRNODS += local_NRNODS;
            NRVERS += local_NRVERS;
            NRELES += local_NRELES;
            local_NRDOFS = 0;
            local_NRNODS = 0;
            local_NRVERS = 0;
            local_NRELES = 0;
        }

        //dealloc_coarse_grid(ELEMENTS);
        return;
    }

    // Step 4: Determine the optimal refinement for elements
    hp_elements(ELEMENTS);
    
    // Step 5: Unrefine the fine mesh to force the optimal refinements
    #pragma omp for schedule(dynamic) reduction(+:local_NRDOFS, local_NRNODS, local_NRVERS, local_NRELES)
    for (int iel = 0; iel < NR_ELEM; iel++) {
        int mdle = ELEMENTS[iel].middle_node;
        if (ELEMENTS[iel].ref_flag == 0) {
            //cluster_mdle(mdle);
            cluster_mdle_reduct(mdle, &local_NRDOFS, &local_NRNODS, &local_NRVERS, &local_NRELES);
            arr[iel] = 1;
        } else if (ELEMENTS[iel].ref_flag == 1) {
            //cluster_mdle(mdle);
            //nodmod(mdle, ELEMENTS[iel].order + 1);
            cluster_mdle_reduct(mdle, &local_NRDOFS, &local_NRNODS, &local_NRVERS, &local_NRELES);
            nodmod_reduct(mdle, ELEMENTS[iel].order + 1, &local_NRDOFS);
            arr[iel] = 1;
        } else if (ELEMENTS[iel].ref_flag == -1 || ELEMENTS[iel].ref_flag == -11) {
            for (int is = 0; is < 2; is++) {
                //nodmod(NODES[mdle-1].sons[is], ELEMENTS[iel].orders[is]);
                nodmod_reduct(NODES[mdle-1].sons[is], ELEMENTS[iel].orders[is], &local_NRDOFS);
            }
            arr[iel] = 2;
        }
    }
    #pragma omp single //nowait?
    {
        NRDOFS += local_NRDOFS;
        NRNODS += local_NRNODS;
        NRVERS += local_NRVERS;
        NRELES += local_NRELES;
        local_NRDOFS = 0;
        local_NRNODS = 0;
        local_NRVERS = 0;
        local_NRELES = 0;
    }

    // Step 6: Deallocate memory
    //dealloc_coarse_grid(ELEMENTS);
    hillis_steele_scan2(arr, arr_tmp, NR_ELEM);
}

void end_iter(element_refined* ELEMENTS, element_refined* ELEMENTS_OLD) {
    double err;
    #ifdef DEBUG
    int iprint = 0;
    #endif

    #ifdef STEP2
    double relative_exact_error = -1;
    #endif
    
    #pragma omp single nowait
    {
        #ifdef STEP2
        error_exact = 0.0;
        rnorm_exact = 0.0;
        #endif
        error_est = 0.0;
        rnorm = 0.0;
        innit_rate_max();
    }
    // Step 0: Allocate memory for data structure supporting 
    //         the hp mesh optimization and store the information 
    //         about the current coarse grid
    //#pragma omp single
    store_coarse_grid(ELEMENTS, ELEMENTS_OLD, arr);

    // Step 1: Solve the problem on the current mesh and save the mesh 
    //         and solution on the disk
    solver_extra_mem_hillis_1setup_first_preparation(ELEMENTS);
    solver_extra_mem_hillis_1setup_first_solve(ELEMENTS);
    solver_extra_mem_hillis_1setup_first_store(ELEMENTS);

    // Step 2 (optional): Calculate the norm and the error of the solution
    #ifdef STEP2
    if (NEXACT == 1) {
        // Fully parallelizable since we are looking individually per element
        #pragma omp for schedule(dynamic) reduction(+:error_exact,rnorm_exact)
        for (int iel = 1; iel <= NR_ELEM; iel++) {
            int mdle = ELEMENTS[iel - 1].middle_node;
            double derror, dnorm;
            // Compute the element contributions to norm and error
            elem_error(mdle, &derror, &dnorm);
            #ifdef DEBUG
            if (iprint >= 2) {
                printf("hp_strategy: iel,mdle,derror,dnorm = %4d %4d %12.5e %12.5e\n", iel, mdle, derror, dnorm);
            }
            #endif
            error_exact += derror;
            rnorm_exact += dnorm;
        }
        #ifdef DEBUG
        #pragma omp single nowait
        {
            if (iprint == 1) {
                printf("hp_strategy: error_exact,rnorm_exact = %12.5e %12.5e\n", error_exact, rnorm_exact);
            }
        }
        #endif
        // Compute the relative error
        relative_exact_error = sqrt(error_exact / rnorm_exact);
    }

    #pragma omp single nowait
    {
        if (NEXACT == 1) {
            printf("        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %20.15f\n", NRDOFS, relative_exact_error * 100.0);
            //fprintf(NRESULT, "%f %f\n", (float)NRDOFS, relative_exact_error);
            //fprintf(NOUT, "        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %10.5f\n", NRDOFS, relative_exact_error * 100.0);
        }
        #ifdef DEBUG
        if (iprint >= 2) pause();
        #endif
    }
    #endif

    // Step 3: 
    // Step 3.1: Perform the global hp-refinement and estimate the error
    #pragma omp single
    {
        nrdofs_old = NRDOFS;
    }

    //global_hpref();
    global_hpref_reduct(ELEMENTS);

    // Step 3.2: Solve the global problem on the hp-refined mesh 
    solver_extra_mem_hillis_1setup_second_preparation(ELEMENTS);
    solver_extra_mem_hillis_1setup_second_solve(ELEMENTS);
    solver_extra_mem_hillis_1setup_second_store(ELEMENTS);

    // Step 3.3: Compute the norm of the difference between the two solutions
    //           that serves as an error estimate, save the dof for the
    //           hp-refined mesh in module hp_refinements
    //compute_error(&error_est, &rnorm);
    compute_error_extra_mem(ELEMENTS, &error_est, &rnorm); // Compute the error estimate and the norm of the solution

    #ifdef DEBUG
    #pragma omp single nowait
    {
        if (iprint >= 1) {
            printf("hp_strategy: error_est,rnorm = %12.5e %12.5e\n", error_est, rnorm);
            fprintf(NOUT, "hp_strategy: error_est,rnorm = %12.5e %12.5e\n", error_est, rnorm);
            if (error_est < 0) {
                printf("hp_strategy: ERROR ESTIMATE IS NEGATIVE !!\n");
                exit(1);
            }
        }
    }
    #endif

    // Compute the relative error
    err = sqrt(error_est / rnorm);
    #pragma omp single nowait
    {
        printf("        NRDOFS = %5d ERROR ESTIMATE IN PERCENT OF NORM = %20.15f\n", nrdofs_old, err * 100.0);
        #ifdef DEBUG
        if (NEXACT != 1) {
            fprintf(NRESULT, "%f %f\n", (float)nrdofs_old, err);
        } else {
            // Compute the efficiency index
            #ifdef STEP2
            if (iprint >= 1)
                printf("        EFFICIENCY INDEX = %8.3f %8.3f\n", sqrt(err / relative_exact_error), sqrt(error_est / error_exact));
            #endif
        }
        if (iprint >= 2) pause();
        #endif
    }

    // Unrefine the whole mesh
    #pragma omp for schedule(dynamic) reduction(+:local_NRDOFS, local_NRNODS, local_NRVERS, local_NRELES)
    for (int iel = 0; iel < NR_ELEM; iel++) {
        int mdle = ELEMENTS[iel].middle_node;
        //cluster_mdle(mdle);
        cluster_mdle_reduct(mdle, &local_NRDOFS, &local_NRNODS, &local_NRVERS, &local_NRELES);
    }
    #pragma omp single
    {
        NRDOFS += local_NRDOFS;
        NRNODS += local_NRNODS;
        NRVERS += local_NRVERS;
        NRELES += local_NRELES;
        local_NRDOFS = 0;
        local_NRNODS = 0;
        local_NRVERS = 0;
        local_NRELES = 0;
    }

    //dealloc_coarse_grid(ELEMENTS);
    return;
}