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

#include "../solver1/solve1.h"
#include "../SOLVER/solver.h"
#include "../laplace/elem_error.h"
#include "../meshmods/cluster_mdle.h"
#include "../meshmods/nodmod.h"

#include "../utilities/pause.h"

#include "id.h"
#include "dependencies.h"

#include <omp.h>

#include "hp_strategy.h"


// Aux variable to account for the time spent in the solver
double TIME;

// Exact error and norm
double error_est, rnorm;
int *local_NRDOFS, *local_NRNODS, *local_NRVERS, *local_NRELES;
int nrdofs_old = 0;
int nreles_old = 0;

#ifdef STEP2
double *local_error_exact, *local_rnorm_exact;
double relative_exact_error = -1;
double error_exact = 0.0, rnorm_exact = 0.0;
#endif

void innit_hp_strategy() {
    int threads = omp_get_max_threads();
    local_NRDOFS = (int *)malloc(threads * sizeof(int));
    local_NRNODS = (int *)malloc(threads * sizeof(int));
    local_NRVERS = (int *)malloc(threads * sizeof(int));
    local_NRELES = (int *)malloc(threads * sizeof(int));
    if (local_NRDOFS == NULL || local_NRNODS == NULL || local_NRVERS == NULL || local_NRELES == NULL) {
        printf("hp_strategy: MEMORY FOR LOCAL VARS NOT ALLOCATED !!\n");
        exit(1);
    }
    for (int i = 0; i < threads; i++) {
        local_NRDOFS[i] = 0;
        local_NRNODS[i] = 0;
        local_NRVERS[i] = 0;
        local_NRELES[i] = 0;
    }
    #ifdef STEP2
    local_error_exact = (double *)malloc(threads * sizeof(double));
    local_rnorm_exact = (double *)malloc(threads * sizeof(double));
    if (local_error_exact == NULL || local_rnorm_exact == NULL) {
        printf("hp_strategy: MEMORY FOR LOCAL EXACT VARS NOT ALLOCATED !!\n");
        exit(1);
    }
    for (int i = 0; i < threads; i++) {
        local_error_exact[i] = 0.0;
        local_rnorm_exact[i] = 0.0;
    }
    #endif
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
void compact_locals() {
    for (int i = 0; i < omp_get_max_threads(); i++) {
        NRDOFS += local_NRDOFS[i];
        NRNODS += local_NRNODS[i];
        NRVERS += local_NRVERS[i];
        NRELES += local_NRELES[i];
        local_NRDOFS[i] = 0;
        local_NRNODS[i] = 0;
        local_NRVERS[i] = 0;
        local_NRELES[i] = 0;
    }
}

#ifdef STEP2
void compact_exact(double *error_exact, double *rnorm_exact) {
    for (int i = 0; i < omp_get_num_threads(); i++) {
        *error_exact += local_error_exact[i];
        *rnorm_exact += local_rnorm_exact[i];
        local_error_exact[i] = 0.0;
        local_rnorm_exact[i] = 0.0;
    }
}
#endif

// Execute the hp refinement strategy
// Args:
// -IN: 
//      -Iter: iteration number
//      -Tol: acceptable error in terms of percent of energy norm
// -OUT:
//      -Idec: 1 if no refinements are needed, 0 otherwise
void hp_strategy_1_1(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    // Step 0: Allocate memory for data structure supporting 
    //         the hp mesh optimization and store the information 
    //         about the current coarse grid
    store_coarse_grid_1(ELEMENTS);

    // Step 1.1: Prepare the arrays of the current mesh for the solver
    solver_single_chunks_first_1_preparation(ELEMENTS);
}

void hp_strategy_1_solve1(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    // Step 1.2: Solve the problem on the current mesh
    solver_single_chunks_first_1_solve(ELEMENTS);
}

void hp_strategy_1(element_refined* ELEMENTS, element_refined* ELEMENTS_OLD, int Iter, double Tol, int *Idec) {
    // Step 0: Allocate memory for data structure supporting 
    //         the hp mesh optimization and store the information 
    //         about the current coarse grid
    store_coarse_grid(ELEMENTS, ELEMENTS_OLD);

    // Step 1.1: Prepare the arrays of the current mesh for the solver
    solver_single_chunks_first_preparation(ELEMENTS);
}

void hp_strategy_solve1(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    // Step 1.2: Solve the problem on the current mesh
    solver_single_chunks_first_solve(ELEMENTS);
}

void hp_strategy_2(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    #ifdef DEBUG
    int iprint = 0;
    #endif

    // Step 1.3: Save the solution on the disk
    solver_single_chunks_first_store(ELEMENTS);

    // Step 2 (optional): Calculate the norm and the error of the solution
    #ifdef STEP2
    if (NEXACT == 1) {
        // Fully parallelizable since we are looking individually per element
        int ch, end_chunk;
        end_chunk = base + min(1, rest);
        #pragma omp task depend(in: exact_deps[0][0]) depend(out: hpref_deps[0][0])
        {
            for (int iel = 0; iel < end_chunk; iel++) {
                int mdle = ELEMENTS[iel].middle_node;
                double derror, dnorm;
                // Compute the element contributions to norm and error
                elem_error(mdle, &derror, &dnorm);
                #ifdef DEBUG
                if (iprint >= 2) {
                    printf("hp_strategy: iel,mdle,derror,dnorm = %4d %4d %12.5e %12.5e\n", iel+1, mdle, derror, dnorm);
                }
                #endif
                local_error_exact[id_thread] += derror;
                local_rnorm_exact[id_thread] += dnorm;
            }
        }

        for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
            ch = chunk_id * base + min(chunk_id, rest);
            end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
            #pragma omp task depend(in: exact_deps[0][chunk_id-1], exact_deps[0][chunk_id]) depend(out: hpref_deps[0][chunk_id])
            {
                for (int iel = ch; iel < end_chunk; iel++) {
                    int mdle = ELEMENTS[iel].middle_node;
                    double derror, dnorm;
                    // Compute the element contributions to norm and error
                    elem_error(mdle, &derror, &dnorm);
                    #ifdef DEBUG
                    if (iprint >= 2) {
                        printf("hp_strategy: iel,mdle,derror,dnorm = %4d %4d %12.5e %12.5e\n", iel+1, mdle, derror, dnorm);
                    }
                    #endif
                    local_error_exact[id_thread] += derror;
                    local_rnorm_exact[id_thread] += dnorm;
                }
            }
        }
    }
    #endif

    error_est = 0.0;
    rnorm = 0.0;

    #ifdef STEP2
    error_exact = 0.0;
    rnorm_exact = 0.0;
    #endif

    // Step 3: 
    // Step 3.1: Perform the global hp-refinement and estimate the error
    nrdofs_old = NRDOFS;
    nreles_old = NRELES;

    global_hpref_reduct_first(ELEMENTS);

    // Step 3.2.1: Prepare the global problem on the hp-refined mesh 
    solver_single_chunks_second_preparation(ELEMENTS);
}

void hp_strategy_solve2(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    // Step 3.2.2: Solve the global problem on the hp-refined mesh
    solver_single_chunks_second_solve(ELEMENTS);
}

void hp_strategy_3(element_refined* ELEMENTS, int Iter, double Tol, int *Idec) {
    double err;

    // Step 3.2.3: Store the solution on the hp-refined mesh
    solver_single_chunks_second_store(ELEMENTS);

    // Step 3.3: Compute the norm of the difference between the two solutions
    //           that serves as an error estimate, save the dof for the
    //           hp-refined mesh in module hp_refinements
    compute_error_extra_mem(ELEMENTS); // Compute the error estimate and the norm of the solution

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

    #ifdef STEP2
    // Compact results from Step 2
    compact_exact(&error_exact, &rnorm_exact);
    #endif
    
    // Step 4: Determine the optimal refinement for elements
    hp_elements(ELEMENTS);

    compact_error(&error_est, &rnorm);

    #ifdef STEP2
    // Compute the relative error
    relative_exact_error = sqrt(error_exact / rnorm_exact);
    if (NEXACT == 1) {
        printf("        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %20.15f\n", nrdofs_old, relative_exact_error * 100.0);
        //fprintf(NRESULT, "%f %f\n", (float)NRDOFS, relative_exact_error);
        //fprintf(NOUT, "        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %10.5f\n", NRDOFS, relative_exact_error * 100.0);
    }
    #ifdef DEBUG
    if (iprint >= 2) pause();
    #endif
    #endif

    // Compute the relative error
    err = sqrt(error_est / rnorm);

    printf("        NRELES = %d NRDOFS = %5d ERROR ESTIMATE IN PERCENT OF NORM = %20.15f\n", nreles_old, nrdofs_old, err * 100.0);

    #ifdef DEBUG
    #pragma omp single nowait
    {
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
    }
    #endif
    
    // Check the global error
    if (err * 100.0 < Tol) {
        *Idec = 1;
        printf("hp_strategy: NO REFINEMENTS NEEDED !!\n");

        // Unrefine the whole mesh
        for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
            int ch = chunk_id * base + min(chunk_id, rest);
            int end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
            #pragma omp task depend(in: unref_deps[0][chunk_id])
            {
                for(int iel = ch; iel < end_chunk; iel++) {
                    int mdle = ELEMENTS[iel].middle_node;
                    cluster_mdle_reduct(mdle, &local_NRDOFS[id_thread], &local_NRNODS[id_thread], &local_NRVERS[id_thread], &local_NRELES[id_thread]);
                }
            }
        }
        #pragma omp taskwait
        // Step 6: Deallocate memory
        //dealloc_coarse_grid(ELEMENTS); 

        compact_locals();
        return;
    }

    // Step 5: Unrefine the fine mesh to force the optimal refinements
    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        int ch = chunk_id * base + min(chunk_id, rest);
        int end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: unref_deps[0][chunk_id]) depend(out: unref_dealloc_store_deps[0][chunk_id])
        {
            for(int iel = ch; iel < end_chunk; iel++) {
                int mdle = ELEMENTS[iel].middle_node;
                if (ELEMENTS[iel].ref_flag == 0) {
                    cluster_mdle_reduct(mdle, &local_NRDOFS[id_thread], &local_NRNODS[id_thread], &local_NRVERS[id_thread], &local_NRELES[id_thread]);
                } else if (ELEMENTS[iel].ref_flag == 1) {
                    cluster_mdle_reduct(mdle, &local_NRDOFS[id_thread], &local_NRNODS[id_thread], &local_NRVERS[id_thread], &local_NRELES[id_thread]);
                    nodmod_reduct(mdle, ELEMENTS[iel].order + 1, &local_NRDOFS[id_thread]);
                } else if (ELEMENTS[iel].ref_flag == -1 || ELEMENTS[iel].ref_flag == -11) {
                    for (int is = 0; is < 2; is++) {
                        nodmod_reduct(NODES[mdle-1].sons[is], ELEMENTS[iel].orders[is], &local_NRDOFS[id_thread]);
                    }
                }
            }
        }
    }

    // Step 6: Deallocate memory
    //dealloc_coarse_grid(ELEMENTS);
}

void end_iter(element_refined* ELEMENTS, element_refined* ELEMENTS_OLD) {
    double err;

    #ifdef DEBUG
    int iprint = 0;
    #endif

    #ifdef STEP2
    double relative_exact_error = -1;
    double error_exact = 0.0, rnorm_exact = 0.0;
    #endif
    
    // Step 0: Allocate memory for data structure supporting 
    //         the hp mesh optimization and store the information 
    //         about the current coarse grid
    store_coarse_grid(ELEMENTS, ELEMENTS_OLD);

    // Step 1: Solve the problem on the current mesh and save the mesh 
    //         and solution on the disk

    solver_single_chunks_first_preparation(ELEMENTS);
    solver_single_chunks_first_solve(ELEMENTS);
    solver_single_chunks_first_store(ELEMENTS);


    // Step 2 (optional): Calculate the norm and the error of the solution
    #ifdef STEP2
    if (NEXACT == 1) {
        // Fully parallelizable since we are looking individually per element
        int ch, end_chunk;
        end_chunk = base + min(1, rest);
        #pragma omp task depend(in: exact_deps[0][0]) depend(out: hpref_deps[0][0])
        {
            for (int iel = 0; iel < end_chunk; iel++) {
                int mdle = ELEMENTS[iel].middle_node;
                double derror, dnorm;
                // Compute the element contributions to norm and error
                elem_error(mdle, &derror, &dnorm);
                #ifdef DEBUG
                if (iprint >= 2) {
                    printf("hp_strategy: iel,mdle,derror,dnorm = %4d %4d %12.5e %12.5e\n", iel+1, mdle, derror, dnorm);
                }
                #endif
                local_error_exact[id_thread] += derror;
                local_rnorm_exact[id_thread] += dnorm;
            }
        }

        for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
            ch = chunk_id * base + min(chunk_id, rest);
            end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
            #pragma omp task depend(in: exact_deps[0][chunk_id-1], exact_deps[0][chunk_id]) depend(out: hpref_deps[0][chunk_id])
            {
                for (int iel = ch; iel < end_chunk; iel++) {
                    int mdle = ELEMENTS[iel].middle_node;
                    double derror, dnorm;
                    // Compute the element contributions to norm and error
                    elem_error(mdle, &derror, &dnorm);
                    #ifdef DEBUG
                    if (iprint >= 2) {
                        printf("hp_strategy: iel,mdle,derror,dnorm = %4d %4d %12.5e %12.5e\n", iel+1, mdle, derror, dnorm);
                    }
                    #endif
                    local_error_exact[id_thread] += derror;
                    local_rnorm_exact[id_thread] += dnorm;
                }
            }
        }
    }
    #endif

    error_est = 0.0;
    rnorm = 0.0;     

    // Step 3: 
    // Step 3.1: Perform the global hp-refinement and estimate the error
    nrdofs_old = NRDOFS;
    nreles_old = NRELES;

    global_hpref_reduct_first(ELEMENTS);

    // Step 3.2: Solve the global problem on the hp-refined mesh 
    solver_single_chunks_second_preparation(ELEMENTS);
    solver_single_chunks_second_solve(ELEMENTS);
    solver_single_chunks_second_store(ELEMENTS);

    // Step 3.3: Compute the norm of the difference between the two solutions
    //           that serves as an error estimate, save the dof for the
    //           hp-refined mesh in module hp_refinements
    compute_error_extra_mem(ELEMENTS); // Compute the error estimate and the norm of the solution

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

    #ifdef STEP2
    // Compact results from Step 2
    compact_exact(&error_exact, &rnorm_exact);
    #endif
    
    // Step 4: Determine the optimal refinement for elements
    hp_elements(ELEMENTS);

    compact_error(&error_est, &rnorm);

    #ifdef STEP2
    // Compute the relative error
    relative_exact_error = sqrt(error_exact / rnorm_exact);
    if (NEXACT == 1) {
        printf("        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %20.15f\n", nrdofs_old, relative_exact_error * 100.0);
        //fprintf(NRESULT, "%f %f\n", (float)NRDOFS, relative_exact_error);
        //fprintf(NOUT, "        NRDOFS = %5d EXACT RELATIVE ERROR IN PERCENT OF ENERGY NORM = %10.5f\n", NRDOFS, relative_exact_error * 100.0);
    }
    #ifdef DEBUG
    if (iprint >= 2) pause();
    #endif
    #endif

    
    // Compute the relative error
    err = sqrt(error_est / rnorm);
    printf("FINALIZATION OF ITERATION DUE TO MAX ITER\n");
    printf("        NRELES = %d NRDOFS = %5d ERROR ESTIMATE IN PERCENT OF NORM = %20.15f\n", nreles_old, nrdofs_old, err * 100.0);

    #ifdef DEBUG
    #pragma omp single nowait
    {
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
    }
    #endif
    
    // Check the global error
    printf("hp_strategy: NO REFINEMENTS NEEDED !!\n");

    // Unrefine the whole mesh
    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        int ch = chunk_id * base + min(chunk_id, rest);
        int end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: unref_deps[0][chunk_id])
        {
            for(int iel = ch; iel < end_chunk; iel++) {
                int mdle = ELEMENTS[iel].middle_node;
                cluster_mdle_reduct(mdle, &local_NRDOFS[id_thread], &local_NRNODS[id_thread], &local_NRVERS[id_thread], &local_NRELES[id_thread]);
            }
        }
    }
    #pragma omp taskwait
    // Step 6: Deallocate memory
    //dealloc_coarse_grid(ELEMENTS); 

    compact_locals();
    return;
}