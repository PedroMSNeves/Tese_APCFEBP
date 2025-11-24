#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "mkl.h"

#include "../module/control.h"
#include "../module/data_structure1D.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "../utilities/opfil.h"
#include "read_control.h"
#include "../elem_util/const.h"
#include "../meshgen/meshgen.h"
#include "../datstrs/dumpin.h"
#include "../datstrs/dumpout.h"
#include "../datstrs/nelcon.h"
#include "../meshmods/nodmod.h"
#include "../laplace/elem_error.h"
#include "../datstrs/result.h"
#include "../adapt_hp/hp_strategy.h"
#include "../adapt_h/h_strategy.h"
#include "../meshmods/break.h"
#include "../constr_util/setcnstr.h"
#include "../adapt_hp/precompute.h"
#include "../module/tree.h"
#include "../SOLVER/solver.h"
#include "../adapt_hp/id.h"
#include "../adapt_hp/dependencies.h"
#include "../adapt_hp/global_hpref.h"
#include "../adapt_hp/compute_error.h"
#include "../adapt_hp/hp_elements.h"

#include <omp.h>

// Main program for solving a two-point boundary value problem
int main(int argc, char ** argv) {
    int ians, idec, niter, innited = 0, iprint = 0;
    int leave = 0;
    double tol;
    int ierr, myid; 

    // Start with terminal args
    if (argc == 5 || argc == 6 || argc == 7) {
        innited = 1;
        ians = atoi(argv[1]);
        idec = atoi(argv[2]);
        tol = atof(argv[3]);
        niter = atoi(argv[4]);
        if (argc == 6) {
            iprint = atoi(argv[5]);
        }
        if (argc == 7) {
            leave = atoi(argv[6]);
        }
    }
    
    printf("Number of threads: %d\n", omp_get_max_threads());
    printf("MKL threads: %d\n", mkl_get_max_threads());
    printf("CHUNKS: %d\n", CHUNKS);
    
    // Open files
    opfil();

    #ifdef RECORD
        printf("RECORD MODE ACTIVATED\n");
    #endif

    // Read in control parameters
    read_control();

    // Initiate numerical integration data
    const_init();

    // Initiate projection based interpolation matrices
    precompute();

    // Set constrained approximation coefficients
    setcnstr(); 

    // Generate initial mesh data
    meshgen();

    // Tree innit 
    Tree = (TREE**)malloc(omp_get_max_threads()*sizeof(TREE*));
    // Possibly change for each thread to malloc its own Tree
    for (int i = 0; i < omp_get_max_threads(); i++) {
        Tree[i] = (TREE*)malloc(sizeof(TREE));
    }

    // Solver innit
    solver_init_extra_mem_hillis();

    // Innit dependencies
    innit_deps();

    // Global hp-refinement innit
    innit_global_hpref();

    // Compute Error innit
    innit_compute_error();

    // Rate max innit
    innit_rate_max();

    // Hp strategy innit
    innit_hp_strategy();

    printf("DUMPIN  ? (1/0)\n");
    if (innited == 0) scanf("%d", &ians);

    // Dumpin the data
    if (ians == 1) {
        dumpin(NDUMP, "files/dump");
    }

    while (1) {
        printf("SELECT\n");
        printf("QUIT .....................................0\n");
        printf("DUMPOUT.... ..............................2\n");
        printf("RESULT....................................5\n");
        printf("AUTOMATIC hp-REFINEMENTS.................10\n");

        if (innited == 0) {
            scanf("%d", &idec);
        }
        switch (idec) {
            case 0:
                return 0;
            case 2:
                dumpout(NDUMP, "files/dump");
                break;
            case 5:
                result();
                break;
            case 10:
                printf("main: SET tol IN PERCENT,niter\n");
                if (innited == 0){
                    scanf("%lf,%d", &tol, &niter);
                } else {
                    innited = 0;
                }
                printf("main: tol,niter = %f %d\n", tol, niter);
                fprintf(NRESULT, "%d %s\n", 1, "NUMBER OF PLOTS TO DRAW");
                // New elements
                element_refined *elements0;
                // Old elements
                element_refined *elements1;
                element_refined *el_tmp;
                innit_elements(&elements0);
                innit_elements(&elements1);
                double full_time = -omp_get_wtime();
                double solver_time = 0.0;
                double elapsed_time_iter = 0.0;
                int iflag = 0;
                TIME = 0.0;
                #ifdef RECORD
                    double TOTAL_TIME_SOLVER = 0.0;
                #endif
                TIME_SOLVER = 0.0;
                #pragma omp parallel
                {
                    id_thread = omp_get_thread_num();

                    #pragma omp single
                    {
                        #ifdef DEBUG
                        if (iprint >= 1) {
                            elapsed_time_iter = omp_get_wtime();
                        }
                        #endif
                        #ifdef RECORD
                            elapsed_time_iter = -omp_get_wtime();
                        #endif
                        #pragma omp task
                        {
                            printf("*********************************************\n");
                            printf("main: iter = %d\n", 1);
                            printf("*********************************************\n");
                            fflush(stdout);
                        }

                        hp_strategy_1_1(elements0, 1, tol, &iflag);
                    }
                }

                hp_strategy_1_solve1(elements0, 1, tol, &iflag);

                #pragma omp parallel
                {
                    #pragma omp single
                    {
                        hp_strategy_2(elements0, 1, tol, &iflag);
                    }
                }

                hp_strategy_solve2(elements0, 1, tol, &iflag);

                for (int iter = 1; iter < niter; iter++) {
                    #pragma omp parallel
                    {
                        #pragma omp single
                        {
                            hp_strategy_3(elements0, iter, tol, &iflag);

                            // Time of iteration
                            #ifdef RECORD
                                elapsed_time_iter += omp_get_wtime();
                                TOTAL_TIME_SOLVER += TIME_SOLVER;
                                fprintf(NOUT, "%d %d %f\n", iter, nrdofs_old, elapsed_time_iter-TIME_SOLVER); fflush(NOUT);
                                elapsed_time_iter = -omp_get_wtime();
                            #endif

                            if (iflag != 1) {
                                el_tmp = elements0;
                                elements0 = elements1;
                                elements1 = el_tmp;

                                #pragma omp task
                                {
                                    printf("*********************************************\n");
                                    printf("main: iter = %d\n", iter+1);
                                    printf("*********************************************\n");
                                    fflush(stdout);
                                }

                                hp_strategy_1(elements0, elements1, iter+1, tol, &iflag);
                            }
                        }
                    }

                    if (iflag == 1) break;

                    hp_strategy_solve1(elements0, iter+1, tol, &iflag);

                    #pragma omp parallel
                    {
                        #pragma omp single
                        {
                            hp_strategy_2(elements0, iter+1, tol, &iflag);
                        }
                    }

                    hp_strategy_solve2(elements0, iter+1, tol, &iflag);
                }
                if (iflag != 1) {
                    #pragma omp parallel
                    {
                        #pragma omp single
                        {
                            hp_strategy_3(elements0, niter, tol, &iflag);
                        }
                    }
                    // Trade
                    el_tmp = elements0;
                    elements0 = elements1;
                    elements1 = el_tmp;

                    // Time of iteration
                    #ifdef RECORD
                        elapsed_time_iter += omp_get_wtime();
                        TOTAL_TIME_SOLVER += TIME_SOLVER;
                        fprintf(NOUT, "%d %d %f\n", niter, nrdofs_old, elapsed_time_iter-TIME_SOLVER); fflush(NOUT);
                        elapsed_time_iter = -omp_get_wtime();
                    #endif
                }
                
                
                full_time += omp_get_wtime();
                printf("Time passed total: %f seconds\n", full_time);
                #ifdef RECORD
                    printf("Time passed total: inside solver: %f seconds\n", TOTAL_TIME_SOLVER);
                    printf("Time passed total: outside solver: %f seconds\n", full_time-TOTAL_TIME_SOLVER);
                #else
                    printf("Time passed total: inside solver: %f seconds\n", TIME_SOLVER);
                    printf("Time passed total: outside solver: %f seconds\n", full_time-TIME_SOLVER);
                #endif

                // Finalize the last iteration
                #ifdef JSON
                if (iflag == 0) {
                    end_iter(elements0, elements1);
                    printf("Finalizing the last iteration\n");
                }
                #endif

                #ifdef DEBUG
                printf("TIME = %f, TIME-SOLVER = %f\n", TIME, TIME - solver_time);
                #endif
                //fprintf(NRESULT, "%f %f\n", 0.0, 0.0);
                if (leave) exit(130);
                #ifdef JSON
                /*if (iflag == 0) {
                    store_coarse_grid(elements_current, elements_old);
                    for (int iel = 0; iel < NRELES; iel++) {
                        int mdle = elements_current[iel].middle_node;
                        for (int i = 0; i < 3; i++) {
                            Tree[0]->ELEM_NODES[i] = 0;
                        }
                        history(mdle, Tree[0]);

                        elements_current[iel].vert[0] = Tree[0]->ELEM_NODES[0];
                        elements_current[iel].vert[1] = Tree[0]->ELEM_NODES[1];
                    } // not needed because end_iter
                    result_to_json(elements0);
                } else {
                    result_to_json(elements0);
                }*/
                result_to_json(elements0);
                #endif
                break;
            default:
                printf("Invalid selection\n");
                break;
        }
    }
    return 0;
}