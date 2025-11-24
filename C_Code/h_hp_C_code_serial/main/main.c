#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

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
//#include "../solver1/solve1.h"
#include "../laplace/elem_error.h"
#include "../datstrs/result.h"
#include "../adapt_hp/hp_strategy.h"
#include "../adapt_h/h_strategy.h"
#include "../meshmods/break.h"
#include "../constr_util/setcnstr.h"
#include "../adapt_hp/precompute.h"
#include "../module/tree.h"
#include "../SOLVER/solver.h"
#include "../module/hp_refinements.h"
#include <omp.h>

// Main program for solving a two-point boundary value problem

int main(int argc, char ** argv) {
    //double xnod[2];
    int *list = NULL;
    int ians, idec, mdle, iel, iflag, niter, maxnrdof, innited = 0, iprint = 0;
    int leave = 0;
    // int is;
    double tol, rnorm, errglob, derror, dnorm, err, relative_exact_error;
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
    Tree = (TREE*)malloc(sizeof(TREE));

    // Solver innit
    solver_init_extra_mem_1setup();

    // HP strategy innit
    //innit_hp_strategy();

    //printf("num %d", omp_get_thread_num());
    printf("DUMPIN  ? (1/0)\n");
    if (innited == 0) scanf("%d", &ians);

    // Dumpin the data
    if (ians == 1) {
        dumpin(NDUMP, "files/dump");
    }

    while (1) {
        printf("SELECT\n");
        printf("QUIT .....................................0\n");
        //printf("1D GRAPHICS ..............................1\n");
        printf("DUMPOUT.... ..............................2\n");
        printf("SOLUTION OF BVP...........................3\n");
        printf("CALCULATE THE ERROR.......................4\n");
        printf("RESULT....................................5\n");
/*#ifdef C_MODE
        printf("SET MINIMUM p ............................6\n");
#endif*/
        printf("AUTOMATIC hp-REFINEMENTS.................10\n");
        printf("AUTOMATIC h -REFINEMENTS.................11\n");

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
                element_refined *elements0;
                element_refined *elements1;
                #ifdef JSON
                element_refined *elements_current;
                element_refined *elements_old;
                #endif
                innit_elements(&elements0);
                innit_elements(&elements1);
                double full_time = -omp_get_wtime();
                double solver_time = 0.0;
                double elapsed_time_iter = 0.0;
                iflag = 0;
                TIME = 0.0;
                #ifdef RECORD
                    double TOTAL_TIME_SOLVER = 0.0;
                #endif
                TIME_SOLVER = 0.0;
                #ifdef DEBUG
                if (iprint >= 1) {
                    elapsed_time_iter = omp_get_wtime();
                }
                #endif
                #ifdef RECORD
                    elapsed_time_iter = -omp_get_wtime();
                #endif
                printf("*********************************************\n");
                printf("main: iter = %d\n", 1);
                printf("*********************************************\n");

                hp_strategy_1(elements1, 1, tol, &iflag);

                // Time of iteration
                #ifdef DEBUG
                if (iprint >= 1) {
                    elapsed_time_iter += omp_get_wtime();
                    printf("Time passed iter %d: %f seconds\n", 1, elapsed_time_iter);
                    printf("Time passed iter %d: preparing solver: %f seconds\n", 1, TIME - TIME_SOLVER);
                    printf("Time passed iter %d: inside solver: %f seconds\n", 1, TIME_SOLVER);
                    printf("Time passed iter %d: outside solver: %f seconds\n", 1, elapsed_time_iter-TIME_SOLVER);
                }
                #endif
                #ifdef JSON
                    elements_current = elements0;
                    elements_old = elements1;
                #endif
                #ifdef RECORD
                    elapsed_time_iter += omp_get_wtime();
                    TOTAL_TIME_SOLVER += TIME_SOLVER;
                    fprintf(NOUT, "%d %d %f\n", 1, nrdofs_old, elapsed_time_iter-TIME_SOLVER); fflush(NOUT);
                #endif
                // Time of solver in the iteration (coarse + fine)
                //solver_time += TIME_SOLVER;
                
                if (iflag != 1) {
                    for (int iter = 2; iter <= niter; iter++) {
                        #ifdef DEBUG
                        if (iprint >= 1) {
                            elapsed_time_iter = omp_get_wtime();
                        }
                        #endif
                        #ifdef RECORD
                            elapsed_time_iter = -omp_get_wtime();
                        #endif
                        printf("*********************************************\n");
                        printf("main: iter = %d\n", iter);
                        printf("*********************************************\n");

                        if (iter % 2 == 0) {
                            hp_strategy(elements0, elements1, iter, tol, &iflag);
                        } else {
                            hp_strategy(elements1, elements0, iter, tol, &iflag);
                        }

                        // Time of iteration
                        #ifdef DEBUG
                        if (iprint >= 1) {
                            elapsed_time_iter += omp_get_wtime();
                            printf("Time passed iter %d: %f seconds\n", iter, elapsed_time_iter);
                            printf("Time passed iter %d: preparing solver: %f seconds\n", iter, TIME - TIME_SOLVER);
                            printf("Time passed iter %d: inside solver: %f seconds\n", iter, TIME_SOLVER);
                            printf("Time passed iter %d: outside solver: %f seconds\n", iter, elapsed_time_iter-TIME_SOLVER);
                        }
                        #endif
                        // Time of solver in the iteration (coarse + fine)
                        //solver_time += TIME_SOLVER;
                        #ifdef RECORD
                            elapsed_time_iter += omp_get_wtime();
                            TOTAL_TIME_SOLVER += TIME_SOLVER;
                            fprintf(NOUT, "%d %d %f\n", iter, nrdofs_old, elapsed_time_iter-TIME_SOLVER); fflush(NOUT);
                        #endif
                        #ifdef JSON
                            if (iter % 2 == 0) {
                                elements_current = elements1;
                                elements_old = elements0;
                            } else {
                                elements_current = elements0;
                                elements_old = elements1;
                            }
                        #endif
                        if (iflag == 1) break;
                    }
                    // Finalize the last iteration
                    #ifdef JSON
                    if (iflag == 0) {
                        /*if (iter % 2 == 0) {
                            end_iter(elements0, elements1);
                        } else {
                            end_iter(elements1, elements0);
                        }*/
                        end_iter(elements_current, elements_old);
                        printf("Finalizing the last iteration\n");
                    }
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
                #ifdef DEBUG
                printf("TIME = %f, TIME-SOLVER = %f\n", TIME, TIME - solver_time);
                #endif
                //fprintf(NRESULT, "%f %f\n", 0.0, 0.0);
                if (leave) exit(130);
                #ifdef JSON
                if (iflag == 0) {
                    /*store_coarse_grid(elements_current, elements_old);
                    for (int iel = 0; iel < NRELES; iel++) {
                        int mdle = elements_current[iel].middle_node;
                        for (int i = 0; i < 3; i++) {
                            Tree[0]->ELEM_NODES[i] = 0;
                        }
                        history(mdle, Tree[0]);

                        elements_current[iel].vert[0] = Tree[0]->ELEM_NODES[0];
                        elements_current[iel].vert[1] = Tree[0]->ELEM_NODES[1];
                    }*/ // not needed because end_iter
                    result_to_json(elements_current);
                } else {
                    result_to_json(elements_old);
                }
                #endif

                break;
            default:
                printf("Invalid selection\n");
                break;
        }
    }
    return 0;
}