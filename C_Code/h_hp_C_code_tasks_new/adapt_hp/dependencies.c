#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

#include "../module/data_structure1D.h"
#include "dependencies.h"

int num_chunks = 0;
int base;
int rest;
//int chunks;
// Used between store_coarse_grid and prepare the Solver (STEP 1 to 2)
// store_coarse_grid uses the chunks from the iteration before and stores here the size of each new sub-chunk 
// (because each element of the previous ELEMENTS can be 1 or 2 elements in the new ELEMENTS)
int *sub_chunk_size;
// Used in 1D to store the shared dofs between 2 elements, this way allowing to work on the elem() earlier
double *shared_dofs;

// Dependencies between the tasks in store_coarse_grid and prepare the Solver (STEP 0 to 1)
char *store_deps[STORE_DEPS];
// Dependencies between the tasks inside the preparation of the Solver (STEP 1 and 3.2)
char *for_deps[FOR_DEPS];
// Solver dependencies (STEP 1 and 3.2)
//char solver_deps[DEPS];
#ifdef STEP2
// Dependencies between the tasks in the finalisation of SOLVER_FIRST and exact error estimate (STEP 1 to STEP 2)
char *exact_deps[EXACT_DEPS];
#endif
// Dependencies between the finalisation of SOLVER_FIRST and the global hp-refinement (STEP 1 to 3.1)
char *hpref_deps[HPREF_DEPS];
// Dependencies for the tasks in the global hp-refinement (STEP 3.1)
// Dependencies between the global hp-refinement and SOLVER_SECOND (STEP 3.1 to 3.2)
char *shift_deps[SHIFT_DEPS];
//char *hpref_deps2[HPREF_DEPS2];
// Dependencies between the Solver and the error estimate (STEP 3.2 to 3.3)
char *comp_err_deps[COMP_ERR_DEPS];
// Dependencies between the error estimate and the HP_ELEMENT (STEP 3.3 to 4)
char *err_elem_deps[ERR_ELEM_DEPS];
// Dependencies between the HP_ELEMENT and the unrefinement tasks (STEP 4 to 5)
char *unref_deps[UNREF_DEPS];
// Dependencies between the unrefinement tasks and the dealloc and store (STEP 5 to 6 and 1)
char *unref_dealloc_store_deps[UNREF_DEALLOC_STORE_DEPS];
// STEP 6 to 1, unrelated, no dependencies

void innit_deps() {
    int size_aux = CHUNKS * omp_get_max_threads();
    for(int i = 0; i < STORE_DEPS; i++) {
        if (store_deps[i] == NULL) {
            store_deps[i] = (char *)malloc((size_aux+1) * sizeof(char));
            if(store_deps[i] == NULL) {
                printf("Memory allocation failed [STORE_DEPS]\n");
                exit(EXIT_FAILURE);
            }
            for (int j = 0; j < (size_aux+1); j++) {
                store_deps[i][j] = 0;
            }
        }
    }
    for(int i = 0; i < FOR_DEPS; i++) {
        if (for_deps[i] == NULL) {
            for_deps[i] = (char *)malloc(size_aux * sizeof(char));
            if(for_deps[i] == NULL) {
                printf("Memory allocation failed [FOR_DEPS]\n");
                exit(EXIT_FAILURE);
            }
            for (int j = 0; j < size_aux; j++) {
                for_deps[i][j] = 0;
            }
        }
    }
    /*for (int i = 0; i < DEPS; i++) {
        solver_deps[i] = 0;
    }*/
    #ifdef STEP2
    for(int i = 0; i < EXACT_DEPS; i++) {
        if (exact_deps[i] == NULL) {
            exact_deps[i] = (char *)malloc(size_aux * sizeof(char));
            if(exact_deps[i] == NULL) {
                printf("Memory allocation failed [EXACT_DEPS]\n");
                exit(EXIT_FAILURE);
            }
            for (int j = 0; j < size_aux; j++) {
                exact_deps[i][j] = 0;
            }
        }
    }
    #endif
    for(int i = 0; i < HPREF_DEPS; i++) {
        if (hpref_deps[i] == NULL) {
            hpref_deps[i] = (char *)malloc(size_aux * sizeof(char));
            if(hpref_deps[i] == NULL) {
                printf("Memory allocation failed [HPREF_DEPS]\n");
                exit(EXIT_FAILURE);
            }
            for (int j = 0; j < size_aux; j++) {
                hpref_deps[i][j] = 0;
            }
        }
    }
    for (int i = 0; i < SHIFT_DEPS; i++) {
        shift_deps[i] = (char *)malloc(size_aux * sizeof(char));
        if (shift_deps[i] == NULL) {
            printf("hp_strategy: MEMORY FOR SHIFT DEPS NOT ALLOCATED !!\n");
            exit(1);
        }
        for(int j = 0; j < size_aux; j++) {
            shift_deps[i][j] = 0;
        }
    }
    /*for(int i = 0; i < HPREF_DEPS2; i++) {
        if (hpref_deps2[i] == NULL) {
            hpref_deps2[i] = (char *)malloc((size_aux+1) * sizeof(char));
            if(hpref_deps2[i] == NULL) {
                printf("Memory allocation failed [HPREF_DEPS]\n");
                exit(EXIT_FAILURE);
            }
            for (int j = 0; j < (size_aux+1); j++) {
                hpref_deps2[i][j] = 0;
            }
        }
    }*/
    for(int i = 0; i < COMP_ERR_DEPS; i++) {
        if (comp_err_deps[i] == NULL) {
            comp_err_deps[i] = (char *)malloc(size_aux * sizeof(char));
            if(comp_err_deps[i] == NULL) {
                printf("Memory allocation failed [COMP_ERR_DEPS]\n");
                exit(EXIT_FAILURE);
            }
            for (int j = 0; j < size_aux; j++) {
                comp_err_deps[i][j] = 0;
            }
        }
    }
    for (int i = 0; i < ERR_ELEM_DEPS; i++) {
        err_elem_deps[i] = (char *)malloc(size_aux * sizeof(char));
        if (err_elem_deps[i] == NULL) {
            printf("hp_strategy: MEMORY FOR ERR ELEM DEPS NOT ALLOCATED !!\n");
            exit(1);
        }
        for (int j = 0; j < size_aux; j++) {
            err_elem_deps[i][j] = 0;
        }
    }
    for (int i = 0; i < UNREF_DEPS; i++) {
        unref_deps[i] = (char *)malloc(size_aux * sizeof(char));
        if (unref_deps[i] == NULL) {
            printf("hp_strategy: MEMORY FOR UNREF DEPS NOT ALLOCATED !!\n");
            exit(1);
        }
        for (int j = 0; j < size_aux; j++) {
            unref_deps[i][j] = 0;
        }
    }
    for (int i = 0; i < UNREF_DEALLOC_STORE_DEPS; i++) {
        unref_dealloc_store_deps[i] = (char *)malloc(size_aux * sizeof(char));
        if (unref_dealloc_store_deps[i] == NULL) {
            printf("hp_strategy: MEMORY FOR UNREF DEALLOC STORE DEPS NOT ALLOCATED !!\n");
            exit(1);
        }
        for (int j = 0; j < size_aux; j++) {
            unref_dealloc_store_deps[i][j] = 0;
        }
    }
    sub_chunk_size = (int *)malloc(size_aux * sizeof(int));
    if (sub_chunk_size == NULL) {
        printf("Memory allocation failed [sub_chunk_size]\n");
        exit(EXIT_FAILURE);
    }
    for (int i = 0; i < size_aux; i++) {
        sub_chunk_size[i] = 0;
    }
    /*shared_dofs = (double *)malloc(MAXNODS* sizeof(double ));
    if (shared_dofs == NULL) {
        printf("Memory allocation failed [shared_dofs]\n");
        exit(EXIT_FAILURE);
    }
    for (int i = 0; i < MAXNODS; i++) {
        shared_dofs[i] = 0.0;
    }*/
}