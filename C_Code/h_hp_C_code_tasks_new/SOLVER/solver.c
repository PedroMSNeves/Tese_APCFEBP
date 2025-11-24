#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
#include "mkl.h"

#include "../commons/cinout.h"

#include "../datstrs/nelcon.h"

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/interpolation.h"
#include "../module/tree.h"

#include "../laplace/elem.h"
#include "logic.h"
#include "../adapt_hp/id.h"
#include "../adapt_hp/dependencies.h"
#include "../adapt_hp/hp_strategy.h"
#include "../adapt_hp/global_hpref.h"

#include "solver.h"

#define USE_COMM_WORLD -987654
// MAX DOFS THAT A ELEMENT CAN HAVE 2 (VERTEX DOFs) + X (MIDDLE DOFs)
#define MAXDOF_SOLVER (NPMAX) //  because of "if (ELEMENTS[iel].order < NPMAX - 2) {" else it just does h-ref, so max 8 dofs, but in fine grid it reaches 9
#define PIVOT_VALUE 1

#define NR_VERT 2 // Number of vertex nodes in 1D
#define NR_MID 1 // Number of middle nodes in 1D
int threads;


double TIME_SOLVER = 0;
int ITERATION;
// 1 MDOFI*MDOFI matrix for each thread
double*** stiff;
// 1 MDOFI vector for each thread
double** zxload;

double *rhs1;
double *rhs2;
double *x;
MKL_INT *ia;
MKL_INT *ja;

double *a1;
double *a2;

int *dofs1;
int *dofs2;

void *pt[64];
MKL_INT iparm[64];

void solver_init_extra_mem_hillis() {
    // First time initialization of structures
    // Allocate memory for stiff for each thread
    int num_threads = omp_get_max_threads();
    threads = num_threads; // Store the number of threads globally

    if (stiff == NULL) {
        stiff = (double ***)malloc(num_threads * sizeof(double**)); // (NREQNS * MDOFI) * (NREQNS * MDOFI) instead i use MAXDOF * MAXDOF, smaller upper bound
        if (stiff == NULL) {
            printf("Error allocating memory for stiff\n");
            exit(1);
        }
        for (int k = 0; k < num_threads; k++) {
            stiff[k] = (double **)malloc(MDOFI * sizeof(double*)); // (NREQNS * MDOFI) * (NREQNS * MDOFI) instead i use MAXDOF * MAXDOF, smaller upper bound
            if (stiff[k] == NULL) {
                printf("Error allocating memory for stiff\n");
                exit(1);
            }
            for (int i = 0; i < MDOFI; i++) {
                stiff[k][i] = (double *)malloc(MDOFI * sizeof(double));
                if (stiff[k][i] == NULL) {
                    printf("Error allocating memory for stiff\n");
                    exit(1);
                }
                for (int j = 0; j < MDOFI; j++) {
                    stiff[k][i][j] = 0.0;
                }
            }
        }
    }
    // Allocate memory for zxload for each thread
    if (zxload == NULL) {
        printf("num_threads = %d\n", num_threads);
        zxload = (double **)malloc(num_threads * sizeof(double*)); // (NREQNS * MDOFI) instead of MAXDOF, smaller upper bound
        if (zxload == NULL) {
            printf("Error allocating memory for zxload\n");
            exit(1);
        }
        for (int k = 0; k < num_threads; k++) {
            zxload[k] = (double *)malloc(MDOFI * sizeof(double)); // (NREQNS * MDOFI) instead of MAXDOF, smaller upper bound
            if (zxload[k] == NULL) {
                printf("Error allocating memory for zxload\n");
                exit(1);
            }
            for (int i = 0; i < MDOFI; i++) {
                zxload[k][i] = 0.0;
            }
        }
    }

    int MAXDOFS_not_repeated = (MAXDOF_SOLVER-2)*MAXNODS + 2*MAXVERS; // Maximum amount of DOFS // before 6*MAXNODS + 2*MAXVERS

    if (rhs1 == NULL) {
        rhs1 = (double *)calloc(MAXDOFS_not_repeated, sizeof(double));
        if(rhs1 == NULL) {
            printf("Memory allocation failed [RHS1]\n");
            exit(EXIT_FAILURE);
        }
    }
    if (rhs2 == NULL) {
        rhs2 = (double *)calloc(MAXDOFS_not_repeated, sizeof(double));
        if(rhs2 == NULL) {
            printf("Memory allocation failed [RHS2]\n");
            exit(EXIT_FAILURE);
        }
    }
    if(x == NULL) {
        x = (double *)calloc(MAXDOFS_not_repeated, sizeof(double));
        if(x == NULL) {
            printf("Memory allocation failed [X]\n");
            exit(EXIT_FAILURE);
        }
    }
    // Pardiso structures
    ja = (MKL_INT *)calloc(MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1), sizeof(MKL_INT)); // MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1) is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if(ja == NULL) {
        printf("Memory allocation failed [JA]\n");
        exit(EXIT_FAILURE);
    }
    ia = (MKL_INT *)calloc((MAXDOF_SOLVER*MAXNODS+1), sizeof(MKL_INT)); // MAXDOF_SOLVER*MAXNODS is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if(ia == NULL) {
        printf("Memory allocation failed [IA]\n");
        exit(EXIT_FAILURE);
    }
    a1 = (double *)calloc(MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1),sizeof(double)); // MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1) is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if (a1 == NULL) {
        printf("Memory allocation failed [A]\n");
        exit(EXIT_FAILURE);
    }
    a2 = (double *)calloc(MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1),sizeof(double)); // MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1) is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if (a2 == NULL) {
        printf("Memory allocation failed [A]\n");
        exit(EXIT_FAILURE);
    }

    // To not use MAX DOFS Implementation, we use dofs1 and dofs2
    // To not add any more taskwaits or dependencies, we fill dofs1 and dofs2 during the store_coarse_grid function
    if (dofs1 == NULL) {
        dofs1 = (int *)malloc(MAXNODS*2 * sizeof(int));
        if (dofs1 == NULL) {
            printf("Error allocating memory for dofs1\n");
            exit(1);
        }
    }
    if (dofs2 == NULL) {
        dofs2 = (int *)malloc(MAXNODS*2 * sizeof(int));
        if (dofs2 == NULL) {
            printf("Error allocating memory for dofs2\n");
            exit(1);
        }
    }
}

void innit_iparm(MKL_INT *iparm) {
    //mkl_set_num_threads(1); // Set number of threads to 1 for MKL
    //int num_threads = omp_get_max_threads();
    iparm[0] = 1; // Use custom options
    iparm[1] = 3; // The parallel (OpenMP) version of the nested dissection algorithm
    iparm[7] = 0; // Number of performed iterative refinement steps (2 steps are done with perturbed pivots)
    iparm[9] = 13; // Pivot perturbation ((1e-13) to avoid zero pivots)

    // These two are disabled to be able to use iparm[23] 
    //iparm[10] = 1; // Scaling vectors (default, non symmetric matrices)
    //iparm[12] = 1; // Improved accuracy using (non-)symmetric weighted matchings.
    iparm[23] = 1; // 0 legacy parallelism, 1 two level factorization algorithm parallelism, 10 improved two level factorization algorithm parallelism for unsymmetric matrices
    iparm[24] = 2; // force matrix based parallel solve
    //iparm[33] = 1; // Identical solution independent on the number of processors.
    iparm[34] = 1; // index 0
}

#if 0
void mount_global_stiffness_matrix(int iel, int totaldof) {
    int index = iel*MAXDOF_SOLVER*MAXDOF_SOLVER;// each element "has" max dofs (extra padding dofs) //start_index[iel];
    int index_global;
    if (iel != 0) {
        // I = 0, J = 0
        index_global = iel == 1 ? 2 : (iel-1)*MAXDOF_SOLVER - (iel-2) + 1; // Right vertex of the previous element, +1 because fortran indexing
        id.irn[index] = index_global;
        id.jcn[index] = index_global;
        id.a[index] = stiff[id_thread][0][0]; 
        index += 1;
        // I == 0
        for (int j = 1; j < MAXDOF_SOLVER; j++) {
            id.irn[index] = index_global; // +1 to match indexing
            id.jcn[index] = index_global + MAXDOF_SOLVER-1 + (j-1);
            if (j < totaldof) {
                id.a[index] = stiff[id_thread][0][j];
            } else {
                id.a[index] = 0.0;
            }
            index++;
        }
        // J == 0
        for (int i = 1; i < MAXDOF_SOLVER; i++) {
            id.jcn[index] = index_global; // +1 to match indexing
            id.irn[index] = index_global + MAXDOF_SOLVER-1 + (i-1);
            if (i < totaldof) {
                id.a[index] = stiff[id_thread][i][0];
            } else {
                id.a[index] = 0.0;
            }
            index++;
        }
        // ELSE
        index_global = iel*MAXDOF_SOLVER - (iel-1) + 1; // Right vertex of this element, +1 because fortran indexing
        for(int i = 1; i < MAXDOF_SOLVER; i++) {
            for(int j = 1; j < MAXDOF_SOLVER; j++) {
                id.irn[index] = index_global + (i-1);
                id.jcn[index] = index_global + (j-1);
                if (i < totaldof && j < totaldof) {
                    id.a[index] = stiff[id_thread][i][j];
                }
                else if (i == j) {
                    id.a[index] = PIVOT_VALUE;
                }
                else {
                    id.a[index] = 0;
                }
                index++;
            }
        }
    } else {
        index_global = 1; // Right vertex of this element, +1 because fortran indexing
        for(int i = 0; i < MAXDOF_SOLVER; i++) {
            for(int j = 0; j < MAXDOF_SOLVER; j++) {
                id.irn[index] = index_global + i;
                id.jcn[index] = index_global + j;
                if (i < totaldof && j < totaldof) {
                    id.a[index] = stiff[id_thread][i][j];
                }
                else if (i == j) {
                    id.a[index] = PIVOT_VALUE;
                }
                else {
                    id.a[index] = 0;
                }
                index++;
            }
        }
    }
}


/*void mount_global_stiffness_matrix_CSC(int iel, char last, int totaldof, double *a) {
    int index;// each element "has" max dofs (extra padding dofs) //start_index[iel];
    int index_old;

    int index_xa;
    int index_global;
    int entries;
    //printf("iel = %d, totaldof = %d\n", iel, totaldof);
    //pause();
    if (iel != 0) {
        // I = 0, J = 0

        // iel == 1; it's the first element, so it has a different indexing second column second row
        // iel != 1; same perspective, has before, but we jump the first value of that row (+1)
        index_old = iel == 1 ? MAXDOF_SOLVER+1 : MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-2)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)) + 1;
        index_global = iel == 1 ? 1 : (iel-1)*MAXDOF_SOLVER - (iel-2); // Right vertex of the previous element, 0 indexing
        #pragma omp atomic update
        a[index_old] += stiff[id_thread][0][0];
        // Move the pointer to the end of this column
        index_old += MAXDOF_SOLVER-1;
        // J == 0 (fill the old column)
        for (int i = 1; i < MAXDOF_SOLVER; i++) {
            asub[index_old] = index_global + MAXDOF_SOLVER-1 + (i-1);
            if (i < totaldof) {
                a[index_old] = stiff[id_thread][i][0];
            } else {
                a[index_old] = 0.0;
            }
            index_old++;
        }
        // I == 0
        index = MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-1)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)); // First entry in the first column of the current element
        index_xa = iel*MAXDOF_SOLVER - (iel-1); // Right vertex of this element, 0 indexing
        for (int j = 1; j < MAXDOF_SOLVER; j++) {
            entries = j == 1 && !last ? MAXDOF_SOLVER*2 - 1 : MAXDOF_SOLVER;
            xa[index_xa+j] = index+entries; // Set next column pointer

            asub[index] = index_global; // row index of second dof of previous element

            if (j < totaldof) {
                a[index] = stiff[id_thread][0][j];
            } else {
                a[index] = 0.0;
            }
            index+=entries;
        }
        // ELSE
        index = MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-1)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)) + 1; // Second entry in the first column of the current element
        index_global = iel*MAXDOF_SOLVER - (iel-1); // Right vertex of this element, 0 indexing
        for(int j = 1; j < MAXDOF_SOLVER; j++) {
            for(int i = 1; i < MAXDOF_SOLVER; i++) {
                asub[index] = index_global + (i-1);
                if (i < totaldof && j < totaldof) {
                    if (i == 1 && j == 1) {
                        #pragma omp atomic update
                        a[index] += stiff[id_thread][i][j];
                    } else {
                        a[index] = stiff[id_thread][i][j];
                    }
                }
                else if (i == j) {
                    a[index] = PIVOT_VALUE;
                }
                else {
                    a[index] = 0;
                }
                index++;
            }
            if (j==1 && !last) index += MAXDOF_SOLVER - 1; // Skip the extra entries in the second column 
            // Skip first entry of every column, because it is already filled (I == 0)
            index++;
        }


    } else {
        index_global = 0; // Right vertex of this element, 0 indexing
        index_xa = 0; // Column pointer index
        index = 0; // Row/a index
        xa[index_xa] = 0; // Set the column pointer
        index_xa++; 
        for(int j = 0; j < MAXDOF_SOLVER; j++) { // j is the column index
            entries = j == 1 && !last ? MAXDOF_SOLVER*2 - 1 : MAXDOF_SOLVER; 
            
            xa[index_xa] = xa[index_xa-1] + entries; // Set the next column pointer
            index_xa++;
            for(int i = 0; i < MAXDOF_SOLVER; i++) { // i is the row index
                asub[index] = index_global + i;
                if (i < totaldof && j < totaldof) {
                    if (i == 1 && j == 1) {
                        #pragma omp atomic update
                        a[index] += stiff[id_thread][i][j];
                    } else {
                        a[index] = stiff[id_thread][i][j];
                    }
                }
                else if (i == j) {
                    a[index] = PIVOT_VALUE;
                }
                else {
                    a[index] = 0;
                }
                index++;
                // in case of j==1 we don't add the extra entries, the next element will
            }
            if (j==1 && !last) index += MAXDOF_SOLVER - 1; // Skip the extra entries in the second column
        }
        //printf("id_thread = %d, iel = %d, index = %d, index_xa = %d\n", id_thread, iel, index, index_xa);
    }
}*/

// chunk_first = 1 when the first element of the chunk, chunk_last = 1 when the last element of the chunk, last = 1 when the last element of the whole mesh
void mount_global_stiffness_matrix_CSC(int iel, char chunk_first, char chunk_last, char last, int totaldof, double *a) {
    int index;// each element "has" max dofs (extra padding dofs) //start_index[iel];
    int index_old;

    int index_xa;
    int index_global;
    int entries;
    //printf("iel = %d, totaldof = %d\n", iel, totaldof);
    //pause();
    if (iel != 0) {
        // I = 0, J = 0

        // iel == 1; it's the first element, so it has a different indexing second column second row
        // iel != 1; same perspective, has before, but we jump the first value of that row (+1)
        index_old = iel == 1 ? MAXDOF_SOLVER+1 : MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-2)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)) + 1;
        index_global = iel == 1 ? 1 : (iel-1)*MAXDOF_SOLVER - (iel-2); // Right vertex of the previous element, 0 indexing
        if (chunk_first) { // olny the first element of the chunk needs the atomic update
            #pragma omp atomic update
            a[index_old] += stiff[id_thread][0][0];
        } else {
            a[index_old] += stiff[id_thread][0][0];
        }
        
        // Move the pointer to the end of this column
        index_old += MAXDOF_SOLVER-1;
        // J == 0 (fill the old column)
        for (int i = 1; i < MAXDOF_SOLVER; i++) {
            asub[index_old] = index_global + MAXDOF_SOLVER-1 + (i-1);
            if (i < totaldof) {
                a[index_old] = stiff[id_thread][i][0];
            } else {
                a[index_old] = 0.0;
            }
            index_old++;
        }
        // I == 0
        index = MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-1)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)); // First entry in the first column of the current element
        index_xa = iel*MAXDOF_SOLVER - (iel-1); // Right vertex of this element, 0 indexing
        for (int j = 1; j < MAXDOF_SOLVER; j++) {
            entries = j == 1 && !last ? MAXDOF_SOLVER*2 - 1 : MAXDOF_SOLVER;
            xa[index_xa+j] = index+entries; // Set next column pointer

            asub[index] = index_global; // row index of second dof of previous element

            if (j < totaldof) {
                a[index] = stiff[id_thread][0][j];
            } else {
                a[index] = 0.0;
            }
            index+=entries;
        }
        // ELSE
        index = MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-1)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)) + 1; // Second entry in the first column of the current element
        index_global = iel*MAXDOF_SOLVER - (iel-1); // Right vertex of this element, 0 indexing
        for(int j = 1; j < MAXDOF_SOLVER; j++) {
            for(int i = 1; i < MAXDOF_SOLVER; i++) {
                asub[index] = index_global + (i-1);
                if (i < totaldof && j < totaldof) {
                    if (i == 1 && j == 1 && chunk_last) { // only the last element of the chunk needs the atomic update
                        #pragma omp atomic update
                        a[index] += stiff[id_thread][i][j];
                    } else {
                        a[index] = stiff[id_thread][i][j];
                    }
                }
                else if (i == j) {
                    a[index] = PIVOT_VALUE;
                }
                else {
                    a[index] = 0;
                }
                index++;
            }
            if (j==1 && !last) index += MAXDOF_SOLVER - 1; // Skip the extra entries in the second column 
            // Skip first entry of every column, because it is already filled (I == 0)
            index++;
        }


    } else {
        index_global = 0; // Right vertex of this element, 0 indexing
        index_xa = 0; // Column pointer index
        index = 0; // Row/a index
        xa[index_xa] = 0; // Set the column pointer
        index_xa++; 
        for(int j = 0; j < MAXDOF_SOLVER; j++) { // j is the column index
            entries = j == 1 && !last ? MAXDOF_SOLVER*2 - 1 : MAXDOF_SOLVER; 
            
            xa[index_xa] = xa[index_xa-1] + entries; // Set the next column pointer
            index_xa++;
            for(int i = 0; i < MAXDOF_SOLVER; i++) { // i is the row index
                asub[index] = index_global + i;
                if (i < totaldof && j < totaldof) {
                    if (i == 1 && j == 1 && chunk_last) { // only the last element of the chunk needs the atomic update
                        #pragma omp atomic update
                        a[index] += stiff[id_thread][i][j];
                    } else {
                        a[index] = stiff[id_thread][i][j];
                    }
                }
                else if (i == j) {
                    a[index] = PIVOT_VALUE;
                }
                else {
                    a[index] = 0;
                }
                index++;
                // in case of j==1 we don't add the extra entries, the next element will
            }
            if (j==1 && !last) index += MAXDOF_SOLVER - 1; // Skip the extra entries in the second column
        }
        //printf("id_thread = %d, iel = %d, index = %d, index_xa = %d\n", id_thread, iel, index, index_xa);
    }
}
#endif

// chunk_first = 1 when the first element of the chunk, chunk_last = 1 when the last element of the chunk, last = 1 when the last element of the whole mesh
void mount_global_stiffness_matrix_CSR(int iel, char chunk_first, char chunk_last, char last, int totaldof, double *a) {
    int index;// each element "has" max dofs (extra padding dofs) //start_index[iel];
    int index_old;

    int index_xa;
    int index_global;
    int entries;
    //printf("iel = %d, totaldof = %d\n", iel, totaldof);
    //pause();
    if (iel != 0) {
        // I = 0, J = 0

        // iel == 1; it's the first element, so it has a different indexing second column second row
        // iel != 1; same perspective, has before, but we jump the first value of that row (+1)
        index_old = iel == 1 ? MAXDOF_SOLVER+1 : MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-2)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)) + 1;
        index_global = iel == 1 ? 1 : (iel-1)*MAXDOF_SOLVER - (iel-2); // Right vertex of the previous element, 0 indexing
        if (chunk_first) { // olny the first element of the chunk needs the atomic update
            #pragma omp atomic update
            a[index_old] += stiff[id_thread][0][0];
        } else {
            a[index_old] += stiff[id_thread][0][0];
        }
        
        // Move the pointer to the end of this row
        index_old += MAXDOF_SOLVER-1;
        // I == 0 (fill the old row)
        for (int j = 1; j < MAXDOF_SOLVER; j++) {
            ja[index_old] = index_global + MAXDOF_SOLVER-1 + (j-1);
            if (j < totaldof) {
                a[index_old] = stiff[id_thread][0][j];
            } else {
                a[index_old] = 0.0;
            }
            index_old++;
        }
        // J == 0
        index = MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-1)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)); // First entry in the first column of the current element
        index_xa = iel*MAXDOF_SOLVER - (iel-1); // Right vertex of this element, 0 indexing
        for (int i = 1; i < MAXDOF_SOLVER; i++) {
            entries = i == 1 && !last ? MAXDOF_SOLVER*2 - 1 : MAXDOF_SOLVER;
            ia[index_xa+i] = index+entries; // Set next row pointer

            ja[index] = index_global; // row index of second dof of previous element

            if (i < totaldof) {
                a[index] = stiff[id_thread][i][0];
            } else {
                a[index] = 0.0;
            }
            index+=entries;
        }
        // ELSE
        index = MAXDOF_SOLVER*MAXDOF_SOLVER + MAXDOF_SOLVER-1 + (iel-1)*((MAXDOF_SOLVER-1)*(MAXDOF_SOLVER-1) + 2*(MAXDOF_SOLVER - 1)) + 1; // Second entry in the first row of the current element
        index_global = iel*MAXDOF_SOLVER - (iel-1); // Right vertex of this element, 0 indexing
        for(int i = 1; i < MAXDOF_SOLVER; i++) {
            for(int j = 1; j < MAXDOF_SOLVER; j++) {
                ja[index] = index_global + (j-1);
                if (i < totaldof && j < totaldof) {
                    if (i == 1 && j == 1 && chunk_last) { // only the last element of the chunk needs the atomic update
                        #pragma omp atomic update
                        a[index] += stiff[id_thread][i][j];
                    } else {
                        a[index] = stiff[id_thread][i][j];
                    }
                }
                else if (i == j) {
                    a[index] = PIVOT_VALUE;
                }
                else {
                    a[index] = 0;
                }
                index++;
            }
            if (i==1 && !last) index += MAXDOF_SOLVER - 1; // Skip the extra entries in the second row 
            // Skip first entry of every row, because it is already filled (J == 0)
            index++;
        }


    } else {
        index_global = 0; // Right vertex of this element, 0 indexing
        index_xa = 0; // Column pointer index
        index = 0; // Row/a index
        ia[index_xa] = 0; // Set the row pointer
        index_xa++; 
        for(int i = 0; i < MAXDOF_SOLVER; i++) { // j is the row index
            entries = i == 1 && !last ? MAXDOF_SOLVER*2 - 1 : MAXDOF_SOLVER; 
            
            ia[index_xa] = ia[index_xa-1] + entries; // Set the next row pointer
            index_xa++;
            for(int j = 0; j < MAXDOF_SOLVER; j++) { // j is the column index
                ja[index] = index_global + j;
                if (i < totaldof && j < totaldof) {
                    if (i == 1 && j == 1 && chunk_last) { // only the last element of the chunk needs the atomic update
                        #pragma omp atomic update
                        a[index] += stiff[id_thread][i][j];
                    } else {
                        a[index] = stiff[id_thread][i][j];
                    }
                }
                else if (i == j) {
                    a[index] = PIVOT_VALUE;
                }
                else {
                    a[index] = 0;
                }
                index++;
                // in case of j==1 we don't add the extra entries, the next element will
            }
            if (i==1 && !last) index += MAXDOF_SOLVER - 1; // Skip the extra entries in the second row
        }
        //printf("id_thread = %d, iel = %d, index = %d, index_xa = %d\n", id_thread, iel, index, index_xa);
    }
}

void mount_global_stiffness_matrix_CSR_no_max_dofs(int iel, char last, int totaldof, double *a, int *dofs) {
    int index, index_old; //start_index[iel];
    int index_global, prev_totaldof, next_totaldof;
    int index_ia, entries;
    
    
    next_totaldof = last ? 0 : dofs[(iel+1)*2] - dofs[(iel)*2]; // Number of dofs in the next element
    if (iel != 0) {
        prev_totaldof = iel == 1 ? dofs[0] : dofs[(iel-1)*2] - dofs[(iel-2)*2]; // Number of dofs in the previous element
        index_old = iel == 1 ? prev_totaldof + 1 : dofs[(iel-2)*2+1] + 1; // right vertex of the previous element, 0 indexing
        // I = 0, J = 0
        index_global = iel == 1 ? 1 : dofs[(iel-2)*2] - (iel-2); // Right vertex of the previous element, 0 indexing
        #pragma omp atomic update
        a[index_old] += stiff[id_thread][0][0]; 
        // Move the pointer to the end of this row
        index_old += prev_totaldof-1;
        // I == 0 (fill the old row)
        for (int j = 1; j < totaldof; j++) {
            ja[index_old] = index_global + prev_totaldof-1 + (j-1);
            a[index_old] = stiff[id_thread][0][j];
            index_old++;
        }
        // J == 0
        index = dofs[(iel-1)*2+1];
        index_ia = dofs[(iel-1)*2] - (iel-1); // Right vertex of this element, row number, 0 indexing
        for (int i = 1; i < totaldof; i++) {
            entries = i == 1 && !last ? totaldof + next_totaldof - 1 : totaldof;
            ia[index_ia+i] = index + entries;

            ja[index] = index_global;
            a[index] = stiff[id_thread][i][0];

            index+=entries;
        }

        // ELSE
        index = dofs[(iel-1)*2+1] + 1; // Right vertex of this element, 0 indexing
        index_global = dofs[(iel-1)*2] - (iel-1); // Right vertex of this element, 0 indexing
        for(int i = 1; i < totaldof; i++) {
            for(int j = 1; j < totaldof; j++) { 
                ja[index] = index_global + (j-1);
                if (i == 1 && j == 1) {
                    #pragma omp atomic update
                    a[index] += stiff[id_thread][i][j];
                } else {
                    a[index] = stiff[id_thread][i][j];
                }
                index++;
            }
            if (i==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second row
            // Skip first entry of every row, because it is already filled (J == 0)
            index++;
        }
    } else {
        index = 0;
        ia[0] = 0;
        index_global = 0; // Right vertex of this element, 0 indexing
        index_ia = 1;
        for(int i = 0; i < totaldof; i++) {
            entries = i == 1 ? totaldof + next_totaldof - 1 : totaldof;
            ia[index_ia] = ia[index_ia-1] + entries;
            for(int j = 0; j < totaldof; j++) {
                ja[index] = index_global + j;
                if (i == 1 && j == 1) {
                    #pragma omp atomic update
                    a[index] += stiff[id_thread][i][j];
                } else {
                    a[index] = stiff[id_thread][i][j];
                }
                index++;
            }
            // !last in case we have just one element
            if (i==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second row
            index_ia++;
        }
    }
}


#if 0
void Print_Dense_Matrix(char *name, SuperMatrix *A)
{
    DNformat *Astore = (DNformat *) A->Store;
    double *dp = (double *) Astore->nzval;
    int m = A->nrow;
    int n = A->ncol;

    printf("Matrix %s (%d x %d):\n", name, m, n);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            printf("%lf ", dp[i + j * m]);  // column-major order
        }
        printf("\n");
    }
}


// Convert COO format to CSC format
typedef struct {
    int row, col;
    double val;
} coo_entry;

int compare_entries(const void *aa, const void *b) {
    const coo_entry *ea = (const coo_entry *)aa;
    const coo_entry *eb = (const coo_entry *)b;
    if (ea->col != eb->col) return ea->col - eb->col;
    return ea->row - eb->row;
}

int coo_to_csc(int nnz, int nrows, int ncols,
               const int *coo_rows, const int *coo_cols, const double *coo_vals,
               int *csc_colptr, int *csc_rowind, double *csc_vals) {
    coo_entry *entries = malloc(nnz * sizeof(coo_entry));
    if (!entries) return -1;

    // Convert to 0-based and prepare entries
    for (int i = 0; i < nnz; i++) {
        entries[i].row = coo_rows[i] - 1;
        entries[i].col = coo_cols[i] - 1;
        entries[i].val = coo_vals[i];
    }

    // Sort by (col, row)
    qsort(entries, nnz, sizeof(coo_entry), compare_entries);

    // Initialize colptr
    for (int i = 0; i <= ncols; i++) csc_colptr[i] = 0;

    // Count number of entries per column (after summing)
    int nnz_csc = 0;
    for (int i = 0; i < nnz; ) {
        int row = entries[i].row;
        int col = entries[i].col;
        double sum = entries[i].val;

        int j = i + 1;
        while (j < nnz && entries[j].row == row && entries[j].col == col) {
            sum += entries[j].val;
            j++;
        }

        csc_rowind[nnz_csc] = row;
        csc_vals[nnz_csc] = sum;
        csc_colptr[col + 1]++;
        nnz_csc++;

        i = j;
    }

    // Convert colptr to cumulative form
    for (int i = 0; i < ncols; i++)
        csc_colptr[i + 1] += csc_colptr[i];

    free(entries);
    return nnz_csc;
}
#endif

// 1 thread to create tasks, iters are batched in chunks to create tasks, first call
// uses adapt_hp array ELEMENTS and is linked to steps 1 and 3.1
void solver_single_chunks_first_1_preparation(element_refined *ELEMENTS) {
    int ch, end_chunk;

    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk   = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: store_deps[0][chunk_id], store_deps[0][chunk_id+1])
        {
            for(int iel = ch; iel < end_chunk; iel++) {
                int na, ndof;
                int ndoft = 0;
                int dof_start = iel == 0 ? 2 : dofs1[(iel-1)*2] - (iel-1) + 1; 
                int totaldof = 0;
                
                logic_extra_mem_first_1(Tree[id_thread], &(ELEMENTS[iel]));
                int mdle = ELEMENTS[iel].middle_node;
                int mdle_order = NODES[mdle-1].order-1;


                // will only be 2 vertex nodes in 1D
                totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

                // Will only be 1 middle node in 1D
                totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs
                
                // Get modified element stiffness matrix and load vector
                int nod1[2] = {ELEMENTS[iel].vert[0], ELEMENTS[iel].vert[1]};
                // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
                elem_extra_mem(mdle, totaldof, stiff[id_thread], zxload[id_thread], nod1, 0);

                // Accumulate the element stiffness matrix into the global stiffness matrix
                //mount_global_stiffness_matrix(iel, totaldof);
                char last = (iel == end_chunk-1) && (chunk_id == num_chunks-1); // if last chunk and element = true, else false
                
                mount_global_stiffness_matrix_CSR_no_max_dofs(iel, last, totaldof, a1, dofs1);
                //mount_global_stiffness_matrix_CSR(iel, iel == ch, iel == end_chunk-1, last, totaldof, a1);
                //mount_global_stiffness_matrix_CSC(iel, last, totaldof, a1);

                // Pointer to map from element local dof to global dof
                // Left vertex node
                //nod = nod1[0]-1; // -1 To match indexing
                ndof = NREQNS;
                if (iel == 0) {
                    na = 0;
                } else if (iel == 1) {
                    na = 1;
                } else {
                    na = dofs1[(iel-2)*2] - (iel-2); // iel-2, right vertex of the previous element +1-1
                }
                if (iel == ch) {
                    //na = chunk_id == 0 ? 0 : 2+(iel-1)*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        #pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                } else {
                    //na = 2+(iel-1)*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        //#pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                }
                // Right vertex node
                //nod = nod1[1]-1; // -1 To match indexing
                ndof = NREQNS;
                na = dof_start-1;
                if (iel == end_chunk-1) {
                    //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        #pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                } else {
                    //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        //#pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                }
                // Middle node
                //nod = mdle-1; // -1 To match indexing
                ndof = mdle_order*NREQNS;
                //na = 2+iel*(MAXDOF_SOLVER-1);
                na = dof_start;
                for (int k = 1; k <= ndof; k++) {
                    //#pragma omp atomic update
                    rhs1[na + k - 1] += zxload[id_thread][ndoft];

                    ndoft += 1;
                }
                /*for (int k = ndof + 1; k <= MAXDOF_SOLVER-2; k++) {
                    rhs1[na + k - 1] = 0.0;
                    ndoft += 1;
                }*/
            }
        }
    }
}

void solver_single_chunks_first_1_solve(element_refined *ELEMENTS) {
    // Solve the system of equations using PARDISO
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = dofs1[(NR_ELEM-1)*2] - (NR_ELEM-1); //1 + NR_ELEM*(MAXDOF_SOLVER-1); // Number of rows
    for (int i = 0; i < 64; i++) {
        pt[i] = NULL;
        iparm[i] = 0;
    }
    innit_iparm(iparm); // Initialize iparm with default values

    #ifdef RECORD
    TIME_SOLVER = -omp_get_wtime();
    #else
    TIME_SOLVER -= omp_get_wtime();
    #endif
    
    // Reordering and symbolic factorization
    phase = 11;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a1, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO symbolic factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Numerical factorization
    phase = 22;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a1, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO numerical factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Back substitution (no iterative refinement)
    phase = 33;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a1, ia, ja, NULL, &nrhs,
            iparm, &msglvl, rhs1, x, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO back substitution, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Release memory
    phase = -1;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, NULL, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO memory release, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    TIME_SOLVER += omp_get_wtime();

    /*for (int i = 0; i < dofs1[(NR_ELEM-1)*2+1]; i++) {
        a1[i] = 0.0; // passar para varias tasks divididas em num_chunks
    }*/
}

void solver_single_chunks_first_preparation(element_refined *ELEMENTS) {
    int ch, end_chunk;

    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: store_deps[0][chunk_id], store_deps[0][chunk_id+1])
        {
            int index_chunk = chunk_id;
            int sub_end_chunk = sub_chunk_size[index_chunk];
            int start_chunk = index_chunk == 0 ? 0 : sub_chunk_size[index_chunk-1];
            for(int iel = start_chunk; iel < sub_end_chunk; iel++) {
                int na, ndof;
                int ndoft = 0;
                int dof_start = iel == 0 ? 2 : dofs1[(iel-1)*2] - (iel-1) + 1; 
                int totaldof = 0;
                
                int mdle = ELEMENTS[iel].middle_node;
                int mdle_order = NODES[mdle-1].order-1;

                // will only be 2 vertex nodes in 1D
                totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

                // Will only be 1 middle node in 1D
                totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs

                // Get modified element stiffness matrix and load vector
                int nod1[2] = {ELEMENTS[iel].vert[0], ELEMENTS[iel].vert[1]};
                // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
                elem_extra_mem(mdle, totaldof, stiff[id_thread], zxload[id_thread], nod1, 0);

                // Accumulate the element stiffness matrix into the global stiffness matrix
                //mount_global_stiffness_matrix(iel, totaldof);
                char last = (iel == sub_end_chunk-1) && (index_chunk == num_chunks-1); // if last chunk and element = true, else false
                
                mount_global_stiffness_matrix_CSR_no_max_dofs(iel, last, totaldof, a1, dofs1);
                //mount_global_stiffness_matrix_CSR(iel, iel == start_chunk, iel == sub_end_chunk-1, last, totaldof, a1);
                //mount_global_stiffness_matrix_CSC(iel, last, totaldof, a1);

                // Pointer to map from element local dof to global dof
                // Left vertex node
                //nod = nod1[0]-1; // -1 To match indexing
                ndof = NREQNS;
                if (iel == 0) {
                    na = 0;
                } else if (iel == 1) {
                    na = 1;
                } else {
                    na = dofs1[(iel-2)*2] - (iel-2); // iel-2, right vertex of the previous element +1-1
                }
                if (iel == start_chunk) {
                    //na = index_chunk == 0 ? 0 : 2+(iel-1)*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        #pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                } else {
                    //na = 2+(iel-1)*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        //#pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                }
                // Right vertex node
                //nod = nod1[1]-1; // -1 To match indexing
                ndof = NREQNS;
                na = dof_start-1;
                if (iel == sub_end_chunk-1) {
                    //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        #pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                } else {
                    //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                    for(int k = 1; k <= ndof; k++) {
                        //#pragma omp atomic update
                        rhs1[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                }

                // Middle node
                //nod = mdle-1; // -1 To match indexing
                ndof = mdle_order*NREQNS;
                //na = 2+iel*(MAXDOF_SOLVER-1);
                na = dof_start;
                for (int k = 1; k <= ndof; k++) {
                    //#pragma omp atomic update
                    rhs1[na + k - 1] += zxload[id_thread][ndoft];

                    ndoft += 1;
                }
                /*for (int k = ndof + 1; k <= MAXDOF_SOLVER-2; k++) {
                    rhs1[na + k - 1] = 0.0;
                    ndoft += 1;
                }*/
            }
        }
    }
}

void solver_single_chunks_first_solve(element_refined *ELEMENTS) {
    // Update the values, previously they were updated in the final of hp_strategy and beggining of store_coarse_grid
    compact_locals();
    NR_ELEM = NRELES;

    // Solve the system of equations using PARDISO
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = dofs1[(NR_ELEM-1)*2] - (NR_ELEM-1); // 1 + NR_ELEM*(MAXDOF_SOLVER-1); // Number of rows
    for (int i = 0; i < 64; i++) {
        pt[i] = NULL;
        iparm[i] = 0;
    }
    innit_iparm(iparm); // Initialize iparm with default values

    #ifdef RECORD
    TIME_SOLVER = -omp_get_wtime();
    #else
    TIME_SOLVER -= omp_get_wtime();
    #endif 

    // Reordering and symbolic factorization
    phase = 11;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a1, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO symbolic factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Numerical factorization
    phase = 22;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a1, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO numerical factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Back substitution (no iterative refinement)
    phase = 33;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a1, ia, ja, NULL, &nrhs,
            iparm, &msglvl, rhs1, x, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO back substitution, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Release memory
    phase = -1;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, NULL, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver1: Error in PARDISO memory release, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    TIME_SOLVER += omp_get_wtime();

    /*for (int i = 0; i < dofs1[(NR_ELEM-1)*2+1]; i++) {
        a1[i] = 0.0; // passar para varias tasks divididas em num_chunks
    }*/

    num_chunks = NR_ELEM > threads * CHUNKS ? threads * CHUNKS : NR_ELEM;
    base = NR_ELEM / num_chunks;
    rest = NR_ELEM % num_chunks;
}

void solver_single_chunks_first_store(element_refined *ELEMENTS) {
    int ch, end_chunk;

    end_chunk = base + min(1, rest);
    #ifdef STEP2
    #pragma omp task depend(out: exact_deps[0][0])
    #else
    #pragma omp task depend(out: hpref_deps[0][0])
    #endif
    {
        int nod, na, ndof;

        // Reset a1 on all elements of chunk at once 
        #pragma omp simd
        for (int i = 0; i < dofs1[(end_chunk-1)*2+1]; i++) {
            a1[i] = 0.0; // zero out the matrix
        }

        // Left vertex node
        nod = ELEMENTS[0].vert[0]-1; // -1 To match the indexing
        na = 0;
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[ivar] = x[na];
            rhs1[na] = 0.0; // zero out the rhs
            na += 1;
        }

        for(int iel = 0; iel < end_chunk; iel++) {
            int nod, na, ndof;
            int mdle = ELEMENTS[iel].middle_node;
            int dof_start = iel == 0 ? 2 : dofs1[(iel-1)*2] - (iel-1) + 1; 

            // Right vertex node
            nod = ELEMENTS[iel].vert[1]-1; // -1 To match the indexing
            na = dof_start-1; // 2+iel*(MAXDOF_SOLVER-1)-1;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[ivar] = x[na];
                rhs1[na] = 0.0; // zero out the rhs
                na += 1;
            }
            
            // Middle node
            ndof = (NODES[mdle-1].order-1)*NREQNS;
            if (ndof != 0) {
                nod = mdle-1; // -1 To match the indexing
                na = dof_start; // 2+iel*(MAXDOF_SOLVER-1);
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int k = 0; k < ndof; k++) {
                        NODES[nod].zdofs[ivar][k] = x[na];
                        rhs1[na] = 0.0; // zero out the rhs
                        na += 1;
                    }
                }
            }
        }
    }
    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #ifdef STEP2
        #pragma omp task depend(out: exact_deps[0][chunk_id])
        #else
        #pragma omp task depend(out: hpref_deps[0][chunk_id])
        #endif
        {
            // Reset a1 on all elements of chunk at once 
            #pragma omp simd
            for (int i = dofs1[(ch-1)*2+1]; i < dofs1[(end_chunk-1)*2+1]; i++) {
                a1[i] = 0.0; // zero out the matrix
            }

            for(int iel = ch; iel < end_chunk; iel++) {
                int nod, na, ndof;
                int mdle = ELEMENTS[iel].middle_node;
                int dof_start = dofs1[(iel-1)*2] - (iel-1) + 1; 

                // Right vertex node
                nod = ELEMENTS[iel].vert[1]-1; // -1 To match the indexing
                na = dof_start-1; // 2+iel*(MAXDOF_SOLVER-1)-1;
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    NVERS[nod].zdofs[ivar] = x[na];
                    rhs1[na] = 0.0; // zero out the rhs
                    na += 1;
                }
                
                // Middle node
                ndof = (NODES[mdle-1].order-1)*NREQNS;
                if (ndof != 0) {
                    nod = mdle-1; // -1 To match the indexing
                    na = dof_start; // 2+iel*(MAXDOF_SOLVER-1);
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        for (int k = 0; k < ndof; k++) {
                            NODES[nod].zdofs[ivar][k] = x[na];
                            rhs1[na] = 0.0; // zero out the rhs
                            na += 1;
                        }
                    }
                }
            }
        }
    } 
}

// 1 thread to create tasks, iters are batched in chunks to create tasks, second call
// uses adapt_hp array ELEMENTS and is linked to steps 3.1 and 3.3
// I use NR_ELEM*2 instead of NRLELES because it allows me to only compact the arrays of hpref after the taskwait
// This only works because each elem in NR_ELEM will be divided into 2 elements in the adapt_hp
void solver_single_chunks_second_preparation(element_refined *ELEMENTS) {
    int ch, end_chunk;

    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: shift_deps[0][chunk_id]) //depend(out: for_deps[1][end_chunk-1])
        {
            for(int iel_c = ch; iel_c < end_chunk; iel_c++) {
                int mdle_father = ELEMENTS[iel_c].middle_node;
                int mdle_order = NODES[mdle_father-1].order; //-1+1
                int vertex = NODES[mdle_father-1].sons[2];
                for (int s = 0; s < 2; s++) { // 2 sons
                    int iel = iel_c*2 + s;
                    int na, ndof;
                    int ndoft = 0;
                    int dof_start = iel == 0 ? 2 : dofs2[(iel-1)*2] - (iel-1) + 1; 
                    int totaldof = 0;

                    int mdle = NODES[mdle_father-1].sons[s]; // Get the middle node of the son

                    // will only be 2 vertex nodes in 1D
                    totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

                    // Will only be 1 middle node in 1D
                    totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs

                    // Get modified element stiffness matrix and load vector
                    int nod1[2];
                    if (s==0) {
                        nod1[0] = ELEMENTS[iel_c].vert[0];
                        nod1[1] = vertex;
                    } else {
                        nod1[0] = vertex;
                        nod1[1] = ELEMENTS[iel_c].vert[1];
                    }
                    // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
                    elem_extra_mem(mdle, totaldof, stiff[id_thread], zxload[id_thread], nod1, 0);

                    // Accumulate the element stiffness matrix into the global stiffness matrix
                    //mount_global_stiffness_matrix(iel, totaldof);
                    char last = (iel == (end_chunk*2)-1) && (chunk_id == num_chunks-1); // if last chunk and element = true, else false
                    
                    mount_global_stiffness_matrix_CSR_no_max_dofs(iel, last, totaldof, a2, dofs2);
                    //mount_global_stiffness_matrix_CSR(iel, iel == ch*2, iel == (end_chunk*2)-1, last, totaldof, a2);
                    //mount_global_stiffness_matrix_CSC(iel, last, totaldof, a2);

                    // Pointer to map from element local dof to global dof
                    // Left vertex node
                    //nod = nod1[0]-1; // -1 To match indexing
                    ndof = NREQNS;
                    if (iel == 0) {
                        na = 0;
                    } else if (iel == 1) {
                        na = 1;
                    } else {
                        na = dofs2[(iel-2)*2] - (iel-2); // iel-2, right vertex of the previous element +1-1
                    }  
                    if (iel == ch*2) {
                        //na = chunk_id == 0 ? 0 : 2+(iel-1)*(MAXDOF_SOLVER-1)-1;
                        for(int k = 1; k <= ndof; k++) {
                            #pragma omp atomic update
                            rhs2[na + k - 1] += zxload[id_thread][ndoft];

                            ndoft += 1;
                        }
                    } else {
                        //na = 2+(iel-1)*(MAXDOF_SOLVER-1)-1;
                        for(int k = 1; k <= ndof; k++) {
                            //#pragma omp atomic update
                            rhs2[na + k - 1] += zxload[id_thread][ndoft];

                            ndoft += 1;
                        }
                    }

                    // Right vertex node
                    //nod = nod1[1]-1; // -1 To match indexing
                    ndof = NREQNS;
                    na = dof_start-1;
                    if (iel == (end_chunk*2)-1) {
                        //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                        for(int k = 1; k <= ndof; k++) {
                            #pragma omp atomic update
                            rhs2[na + k - 1] += zxload[id_thread][ndoft];

                            ndoft += 1;
                        }
                    } else {
                        //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                        for(int k = 1; k <= ndof; k++) {
                            //#pragma omp atomic update
                            rhs2[na + k - 1] += zxload[id_thread][ndoft];

                            ndoft += 1;
                        }
                    }

                    // Middle node
                    //nod = mdle-1; // -1 To match indexing
                    ndof = mdle_order*NREQNS;
                    //na = 2+iel*(MAXDOF_SOLVER-1);
                    na = dof_start;
                    for (int k = 1; k <= ndof; k++) {
                        //#pragma omp atomic update
                        rhs2[na + k - 1] += zxload[id_thread][ndoft];

                        ndoft += 1;
                    }
                    /*for (int k = ndof + 1; k <= MAXDOF_SOLVER-2; k++) {
                        rhs2[na + k - 1] = 0.0;
                        ndoft += 1;
                    }*/
                }
            }
        }
    }

    // Save current dof by shifting them to the second position
    end_chunk = base + min(1, rest);
    #pragma omp task depend(in: shift_deps[0][0]) //depend(out: hpref_deps2[0][0])
    {
        int mdle = ELEMENTS[0].middle_node;
        int nod = ELEMENTS[0].vert[0]-1;
        int ndof;
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
        }
        nod = ELEMENTS[0].vert[1]-1;
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
        }
        // New vertice
        nod = NODES[mdle-1].sons[2]-1;
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
        }

        // Original middle node
        nod = mdle-1;
        ndof = NODES[nod].order - 1;
        if (ndof > 0) {
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < ndof; j++) {
                    NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                }
            }
        }
        // New middle nodes
        nod = NODES[mdle-1].sons[0]-1;
        ndof = NODES[nod].order - 1;
        if (ndof > 0) {
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < ndof; j++) {
                    NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                }
            }
        }
        nod = NODES[mdle-1].sons[1]-1;
        ndof = NODES[nod].order - 1;
        if (ndof > 0) {
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < ndof; j++) {
                    NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                }
            }
        }

        for (int iel = 1; iel < end_chunk; iel++) {
            // Original vertices first
            int nod;
            int mdle = ELEMENTS[iel].middle_node;
            int ndof;
            nod = ELEMENTS[iel].vert[1]-1;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
            }
            // New vertice
            nod = NODES[mdle-1].sons[2]-1;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
            }

            // Original middle node
            nod = mdle-1;
            ndof = NODES[nod].order - 1;
            if (ndof > 0) {
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int j = 0; j < ndof; j++) {
                        NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                    }
                }
            }
            // New middle nodes
            nod = NODES[mdle-1].sons[0]-1;
            ndof = NODES[nod].order - 1;
            if (ndof > 0) {
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int j = 0; j < ndof; j++) {
                        NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                    }
                }
            }
            nod = NODES[mdle-1].sons[1]-1;
            ndof = NODES[nod].order - 1;
            if (ndof > 0) {
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int j = 0; j < ndof; j++) {
                        NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                    }
                }
            }
        }
    }

    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: shift_deps[0][chunk_id]) //depend(out: hpref_deps2[0][chunk_id])
        {
            for (int iel = ch; iel < end_chunk; iel++) {
                // Original vertices first
                int nod;
                int mdle = ELEMENTS[iel].middle_node;
                int ndof;
                nod = ELEMENTS[iel].vert[1]-1;
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
                }
                // New vertice
                nod = NODES[mdle-1].sons[2]-1;
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
                }

                // Original middle node
                nod = mdle-1;
                ndof = NODES[nod].order - 1;
                if (ndof > 0) {
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        for (int j = 0; j < ndof; j++) {
                            NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                        }
                    }
                }
                // New middle nodes
                nod = NODES[mdle-1].sons[0]-1;
                ndof = NODES[nod].order - 1;
                if (ndof > 0) {
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        for (int j = 0; j < ndof; j++) {
                            NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                        }
                    }
                }
                nod = NODES[mdle-1].sons[1]-1;
                ndof = NODES[nod].order - 1;
                if (ndof > 0) {
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        for (int j = 0; j < ndof; j++) {
                            NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                        }
                    }
                }
            }
        }
    }
}

void solver_single_chunks_second_solve(element_refined *ELEMENTS) {
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = dofs2[(NR_ELEM*2-1)*2] - (NR_ELEM*2-1); // 1 + 2*NR_ELEM*(MAXDOF_SOLVER-1); // Number of rows
    for (int i = 0; i < 64; i++) {
        pt[i] = NULL;
        iparm[i] = 0;
    }
    innit_iparm(iparm); // Initialize iparm with default values


    TIME_SOLVER -= omp_get_wtime();

    // Reordering and symbolic factorization
    phase = 11;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a2, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver2: Error in PARDISO symbolic factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Numerical factorization
    phase = 22;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a2, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver2: Error in PARDISO numerical factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Back substitution (no iterative refinement)
    phase = 33;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a2, ia, ja, NULL, &nrhs,
            iparm, &msglvl, rhs2, x, &error);
    if (error != 0) {
        printf("solver2: Error in PARDISO back substitution, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Release memory
    phase = -1;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, NULL, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver2: Error in PARDISO memory release, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    TIME_SOLVER += omp_get_wtime();

    /*for (int i = 0; i < dofs2[(NR_ELEM*2-1)*2+1]; i++) {
        a2[i] = 0.0; // passar para varias tasks divididas em num_chunks
    }*/
}

void solver_single_chunks_second_store(element_refined *ELEMENTS) {
    int ch, end_chunk;

    #pragma omp task
    {
        // Loop through all threads to get the total number of dof
        compact_results();
    }

    end_chunk = base + min(1, rest);
    #pragma omp task depend(out: comp_err_deps[0][0])
    {
        int nod, na, ndof;

        // Reset a2 on all elements of chunk at once 
        #pragma omp simd
        for (int i = 0; i < dofs2[(end_chunk*2-1)*2+1]; i++) {
            a2[i] = 0.0; // zero out the matrix
        }

        // FOR ELEM 0
        // Left vertex node
        nod = ELEMENTS[0].vert[0]-1; // -1 To match the indexing
        na = 0;
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[ivar] = x[na];
            rhs2[na] = 0.0; // zero out the rhs
            na += 1;
        }

        for(int iel_c = 0; iel_c < end_chunk; iel_c++) {
            int mdle_father = ELEMENTS[iel_c].middle_node;
            int mdle_order = NODES[mdle_father-1].order; //-1+1
            for (int s = 0; s < 2; s++) { // 2 sons
                int iel = iel_c*2 + s;
                int dof_start = iel == 0 ? 2 : dofs2[(iel-1)*2] - (iel-1) + 1; 

                // Right vertex node
                nod = s == 0 ? NODES[mdle_father-1].sons[2]-1 : ELEMENTS[iel_c].vert[1]-1; // -1 To match the indexing
                //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                na = dof_start-1;
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    NVERS[nod].zdofs[ivar] = x[na];
                    rhs2[na] = 0.0; // zero out the rhs
                    na += 1;
                }
                
                // Middle node
                ndof = mdle_order*NREQNS;
                if (ndof != 0) {
                    nod = NODES[mdle_father-1].sons[s]-1; // -1 To match the indexing
                    //na = 2+iel*(MAXDOF_SOLVER-1);
                    na = dof_start;
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        for (int k = 0; k < ndof; k++) {
                            NODES[nod].zdofs[ivar][k] = x[na];
                            rhs2[na] = 0.0; // zero out the rhs
                            na += 1;
                        }
                    }
                }
            }
        }
    }
    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(out: comp_err_deps[0][chunk_id])
        {
            // Reset a2 on all elements of chunk at once 
            #pragma omp simd
            for (int i = dofs2[(ch*2-1)*2+1]; i < dofs2[(end_chunk*2-1)*2+1]; i++) {
                a2[i] = 0.0; // zero out the matrix
            }

            for(int iel_c = ch; iel_c < end_chunk; iel_c++) {
                int mdle_father = ELEMENTS[iel_c].middle_node;
                int mdle_order = NODES[mdle_father-1].order; //-1+1
                for (int s = 0; s < 2; s++) { // 2 sons
                    int iel = iel_c*2 + s;
                    int nod, na, ndof;
                    int dof_start = dofs2[(iel-1)*2] - (iel-1) + 1; 

                    // Right vertex node
                    nod = s == 0 ? NODES[mdle_father-1].sons[2]-1 : ELEMENTS[iel_c].vert[1]-1; // -1 To match the indexing
                    //na = 2+iel*(MAXDOF_SOLVER-1)-1;
                    na = dof_start-1;
                    for (int ivar = 0; ivar < NREQNS; ivar++) {
                        NVERS[nod].zdofs[ivar] = x[na];
                        rhs2[na] = 0.0; // zero out the rhs
                        na += 1;
                    }
                    
                    // Middle node
                    ndof = mdle_order*NREQNS;
                    if (ndof != 0) {
                        nod = NODES[mdle_father-1].sons[s]-1; // -1 To match the indexing
                        //na = 2+iel*(MAXDOF_SOLVER-1);
                        na = dof_start;
                        for (int ivar = 0; ivar < NREQNS; ivar++) {
                            for (int k = 0; k < ndof; k++) {
                                NODES[nod].zdofs[ivar][k] = x[na];
                                rhs2[na] = 0.0; // zero out the rhs
                                na += 1;
                            }
                        }
                    }
                }
            }
        }
    }
}