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

#include "solver.h"

#define USE_COMM_WORLD -987654
#define MAXDOF_SOLVER (NPMAX) //  because of "if (ELEMENTS[iel].order < NPMAX - 2) {" else it just does h-ref, so max 8 dofs, but in fine grid it reaches 9
#define NR_VERT 2 // Number of vertex nodes in 1D
#define NR_MID 1 // Number of middle nodes in 1D

double TIME_SOLVER = 0;
int ITERATION;
// 1 MDOFI*MDOFI matrix for each thread
double*** stiff;
// 1 MDOFI vector for each thread
double** zxload;

// 1 elem_node for each element, node number and conectivities for elem
//elem_node* elems;

//int *start_index;
int *dofs;
int *dofs_tmp;
//int *nod1_alloc;
//int* middle_nodes;

//double *zrhs1;

/* Number of global nodes/degrees of freedom */
//int nrnod1 = 0;
//int nrdof1 = 0;
/* Length of ELTVAR, A_ELT */
//int leltvar = 0;
//int laelt = 0;
//int naelt = 0;
/* Additional integer variable */
//int nrdof1_tot = 0;
double *rhs;
double *x;
MKL_INT *ia;
MKL_INT *ja;
double *a;


void solver_init_extra_mem_hillis_1setup() {
    // First time initialization of structures
    // Allocate memory for stiff for each thread
    int num_threads = omp_get_max_threads();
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
    // Allocate memory for elems
    //if (elems == NULL) {
    //    elems = (elem_node *)malloc(MAXNODS * sizeof(elem_node));
    //}
    // Allocate memory for start_index
    //if (start_index == NULL) {
        //start_index = (int *)malloc(MAXNODS * sizeof(int));
    //}
    // Allocate memory for dofs
    if (dofs == NULL) {
        dofs = (int *)malloc(MAXNODS*2 * sizeof(int));
    }
    if (dofs_tmp == NULL) {
        dofs_tmp = (int *)malloc(MAXNODS*2 * sizeof(int));
    }
    // Allocate memory for nod1_alloc
    /*if (nod1_alloc == NULL) {
        nod1_alloc = (int *)malloc((MAXNODS + MAXVERS) * sizeof(int));
    }*/
    // Allocate memory for middle_nodes
    /*if (middle_nodes == NULL) {
        middle_nodes = (int *)malloc(MAXNODS * sizeof(int));
    }*/
    if (dofs == NULL || dofs_tmp == NULL) {
        printf("Error allocating memory for dofs, dofs_tmp\n");
        exit(1);
    }

    int MAXDOFS_not_repeated = (MAXDOF_SOLVER-2)*MAXNODS + 2*MAXVERS; // Maximum amount of DOFS
    if(rhs == NULL) {
        rhs = (double *)calloc(MAXDOFS_not_repeated, sizeof(double));
        if(rhs == NULL) {
            printf("Memory allocation failed [RHS]\n");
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
    ja = (MKL_INT *)malloc(MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1) * sizeof(MKL_INT)); // MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1) is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if(ja == NULL) {
        printf("Memory allocation failed [JA]\n");
        exit(EXIT_FAILURE);
    }
    ia = (MKL_INT *)malloc((MAXDOF_SOLVER*MAXNODS+1) * sizeof(MKL_INT)); // MAXDOF_SOLVER*MAXNODS is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if(ia == NULL) {
        printf("Memory allocation failed [IA]\n");
        exit(EXIT_FAILURE);
    }
    a = (double *)calloc(MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1),sizeof(double)); // MAXDOF_SOLVER*MAXDOF_SOLVER*MAXNODS-(MAXNODS-1) is the maximum number of entries possible if All elements have MAXDOF_SOLVER dofs
    if (a == NULL) {
        printf("Memory allocation failed [A]\n");
        exit(EXIT_FAILURE);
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
void mount_global_stiffness_matrix(int iel, int totaldof, int id_thread) {
    int index = iel == 0 ? 0: dofs[(iel-1)*2+1]; //start_index[iel];
    int index_global, dofs_prev_elem;
    if (iel != 0) {
        // I = 0, J = 0
        index_global = iel == 1 ? 2 : dofs[(iel-2)*2] - (iel-2) + 1; // Right vertex of the previous element, +1 because fortran indexing
        id.irn[index] = index_global;
        id.jcn[index] = index_global;
        id.a[index] = stiff[id_thread][0][0]; 
        index += 1;
        // I == 0
        dofs_prev_elem = iel == 1 ? dofs[0] : dofs[(iel-1)*2] - dofs[(iel-2)*2]; // Number of dofs in the previous element
        for (int j = 1; j < totaldof; j++) {
            id.irn[index] = index_global; // +1 to match indexing
            id.jcn[index] = index_global + dofs_prev_elem-1 + (j-1);
            id.a[index] = stiff[id_thread][0][j];
            index++;
        }
        // J == 0
        for (int i = 1; i < totaldof; i++) {
            id.jcn[index] = index_global; // +1 to match indexing
            id.irn[index] = index_global + dofs_prev_elem-1 + (i-1);
            id.a[index] = stiff[id_thread][i][0];
            index++;
        }
        // ELSE
        index_global = dofs[(iel-1)*2] - (iel-1) + 1; // Right vertex of this element, +1 because fortran indexing
        for(int i = 1; i < totaldof; i++) {
            for(int j = 1; j < totaldof; j++) {
                id.irn[index] = index_global + (i-1);
                id.jcn[index] = index_global + (j-1);
                id.a[index] = stiff[id_thread][i][j];
                index++;
            }
        }
    } else {
        index_global = 1; // Right vertex of this element, +1 because fortran indexing
        for(int i = 0; i < totaldof; i++) {
            for(int j = 0; j < totaldof; j++) {
                id.irn[index] = index_global + i;
                id.jcn[index] = index_global + j;
                id.a[index] = stiff[id_thread][i][j];
                index++;
            }
        }
    }
}

void mount_global_stiffness_matrix_CSC(int iel, char last, int totaldof, int id_thread) {
    int index, index_old; //start_index[iel];
    int index_global, prev_totaldof, next_totaldof;
    int index_xa, entries;
    
    
    next_totaldof = last ? 0 : dofs[(iel+1)*2] - dofs[(iel)*2]; // Number of dofs in the next element
    if (iel != 0) {
        prev_totaldof = iel == 1 ? dofs[0] : dofs[(iel-1)*2] - dofs[(iel-2)*2]; // Number of dofs in the previous element
        index_old = iel == 1 ? prev_totaldof + 1 : dofs[(iel-2)*2+1] + 1; // right vertex of the previous element, 0 indexing
        // I = 0, J = 0
        index_global = iel == 1 ? 1 : dofs[(iel-2)*2] - (iel-2); // Right vertex of the previous element, 0 indexing
        #pragma omp atomic update
        a[index_old] += stiff[id_thread][0][0]; 
        // Move the pointer to the end of this column
        index_old += prev_totaldof-1;
        // J == 0 (fill the old column)
        for (int i = 1; i < totaldof; i++) {
            asub[index_old] = index_global + prev_totaldof-1 + (i-1);
            a[index_old] = stiff[id_thread][i][0];
            index_old++;
        }
        // I == 0
        index = dofs[(iel-1)*2+1];
        index_xa = dofs[(iel-1)*2] - (iel-1); // Right vertex of this element, column number, 0 indexing
        for (int j = 1; j < totaldof; j++) {
            entries = j == 1 && !last ? totaldof + next_totaldof - 1 : totaldof;
            xa[index_xa+j] = index + entries;

            asub[index] = index_global;
            a[index] = stiff[id_thread][0][j];

            index+=entries;
        }

        // ELSE
        index = dofs[(iel-1)*2+1] + 1; // Right vertex of this element, 0 indexing
        index_global = dofs[(iel-1)*2] - (iel-1); // Right vertex of this element, 0 indexing
        for(int j = 1; j < totaldof; j++) {
            for(int i = 1; i < totaldof; i++) {
                asub[index] = index_global + (i-1);
                if (i == 1 && j == 1) {
                    #pragma omp atomic update
                    a[index] += stiff[id_thread][i][j];
                } else {
                    a[index] = stiff[id_thread][i][j];
                }
                index++;
            }
            if (j==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second column
            // Skip first entry of every column, because it is already filled (I == 0)
            index++;
        }
    } else {
        index = 0;
        xa[0] = 0;
        index_global = 0; // Right vertex of this element, 0 indexing
        index_xa = 1;
        for(int j = 0; j < totaldof; j++) {
            entries = j == 1 ? totaldof + next_totaldof - 1 : totaldof;
            xa[index_xa] = xa[index_xa-1] + entries;
            for(int i = 0; i < totaldof; i++) {
                asub[index] = index_global + i;
                if (i == 1 && j == 1) {
                    #pragma omp atomic update
                    a[index] += stiff[id_thread][i][j];
                } else {
                    a[index] = stiff[id_thread][i][j];
                }
                index++;
            }
            // !last in case we have just one element
            if (j==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second column
            index_xa++;
        }
    }
}
#endif

void mount_global_stiffness_matrix_CSR(int iel, char last, int totaldof, int id_thread) {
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

void solver_extra_mem_hillis_1setup_first_1_preparation(element_refined* ELEMENTS) {
    int iprint = 0;
    int id_thread = omp_get_thread_num();

    #ifdef DEBUG
    #pragma omp single nowait
    {
        if(iprint >= 1) {
            printf("solver: Get the middle nodes of the elements\n");
        }

        if (iprint >= 3) {
            printf("solver: NPVERS = %d\n", NPVERS);
            printf("solver: NPNODS = %d\n", NPNODS);
            printf("solver: NRVERS = %d\n", NRVERS);
            printf("solver: NRNODS = %d\n", NRNODS);
        }
    }
    #endif

    // Preprocessing to create the structures
    // Loop through finite elements
    #pragma omp for schedule(dynamic) //reduction(+: nrdof1)
    for(int iel = 0; iel < NR_ELEM; iel++) {
        int ndof=0;
        //int ndof_m;
        logic_extra_mem_first_1(Tree[id_thread], &(ELEMENTS[iel]));

        // Only the first element writes the left vertex node
        //if (iel == 0) {
            //nod = ELEMENTS[0].vert[0];
            //nrdof1 += NREQNS;
        //}
        ndof += NREQNS;
        // Right vertex node
        //nod = ELEMENTS[iel].vert[1];
        ndof += NREQNS;
        //nrdof1 += NREQNS;
        // Middle node
        //nod = ELEMENTS[iel].middle_node;
        ndof += (ELEMENTS[iel].order-1)*NREQNS;
        /*ndof_m = (ELEMENTS[iel].order-1)*NREQNS;

        // No need to sync, only one thread will access this node
        if (ndof_m != 0) {
            ndof += ndof_m;
            //nrdof1 += ndof_m;
        }*/

        // Store pointer to map from element local dof to global dof
        // Prepare dofs
        dofs[iel*2] = ndof;
        if (iel == 0) {
            dofs[1] = ndof*ndof + ELEMENTS[1].order; // p+1-1 = .order because one less dof in the side 
        } else if (iel == NR_ELEM-1) {
            dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1); // Last element, so just add the number of dofs
        } else {
            dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1) + ELEMENTS[iel+1].order; // Add the number of dofs to the previous element
        }
    }

    hillis_steele_on_dofs(dofs, dofs_tmp, NR_ELEM);

    // Test if the allocation was successful
    if (rhs == NULL || stiff == NULL || zxload == NULL) {
        printf("solver: FAILED SECOND ALLOCATION! [ALOC_ZONE]\n");
        exit(EXIT_FAILURE);
    }

    #pragma omp for schedule(dynamic)
    for(int iel = 0; iel < NR_ELEM; iel++) {
        int na, ndof;
        int ndoft = 0;
        char last;
        int dof_start = iel == 0 ? 2 : dofs[(iel-1)*2] - (iel-1) + 1; 
        int totaldof = 0;

        int mdle = ELEMENTS[iel].middle_node;
        int mdle_order = ELEMENTS[iel].order-1;

        // will only be 2 vertex nodes in 1D
        totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

        // Will only be 1 middle node in 1D
        totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs
        
        // Get modified element stiffness matrix and load vector
        int nod1[2] = {ELEMENTS[iel].vert[0], ELEMENTS[iel].vert[1]};
        // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
        elem_extra_mem(mdle, totaldof, stiff[id_thread], zxload[id_thread], nod1, 0);

        // Accumulate the element stiffness matrix into the global stiffness matrix
        //mount_global_stiffness_matrix(iel, totaldof, id_thread);
        mount_global_stiffness_matrix_CSR(iel, (iel == NR_ELEM - 1), totaldof, id_thread);

        // Pointer to map from element local dof to global dof
        // Left vertex node
        //nod = ELEMENTS[iel].vert[0]-1; // -1 To match indexing
        ndof = NREQNS;
        if (iel == 0) {
            na = 0;
        } else if (iel == 1) {
            na = 1;
        } else {
            na = dofs[(iel-2)*2] - (iel-2); // iel-2, right vertex of the previous element +1-1
        }
        for(int k = 1; k <= ndof; k++) {
            #pragma omp atomic update
            rhs[na + k - 1] += zxload[id_thread][ndoft];

            ndoft += 1;
        }
        // Right vertex node
        //nod = ELEMENTS[iel].vert[1]-1; // -1 To match indexing
        ndof = NREQNS;
        na = dof_start-1;
        for(int k = 1; k <= ndof; k++) {
            #pragma omp atomic update
            rhs[na + k - 1] += zxload[id_thread][ndoft];

            ndoft += 1;
        }

        // Middle node
        //nod = mdle-1; // -1 To match indexing
        ndof = mdle_order*NREQNS;
        na = dof_start;
        for (int k = 1; k <= ndof; k++) {
            //#pragma omp atomic update
            rhs[na + k - 1] += zxload[id_thread][ndoft];

            ndoft += 1;
        }
    }
}

void solver_extra_mem_hillis_1setup_first_preparation(element_refined* ELEMENTS) {
    int iprint = 0;
    int id_thread = omp_get_thread_num();

    #ifdef DEBUG
    #pragma omp single nowait
    {
        if(iprint >= 1) {
            printf("solver: Get the middle nodes of the elements\n");
        }

        if (iprint >= 3) {
            printf("solver: NPVERS = %d\n", NPVERS);
            printf("solver: NPNODS = %d\n", NPNODS);
            printf("solver: NRVERS = %d\n", NRVERS);
            printf("solver: NRNODS = %d\n", NRNODS);
        }
    }
    #endif

    // Preprocessing to create the structures
    // Loop through finite elements
    #pragma omp for schedule(dynamic) //reduction(+: nrdof1) 
    for(int iel = 0; iel < NR_ELEM; iel++) {
        int ndof=0;
        //int ndof_m;
        // logic_extra_mem_first(&(elems[iel]), &(ELEMENTS[iel]));
        
        // Only the first element writes the left vertex node
        //if (iel == 0) {
            //nod = ELEMENTS[0].vert[0];
            //nrdof1 += NREQNS;
        //}
        ndof += NREQNS;
        // Right vertex node
        //nod = ELEMENTS[iel].vert[1];
        ndof += NREQNS;
        //nrdof1 += NREQNS;
        // Middle node
        //nod = ELEMENTS[iel].middle_node;
        ndof += (ELEMENTS[iel].order-1)*NREQNS;
        /*ndof_m = (ELEMENTS[iel].order-1)*NREQNS;

        // No need to sync, only one thread will access this node
        if (ndof_m != 0) {
            ndof += ndof_m;
            //nrdof1 += ndof_m;
        }*/

        dofs[iel*2] = ndof;
        if (iel == 0) {
            dofs[1] = ndof*ndof + ELEMENTS[1].order; // p+1-1 = .order because one less dof in the side 
        } else if (iel == NR_ELEM-1) {
            dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1); // Last element, so just add the number of dofs
        } else {
            dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1) + ELEMENTS[iel+1].order; // Add the number of dofs to the previous element
        }
    }

    hillis_steele_on_dofs(dofs, dofs_tmp, NR_ELEM);

    // Test if the allocation was successful
    if (rhs == NULL || stiff == NULL || zxload == NULL) {
        printf("solver: FAILED SECOND ALLOCATION! [ALOC_ZONE]\n");
        exit(EXIT_FAILURE);
    }

    #pragma omp for schedule(dynamic)
    for(int iel = 0; iel < NR_ELEM; iel++) {
        int na, ndof;
        int ndoft = 0;
        char last;
        int dof_start = iel == 0 ? 2 : dofs[(iel-1)*2] - (iel-1) + 1; 
        int totaldof = 0;

        int mdle = ELEMENTS[iel].middle_node;
        int mdle_order = ELEMENTS[iel].order-1;

        // will only be 2 vertex nodes in 1D
        totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

        // Will only be 1 middle node in 1D
        totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs

        // Get modified element stiffness matrix and load vector
        int nod1[2] = {ELEMENTS[iel].vert[0], ELEMENTS[iel].vert[1]};
        // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
        elem_extra_mem(mdle, totaldof, stiff[id_thread], zxload[id_thread], nod1, 0);

        // Accumulate the element stiffness matrix into the global stiffness matrix
        //mount_global_stiffness_matrix(iel, totaldof, id_thread);
        mount_global_stiffness_matrix_CSR(iel, (iel == NR_ELEM - 1), totaldof, id_thread);

        // Pointer to map from element local dof to global dof
        // Left vertex node
        //nod = ELEMENTS[iel].vert[0]-1; // -1 To match indexing
        ndof = NREQNS;
        if (iel == 0) {
            na = 0;
        } else if (iel == 1) {
            na = 1;
        } else {
            na = dofs[(iel-2)*2] - (iel-2); // iel-2, right vertex of the previous element +1-1
        }
        for(int k = 1; k <= ndof; k++) {
            #pragma omp atomic update
            rhs[na + k - 1] += zxload[id_thread][ndoft];

            ndoft += 1;
        }
        // Right vertex node
        //nod = ELEMENTS[iel].vert[1]-1; // -1 To match indexing
        ndof = NREQNS;
        na = dof_start-1;
        for(int k = 1; k <= ndof; k++) {
            #pragma omp atomic update
            rhs[na + k - 1] += zxload[id_thread][ndoft];

            ndoft += 1;
        }

        // Middle node
        //nod = mdle-1; // -1 To match indexing
        ndof = mdle_order*NREQNS;
        na = dof_start;
        for (int k = 1; k <= ndof; k++) {
            //#pragma omp atomic update
            rhs[na + k - 1] += zxload[id_thread][ndoft];

            ndoft += 1;
        }
    }
}

void solver_extra_mem_hillis_1setup_first_solve(element_refined* ELEMENTS) {
    void *pt[64] = {0};
    MKL_INT iparm[64] = {0};
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = dofs[(NR_ELEM-1)*2] - (NR_ELEM-1); // Number of rows
    //nrdof1 = 0;
    innit_iparm(iparm); // Initialize iparm with default values

    // Call the Solver
    #ifdef RECORD
        TIME_SOLVER = -omp_get_wtime();
    #else
        TIME_SOLVER -= omp_get_wtime();
    #endif

    // Reordering and symbolic factorization
    phase = 11;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO symbolic factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Numerical factorization
    phase = 22;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO numerical factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Back substitution (no iterative refinement)
    phase = 33;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a, ia, ja, NULL, &nrhs,
            iparm, &msglvl, rhs, x, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO back substitution, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Release memory
    phase = -1;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, NULL, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO memory release, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    TIME_SOLVER += omp_get_wtime();
}

void solver_extra_mem_hillis_1setup_first_store(element_refined* ELEMENTS) {
    // Reset the a array
    #pragma omp for simd schedule(static) nowait
    for (int i = 0; i < dofs[(NR_ELEM-1)*2+1]; i++) {
        a[i] = 0.0;
    }

    // Loop through finite elements
    #pragma omp for schedule(dynamic)
    for (int iel = 0; iel < NR_ELEM; iel++) {
        int nod, na, ndof;
        int dof_start = iel == 0 ? 2 : dofs[(iel-1)*2] - (iel-1) + 1;

        if(iel == 0) {
            // Left vertex node
            nod = ELEMENTS[0].vert[0]-1; // -1 To match the indexing
            na = 0;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[ivar] = x[na];
                rhs[na] = 0.0; // zero out the rhs
                na += 1;
            }
        }
        // Right vertex node
        nod = ELEMENTS[iel].vert[1]-1; // -1 To match the indexing
        na = dof_start-1;
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[ivar] = x[na];
            rhs[na] = 0.0; // zero out the rhs
            na += 1;
        }

        // Middle node
        ndof = (ELEMENTS[iel].order-1)*NREQNS;
        if (ndof != 0) {
            nod = ELEMENTS[iel].middle_node-1; // -1 To match the indexing
            na = dof_start;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int k = 0; k < ndof; k++) {
                    NODES[nod].zdofs[ivar][k] = x[na];
                    rhs[na] = 0.0; // zero out the rhs
                    na += 1;
                }
            }
        }
    }
}

void solver_extra_mem_hillis_1setup_second_preparation(element_refined* ELEMENTS) {
    int iprint = 0;
    int id_thread = omp_get_thread_num();

    #ifdef DEBUG
    #pragma omp single nowait
    {
        if(iprint >= 1) {
            printf("solver: Get the middle nodes of the elements\n");
        }

        if (iprint >= 3) {
            printf("solver: NPVERS = %d\n", NPVERS);
            printf("solver: NPNODS = %d\n", NPNODS);
            printf("solver: NRVERS = %d\n", NRVERS);
            printf("solver: NRNODS = %d\n", NRNODS);
        }
    }
    #endif

    // Preprocessing to create the structures
    // Loop through finite elements
    #pragma omp for schedule(dynamic) //reduction(+: nrdof1)
    for(int iel_c = 0; iel_c < NR_ELEM; iel_c++) {

        //logic_extra_mem_second(&(elems[iel_c*2]), &(elems[(iel_c*2)+1]), &(ELEMENTS[iel_c]));
        int mdle_father = ELEMENTS[iel_c].middle_node;
        int mdle_order = ELEMENTS[iel_c].order; //-1+1
        int vertex = NODES[mdle_father-1].sons[2];
        for (int s = 0 ; s<2; s++) {
            int iel = iel_c*2 + s;
            int ndof=0;
            //int ndof_m;

            // Only the first element writes the left vertex node
            //if (iel == 0) {
                //nod = ELEMENTS[0].vert[0];
                //nrdof1 += NREQNS;
            //}
            ndof += NREQNS;
            // Right vertex node
            //nod = s==0 ? vertex : ELEMENTS[iel_c].vert[1];
            ndof += NREQNS;
            //nrdof1 += NREQNS;
    
            // Loop middle nodes
            //nod = NODES[mdle_father-1].sons[s];
            ndof += mdle_order*NREQNS;
            /*ndof_m = mdle_order*NREQNS;
    
            // No need to sync, only one thread will access this node
            if (ndof_m != 0) {
                ndof += ndof_m;
                //nrdof1 += ndof_m;
            }*/
    
            dofs[iel*2] = ndof;
            if (iel == 0) {
                dofs[1] = ndof*ndof + mdle_order+1; // p+2-1 = .order because one less dof in the side 
            } else if (iel == NR_ELEM*2-1) {
                dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1); // Last element, so just add the number of dofs
            } else {
                if (s==0) {
                    dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1) + mdle_order+1; // Add the number of dofs to the of the next element
                } else {
                    dofs[iel*2+1] = (ndof-1)*(ndof-1) + (ndof-1) + ELEMENTS[iel_c+1].order+1; // Add the number of dofs of the next element
                }
            }
        }
    }

    hillis_steele_on_dofs(dofs, dofs_tmp, NR_ELEM*2);

    // Test if the allocation was successful
    if (rhs == NULL || stiff == NULL || zxload == NULL) {
        printf("solver: FAILED SECOND ALLOCATION! [ALOC_ZONE]\n");
        exit(EXIT_FAILURE);
    }

    #pragma omp for schedule(dynamic)
    for(int iel_c = 0; iel_c < NR_ELEM; iel_c++) {
        int mdle_father = ELEMENTS[iel_c].middle_node;
        int mdle_order = ELEMENTS[iel_c].order; //-1+1
        int vertex = NODES[mdle_father-1].sons[2];
        for (int s = 0; s < 2; s++) {
            int iel = iel_c*2 + s;
            int na, ndof;
            int ndoft = 0;
            char last;
            int dof_start = iel == 0 ? 2 : dofs[(iel-1)*2] - (iel-1) + 1; 
            int totaldof = 0;

            int mdle = NODES[mdle_father-1].sons[s];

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
            //mount_global_stiffness_matrix(iel, totaldof, id_thread);
            mount_global_stiffness_matrix_CSR(iel, (iel == NR_ELEM*2 - 1), totaldof, id_thread);

            // Pointer to map from element local dof to global dof
            // Left vertex node
            //nod = nod1[0]-1; // -1 To match indexing
            ndof = NREQNS;
            if (iel == 0) {
                na = 0;
            } else if (iel == 1) {
                na = 1;
            } else {
                na = dofs[(iel-2)*2] - (iel-2); // iel-2, right vertex of the previous element +1-1
            }            
            for(int k = 1; k <= ndof; k++) {
                #pragma omp atomic update
                rhs[na + k - 1] += zxload[id_thread][ndoft];

                ndoft += 1;
            }
            // Right vertex node
            //nod = nod1[1]-1; // -1 To match indexing
            ndof = NREQNS;
            na = dof_start-1;
            for(int k = 1; k <= ndof; k++) {
                #pragma omp atomic update
                rhs[na + k - 1] += zxload[id_thread][ndoft];

                ndoft += 1;
            }

            // Middle node
            //nod = mdle-1; // -1 To match indexing
            ndof = mdle_order*NREQNS;
            na = dof_start;
            for (int k = 1; k <= ndof; k++) {
                //#pragma omp atomic update
                rhs[na + k - 1] += zxload[id_thread][ndoft];

                ndoft += 1;
            }
        }
    }
}

void solver_extra_mem_hillis_1setup_second_solve(element_refined* ELEMENTS) {
    void *pt[64] = {0};
    MKL_INT iparm[64] = {0};
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = dofs[(NR_ELEM*2-1)*2] - (NR_ELEM*2-1); // Number of rows
    //nrdof1 = 0;
    innit_iparm(iparm); // Initialize iparm with default values
    
    // Call the Solver
    TIME_SOLVER -= omp_get_wtime();

    // Reordering and symbolic factorization
    phase = 11;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO symbolic factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Numerical factorization
    phase = 22;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO numerical factorization, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Back substitution (no iterative refinement)
    phase = 33;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, a, ia, ja, NULL, &nrhs,
            iparm, &msglvl, rhs, x, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO back substitution, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    // Release memory
    phase = -1;
    PARDISO(pt, &maxfct, &mnum, &mtype, &phase,
            &n, NULL, ia, ja, NULL, &nrhs,
            iparm, &msglvl, NULL, NULL, &error);
    if (error != 0) {
        printf("solver: Error in PARDISO memory release, error code %d\n", error);
        exit(EXIT_FAILURE);
    }

    TIME_SOLVER += omp_get_wtime();
}

void solver_extra_mem_hillis_1setup_second_store(element_refined* ELEMENTS) {
    // Reset the a array
    #pragma omp for simd schedule(static) nowait
    for (int i = 0; i < dofs[(NR_ELEM*2-1)*2+1]; i++) {
        a[i] = 0.0;
    }

    // Loop through finite elements
    #pragma omp for schedule(dynamic)
    for (int iel_c = 0; iel_c < NR_ELEM; iel_c++) {
        int mdle_father = ELEMENTS[iel_c].middle_node;
        int mdle_order = ELEMENTS[iel_c].order; //-1+1
        for (int s = 0; s < 2; s++) {
            int iel = iel_c*2 + s;
            int nod, na, ndof;
            int dof_start = iel == 0 ? 2 : dofs[(iel-1)*2] - (iel-1) + 1; 

            if(iel == 0) {
                // Left vertex node
                nod = ELEMENTS[0].vert[0]-1; // -1 To match the indexing
                na = 0;
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    NVERS[nod].zdofs[ivar] = x[na];
                    rhs[na] = 0.0; // zero out the rhs
                    na += 1;
                }
            }
            // Right vertex node
            nod = s == 0 ? NODES[mdle_father-1].sons[2]-1 : ELEMENTS[iel_c].vert[1]-1; // -1 To match the indexing
            na = dof_start-1;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[ivar] = x[na];
                rhs[na] = 0.0; // zero out the rhs
                na += 1;
            }
            
            // Middle node
            ndof = mdle_order*NREQNS;
            if (ndof != 0) {
                nod = NODES[mdle_father-1].sons[s]-1; // -1 To match the indexing
                na = dof_start;
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int k = 0; k < ndof; k++) {
                        NODES[nod].zdofs[ivar][k] = x[na];
                        rhs[na] = 0.0; // zero out the rhs
                        na += 1;
                    }
                }
            }
        }
    }
}