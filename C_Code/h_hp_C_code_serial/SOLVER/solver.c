#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
#include "mkl.h"

#include "../commons/cinout.h"

#include "../datstrs/nelcon.h"

#include "../module/data_structure1D.h"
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
double** stiff;
// 1 MDOFI vector for each thread
double* zxload;

// 1 elem_node for each element, node number and conectivities for elem
//elem_node* elems;

int *nod1_alloc;
//double *zrhs1;

// MKL structures
double *rhs;
double *x;
MKL_INT *ia;
MKL_INT *ja;
double *a;

void solver_init_extra_mem_1setup() {
    // First time initialization of structures
    // Allocate memory for stiff for each thread
    if (stiff == NULL) {
        stiff = (double **)malloc(MDOFI * sizeof(double*)); // (NREQNS * MDOFI) * (NREQNS * MDOFI) instead i use MAXDOF * MAXDOF, smaller upper bound
        if (stiff == NULL) {
            printf("Error allocating memory for stiff\n");
            exit(1);
        }
        for (int i = 0; i < MDOFI; i++) {
            stiff[i] = (double *)malloc(MDOFI * sizeof(double));
            if (stiff[i] == NULL) {
                printf("Error allocating memory for stiff\n");
                exit(1);
            }
            for (int j = 0; j < MDOFI; j++) {
                stiff[i][j] = 0.0;
            }
        }
    }
    // Allocate memory for zxload for each thread
    if (zxload == NULL) {
        zxload = (double *)malloc(MDOFI * sizeof(double)); // (NREQNS * MDOFI) instead of MAXDOF, smaller upper bound
        if (zxload == NULL) {
            printf("Error allocating memory for zxload\n");
            exit(1);
        }
        for (int i = 0; i < MDOFI; i++) {
            zxload[i] = 0.0;
        }
    }
    // Allocate memory for elems
    /*if (elems == NULL) {
        elems = (elem_node *)malloc(MAXNODS * sizeof(elem_node));
    }*/
    // Allocate memory for nod1_alloc
    if (nod1_alloc == NULL) {
        nod1_alloc = (int *)malloc((MAXNODS + MAXVERS) * sizeof(int));
    }
    if (nod1_alloc == NULL) {
        printf("Error allocating memory for nod1_alloc\n");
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
int mount_global_stiffness_matrix(int iel, int totaldof, int index, int index_global, int prev_totaldof, int prev_index_global) {
    if (iel != 0) {
        // I = 0, J = 0
        id.irn[index] = prev_index_global;
        id.jcn[index] = prev_index_global;
        id.a[index] = stiff[0][0]; 
        index += 1;
        // I == 0
        for (int j = 1; j < totaldof; j++) {
            id.irn[index] = prev_index_global; // +1 to match indexing
            id.jcn[index] = prev_index_global + prev_totaldof-1 + (j-1);
            id.a[index] = stiff[0][j];
            index++;
        }
        // J == 0
        for (int i = 1; i < totaldof; i++) {
            id.jcn[index] = prev_index_global; // +1 to match indexing
            id.irn[index] = prev_index_global + prev_totaldof-1 + (i-1);
            id.a[index] = stiff[i][0];
            index++;
        }
        // ELSE
        for(int i = 1; i < totaldof; i++) {
            for(int j = 1; j < totaldof; j++) {
                id.irn[index] = index_global + (i-1);
                id.jcn[index] = index_global + (j-1);
                id.a[index] = stiff[i][j];
                index++;
            }
        }
    } else {
        index_global = 1; // Right vertex of this element, +1 because fortran indexing
        for(int i = 0; i < totaldof; i++) {
            for(int j = 0; j < totaldof; j++) {
                id.irn[index] = index_global + i;
                id.jcn[index] = index_global + j;
                id.a[index] = stiff[i][j];
                index++;
            }
        }
    }
    return index;
}


int mount_global_stiffness_matrix_CSC(int iel, char last, int totaldof, int index, int index_global, int prev_totaldof, int prev_index_global, int next_totaldof) {
    int index_xa, entries;
    int copy_index;
    if (iel != 0) {
        // I = 0, J = 0
        copy_index = index - prev_totaldof * (prev_totaldof - 1) - (totaldof-1) + 1; // // 0 indexing, second dof second column of prev element 
        a[copy_index] += stiff[0][0]; // aqui seria +=
        copy_index += prev_totaldof - 1; // Move to the next entry
        // J == 0 (fill the old column)
        for (int i = 1; i < totaldof; i++) {
            asub[copy_index] = prev_index_global + prev_totaldof-1 + (i-1);
            a[copy_index] = stiff[i][0];
            copy_index++;
        }
        // I == 0
        copy_index = index; 
        int copy_index_global = index_global+1;
        for (int j = 1; j < totaldof; j++) {
            entries = j == 1 && !last ? totaldof + next_totaldof - 1 : totaldof;
            xa[copy_index_global] = xa[copy_index_global-1] + entries; // Set next column pointer
            asub[copy_index] = prev_index_global; // +1 to match indexing
            a[copy_index] = stiff[0][j];
            copy_index+= entries;
            copy_index_global++;
        }
        // ELSE
        index++;
        for(int j = 1; j < totaldof; j++) {
            for(int i = 1; i < totaldof; i++) {
                asub[index] = index_global + (i-1);
                a[index] = stiff[i][j];
                index++;
            }
            if (j==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second column
            // Skip first entry of every column, because it is already filled (I == 0)
            if (j != totaldof - 1) index++;
        }
    } else {
        index_global = 0; // Right vertex of this element, 0 indexing
        xa[0] = 0;
        index_xa = 1;
        for(int j = 0; j < totaldof; j++) {
            entries = j == 1 && !last ? totaldof + next_totaldof - 1 : totaldof;
            xa[index_xa] = xa[index_xa-1] + entries;
            for(int i = 0; i < totaldof; i++) {
                asub[index] = index_global + i;
                a[index] = stiff[i][j];
                index++;
            }
            if (j==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second column
            index_xa++;
        }
    }
    return index;
}
#endif

int mount_global_stiffness_matrix_CSR(int iel, char last, int totaldof, int index, int index_global, int prev_totaldof, int prev_index_global, int next_totaldof) {
    int index_xa, entries;
    int copy_index;
    if (iel != 0) {
        // I = 0, J = 0
        copy_index = index - prev_totaldof * (prev_totaldof - 1) - (totaldof-1) + 1; // // 0 indexing, second dof second row of prev element 
        a[copy_index] += stiff[0][0]; // aqui seria +=
        copy_index += prev_totaldof - 1; // Move to the next entry
        // I == 0 (fill the old row)
        for (int j = 1; j < totaldof; j++) {
            ja[copy_index] = prev_index_global + prev_totaldof-1 + (j-1);
            a[copy_index] = stiff[0][j];
            copy_index++;
        }
        // J == 0
        copy_index = index; 
        int copy_index_global = index_global+1;
        for (int i = 1; i < totaldof; i++) {
            entries = i == 1 && !last ? totaldof + next_totaldof - 1 : totaldof;
            ia[copy_index_global] = ia[copy_index_global-1] + entries; // Set next row pointer
            ja[copy_index] = prev_index_global;
            a[copy_index] = stiff[i][0];
            copy_index+= entries;
            copy_index_global++;
        }
        // ELSE
        index++;
        for(int i = 1; i < totaldof; i++) {
            for(int j = 1; j < totaldof; j++) {
                ja[index] = index_global + (j-1);
                a[index] = stiff[i][j];
                index++;
            }
            if (i==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second row
            // Skip first entry of every row, because it is already filled (J == 0)
            if (i != totaldof - 1) index++;
        }
    } else {
        index_global = 0; // Right vertex of this element, 0 indexing
        ia[0] = 0;
        index_xa = 1;
        for(int i = 0; i < totaldof; i++) {
            entries = i == 1 && !last ? totaldof + next_totaldof - 1 : totaldof;
            ia[index_xa] = ia[index_xa-1] + entries;
            for(int j = 0; j < totaldof; j++) {
                ja[index] = index_global + j;
                a[index] = stiff[i][j];
                index++;
            }
            if (i==1 && !last) index += next_totaldof - 1; // Skip the extra entries in the second row
            index_xa++;
        }
    }
    return index;
}

void solver_extra_mem_1setup_first_1(element_refined *ELEMENTS) {
    int iprint = 0;

    #ifdef DEBUG
    if(iprint >= 1) {
        printf("solver: Get the middle nodes of the elements\n");
    }

    if (iprint >= 3) {
        printf("solver: NPVERS = %d\n", NPVERS);
        printf("solver: NPNODS = %d\n", NPNODS);
        printf("solver: NRVERS = %d\n", NRVERS);
        printf("solver: NRNODS = %d\n", NRNODS);
    }
    #endif

    // Initialize the Solver

    // Preprocessing to create the structures
    /* Number of global nodes/degrees of freedom */
    int nrnod1 = 0, nrdof1 = 0;

    /* Length of ELTVAR, A_ELT */
    int leltvar = 0;
    int laelt = 0;
    int naelt = 0;

    /* Additional integer variable */
    int nrdof1_tot = 0;

    // Preprocessing to create the structures
    // Loop through finite elements
    for(int iel = 0; iel < NR_ELEM; iel++) {
        int ndof=0;
        int nod, ndof_m;

        // Store pointer to map from element local dof to global dof
        logic_extra_mem_first_1(Tree, &(ELEMENTS[iel]));

        // Count global nodes and dof
        // Left vertex node
        if (iel == 0) {
            nod = ELEMENTS[0].vert[0];
            nrnod1 += 1;
            nrdof1 += NREQNS;
            NVERS[nod-1].geom_interf = 0;
        }
        ndof += NREQNS;

        // Right vertex node
        nod = ELEMENTS[iel].vert[1];
        ndof += NREQNS;
        nrnod1 += 1;
        nrdof1 += NREQNS;
        NVERS[nod-1].geom_interf = 0;

        // Middle node
        nod = ELEMENTS[iel].middle_node;
        ndof_m = (ELEMENTS[iel].order-1)*NREQNS;
        if (ndof_m != 0) {
            ndof += ndof_m;
            nrnod1 += 1;
            nrdof1 += ndof_m;
            NODES[nod-1].geom_interf = 0; // 1 mdle per element, no sync needed
        }
        
        // Store pointer to map from element local dof to global dof
        // Prepare leltvar, laelt
        leltvar += ndof;
        laelt += ndof*ndof;
    }

    // Save number of DOF
    nrdof1_tot = nrdof1;

    #ifdef DEBUG
    if (iprint >= 1){
        printf("solver: nrnod1/nrdof1 = %d/%d\n", nrnod1, nrdof1);
        printf("             leltvar       = %d\n", leltvar);
        printf("             laelt         = %d\n", laelt);
    }
    #endif

    // Test if the allocation was successful
    if (rhs == NULL || nod1_alloc == NULL || stiff == NULL || zxload == NULL) {
        printf("solver: FAILED SECOND ALLOCATION! [ALOC_ZONE]\n");
        exit(EXIT_FAILURE);
    }

    // INPUT FOR FINITE ELEMENT SOLVE 
    nrdof1 = 0;
    nrnod1 = 0;
    naelt = 0;
    int prev_na = 0; // Previous na value
    int prev_totaldof = 0; // Previous total dof value

    for(int iel = 0; iel < NR_ELEM; iel++) {
        int nod, na, ndof;
        int ndoft = 0;
        int totaldof = 0;
        int next;
        char last;
        int mdle = ELEMENTS[iel].middle_node;
        int mdle_order = ELEMENTS[iel].order-1; // Order of the middle node

        // will only be 2 vertex nodes in 1D
        totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

        // Will only be 1 middle node in 1D
        totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs

        // Get modified element stiffness matrix and load vector
        int nod1[2] = {ELEMENTS[iel].vert[0], ELEMENTS[iel].vert[1]};
        // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
        elem_extra_mem(mdle, totaldof, stiff, zxload, nod1, 0);

        // Pointer to map from element local dof to global dof
        // Left vertex node
        nod = ELEMENTS[iel].vert[0]-1; // -1 To match indexing
        ndof = NREQNS;
        // If first visit to node
        if (NVERS[nod].geom_interf == 0) {
            nrnod1 += 1;
            NVERS[nod].geom_interf = nrnod1;

            nod1_alloc[nrnod1-1] = nrdof1;
            nrdof1 += ndof;

            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] = zxload[ndoft];
                ndoft += 1;
            }
        }
        // If not first visit to node
        else {
            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] += zxload[ndoft];
                ndoft += 1;
            }
        }

        // Right vertex node
        nod = ELEMENTS[iel].vert[1]-1; // -1 To match indexing
        ndof = NREQNS;
        // If first visit to node
        if (NVERS[nod].geom_interf == 0) {
            nrnod1 += 1;
            NVERS[nod].geom_interf = nrnod1;

            nod1_alloc[nrnod1-1] = nrdof1;
            nrdof1 += ndof;

            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] = zxload[ndoft];
                ndoft += 1;
            }
        }
        // If not first visit to node
        else {
            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] += zxload[ndoft];
                ndoft += 1;
            }
        }

        // Middle node
        nod = mdle-1; // -1 To match indexing
        ndof = mdle_order*NREQNS;
        if (ndof != 0) {
            // If first visit to node
            if (NODES[nod].geom_interf == 0) {
                nrnod1 += 1;
                NODES[nod].geom_interf = nrnod1;
                #ifdef DEBUG
                if (iprint >= 3) {
                    printf("solver: nrnod1, nrdof1 = %d %d\n", nrnod1, nrdof1);
                }
                #endif
                nod1_alloc[nrnod1-1] = nrdof1;
                nrdof1 += ndof;

                na = nod1_alloc[NODES[nod].geom_interf-1];
                for (int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] = zxload[ndoft];
                    ndoft += 1;
                }
            }
            // If not first visit to node
            else {
                na = nod1_alloc[NODES[nod].geom_interf-1];
                for (int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] += zxload[ndoft];

                    ndoft += 1;
                }
            }
        }

        // Accumulate the element stiffness matrix into the global stiffness matrix
        nod = ELEMENTS[iel].vert[1]-1;
        na = nod1_alloc[NVERS[nod].geom_interf-1]; // index 0
        //naelt = mount_global_stiffness_matrix(iel, totaldof, naelt_dup, na, prev_totaldof, prev_na);
        last = (iel == NR_ELEM - 1);
        if (!last) {
            next = ELEMENTS[iel+1].order+1;
        }
        naelt = mount_global_stiffness_matrix_CSR(iel, last, totaldof, naelt, na, prev_totaldof, prev_na, next);
        // Store totaldof for the next element
        prev_totaldof = totaldof;
        // Store right vertex node na for the next element
        prev_na = na; // index 1
    }

    void *pt[64] = {0};
    MKL_INT iparm[64] = {0};
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = nrdof1_tot; // Number of rows
    innit_iparm(iparm); // Initialize iparm with default values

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

    // Loop through finite elements
    for (int iel = 0; iel < NR_ELEM; iel++) {
        int nod, na, ndof;
    
        // Loop through vertex nodes
        // Left vertex node
        if (iel == 0) {
            nod = ELEMENTS[0].vert[0]-1;
            na = nod1_alloc[NVERS[nod].geom_interf-1];

            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[ivar] = x[na];
                rhs[na] = 0.0; // Reset rhs to 0.0
                na += 1;
            }
            NVERS[nod].geom_interf = 0;
        }
        // Right vertex node
        nod = ELEMENTS[iel].vert[1]-1;
        na = nod1_alloc[NVERS[nod].geom_interf-1];

        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[ivar] = x[na];
            rhs[na] = 0.0; // Reset rhs to 0.0
            na += 1;
        }
        NVERS[nod].geom_interf = 0;

        // Middle node
        nod = ELEMENTS[iel].middle_node-1;
        ndof = (ELEMENTS[iel].order-1)*NREQNS;

        if (ndof != 0) {
            na = nod1_alloc[NODES[nod].geom_interf-1];        
  
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int k = 0; k < ndof; k++) {
                    NODES[nod].zdofs[ivar][k] = x[na];
                    rhs[na] = 0.0; // Reset rhs to 0.0
                    na += 1;
                }
            }
            NODES[nod].geom_interf = 0;
        }
    }
}

void solver_extra_mem_1setup_first(element_refined *ELEMENTS) {
    int iprint = 0;

    #ifdef DEBUG
    if(iprint >= 1) {
        printf("solver: Get the middle nodes of the elements\n");
    }

    if (iprint >= 3) {
        printf("solver: NPVERS = %d\n", NPVERS);
        printf("solver: NPNODS = %d\n", NPNODS);
        printf("solver: NRVERS = %d\n", NRVERS);
        printf("solver: NRNODS = %d\n", NRNODS);
    }
    #endif

    // Initialize the Solver

    // Preprocessing to create the structures
    /* Number of global nodes/degrees of freedom */
    int nrnod1 = 0, nrdof1 = 0;

    /* Length of ELTVAR, A_ELT */
    int leltvar = 0;
    int laelt = 0;
    int naelt = 0;

    /* Additional integer variable */
    int nrdof1_tot = 0;

    // Preprocessing to create the structures
    // Loop through finite elements
    for(int iel = 0; iel < NR_ELEM; iel++) {
        int nod, ndof_m, ndof=0;

        //logic_extra_mem_first(&(elems[iel]), &(ELEMENTS[iel]));

        // Count global nodes and dof
        // Left vertex node
        if (iel == 0) {
            nod = ELEMENTS[0].vert[0];
            nrnod1 += 1;
            nrdof1 += NREQNS;
            NVERS[nod-1].geom_interf = 0;
        }
        ndof += NREQNS;

        // Right vertex node
        nod = ELEMENTS[iel].vert[1];
        ndof += NREQNS;
        nrnod1 += 1;
        nrdof1 += NREQNS;
        NVERS[nod-1].geom_interf = 0;

        // Middle node
        nod = ELEMENTS[iel].middle_node;
        ndof_m = (ELEMENTS[iel].order-1)*NREQNS;

        if (ndof_m != 0) {
            ndof += ndof_m;
            nrnod1 += 1;
            nrdof1 += ndof_m;
            NODES[nod-1].geom_interf = 0; // 1 mdle per element, no sync needed
        }

        // Store pointer to map from element local dof to global dof
        // Prepare leltvar, laelt
        leltvar += ndof;
        laelt += ndof*ndof;
    }

    // Save number of DOF
    nrdof1_tot = nrdof1;

    #ifdef DEBUG    
    if (iprint >= 1){
        printf("solver: nrnod1/nrdof1 = %d/%d\n", nrnod1, nrdof1);
        printf("             leltvar       = %d\n", leltvar);
        printf("             laelt         = %d\n", laelt);
    }
    #endif

    // Test if the allocation was successful
    if (rhs == NULL || nod1_alloc == NULL || stiff == NULL || zxload == NULL) {
        printf("solver: FAILED SECOND ALLOCATION! [ALOC_ZONE]\n");
        exit(EXIT_FAILURE);
    }

    // INPUT FOR FINITE ELEMENT SOLVE 
    nrdof1 = 0;
    nrnod1 = 0;
    naelt = 0;
    int prev_na = 0; // Previous na value
    int prev_totaldof = 0; // Previous total dof value

    for(int iel = 0; iel < NR_ELEM; iel++) {
        int nod, na, ndof;
        int ndoft = 0;
        int next;
        char last;
        int totaldof = 0;

        int mdle = ELEMENTS[iel].middle_node;
        int mdle_order = ELEMENTS[iel].order-1; // Order of the middle node

        // will only be 2 vertex nodes in 1D
        totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

        // Will only be 1 middle node in 1D
        totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs

        // Get modified element stiffness matrix and load vector
        int nod1[2] = {ELEMENTS[iel].vert[0], ELEMENTS[iel].vert[1]};
        // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
        elem_extra_mem(mdle, totaldof, stiff, zxload, nod1, 0);

        // Pointer to map from element local dof to global dof
        // Left vertex node
        nod = ELEMENTS[iel].vert[0]-1; // -1 To match indexing
        ndof = NREQNS;
        // If first visit to node
        if (NVERS[nod].geom_interf == 0) {
            nrnod1 += 1;
            NVERS[nod].geom_interf = nrnod1;

            nod1_alloc[nrnod1-1] = nrdof1;
            nrdof1 += ndof;

            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] = zxload[ndoft];
                ndoft += 1;
            }
        }
        // If not first visit to node
        else {
            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] += zxload[ndoft];
                ndoft += 1;
            }
        }

        // Right vertex node
        nod = ELEMENTS[iel].vert[1]-1; // -1 To match indexing
        ndof = NREQNS;
        // If first visit to node
        if (NVERS[nod].geom_interf == 0) {
            nrnod1 += 1;
            NVERS[nod].geom_interf = nrnod1;

            nod1_alloc[nrnod1-1] = nrdof1;
            nrdof1 += ndof;

            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] = zxload[ndoft];
                ndoft += 1;
            }
        }
        // If not first visit to node
        else {
            na = nod1_alloc[NVERS[nod].geom_interf-1];
            for(int k = 1; k <= ndof; k++) {
                rhs[na + k - 1] += zxload[ndoft];
                ndoft += 1;
            }
        }

        // Middle node
        nod = mdle-1; // -1 To match indexing
        ndof = mdle_order*NREQNS;
        if (ndof != 0) {
            // If first visit to node
            if (NODES[nod].geom_interf == 0) {
                nrnod1 += 1;
                NODES[nod].geom_interf = nrnod1;
                #ifdef DEBUG
                if (iprint >= 3) {
                    printf("solver: nrnod1, nrdof1 = %d %d\n", nrnod1, nrdof1);
                }
                #endif
                nod1_alloc[nrnod1-1] = nrdof1;
                nrdof1 += ndof;

                na = nod1_alloc[NODES[nod].geom_interf-1];
                for (int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] = zxload[ndoft];
                    ndoft += 1;
                }
            }
            // If not first visit to node
            else {
                na = nod1_alloc[NODES[nod].geom_interf-1];
                for (int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] += zxload[ndoft];

                    ndoft += 1;
                }
            }
        }

        // Accumulate the element stiffness matrix into the global stiffness matrix
        nod = ELEMENTS[iel].vert[1]-1;
        na = nod1_alloc[NVERS[nod].geom_interf-1]; // index 0
        //naelt = mount_global_stiffness_matrix(iel, totaldof, naelt_dup, na, prev_totaldof, prev_na);
        last = (iel == NR_ELEM - 1);
        if (!last) {
            next = ELEMENTS[iel+1].order+1;
        }
        naelt = mount_global_stiffness_matrix_CSR(iel, last, totaldof, naelt, na, prev_totaldof, prev_na, next);
        
        // Store totaldof for the next element
        prev_totaldof = totaldof;
        // Store right vertex node na for the next element
        prev_na = na; // index 1
    }

    
    void *pt[64] = {0};
    MKL_INT iparm[64] = {0};
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = nrdof1_tot; // Number of rows
    innit_iparm(iparm); // Initialize iparm with default values
    #ifdef DEBUG
    if (iprint >= 2) {
        printf("solver: START SOLVER\n");
    }
    #endif
   // exit(0);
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

    // Loop through finite elements
    for (int iel = 0; iel < NR_ELEM; iel++) {
        int nod, na, ndof;

        // Loop through vertex nodes
        // Left vertex node
        if (iel == 0) {
            nod = ELEMENTS[0].vert[0]-1;
            na = nod1_alloc[NVERS[nod].geom_interf-1];

            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[ivar] = x[na];
                rhs[na] = 0.0; // Reset rhs to 0.0
                na += 1;
            }
            NVERS[nod].geom_interf = 0;
        }
        // Right vertex node
        nod = ELEMENTS[iel].vert[1]-1;
        na = nod1_alloc[NVERS[nod].geom_interf-1];

        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[ivar] = x[na];
            rhs[na] = 0.0; // Reset rhs to 0.0
            na += 1;
        }
        NVERS[nod].geom_interf = 0;

        // Middle node
        nod = ELEMENTS[iel].middle_node-1;
        ndof = (ELEMENTS[iel].order-1)*NREQNS;

        if (ndof != 0) {
            na = nod1_alloc[NODES[nod].geom_interf-1];

            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int k = 0; k < ndof; k++) {
                    NODES[nod].zdofs[ivar][k] = x[na];
                    rhs[na] = 0.0; // Reset rhs to 0.0
                    na += 1;
                }
            }
            NODES[nod].geom_interf = 0;
        }
    }
}

void solver_extra_mem_1setup_second(element_refined *ELEMENTS) {
    int iprint = 0;

    #ifdef DEBUG
    if(iprint >= 1) {
        printf("solver: Get the middle nodes of the elements\n");
    }

    if (iprint >= 3) {
        printf("solver: NPVERS = %d\n", NPVERS);
        printf("solver: NPNODS = %d\n", NPNODS);
        printf("solver: NRVERS = %d\n", NRVERS);
        printf("solver: NRNODS = %d\n", NRNODS);
    }
    #endif

    // Initialize the Solver

    // Preprocessing to create the structures
    /* Number of global nodes/degrees of freedom */
    int nrnod1 = 0, nrdof1 = 0;

    /* Length of ELTVAR, A_ELT */
    int leltvar = 0;
    int laelt = 0;
    int naelt = 0;

    /* Additional integer variable */
    int nrdof1_tot = 0;

    // Preprocessing to create the structures
    // Loop through finite elements
    for(int iel_c = 0; iel_c < NR_ELEM; iel_c++) {
        //logic_extra_mem_second(&(elems[iel_c*2]), &(elems[(iel_c*2)+1]), &(ELEMENTS[iel_c]));
        int mdle_father = ELEMENTS[iel_c].middle_node;
        int mdle_order = ELEMENTS[iel_c].order; // -1+1 mdle of sons
        int vertex = NODES[mdle_father-1].sons[2];

        for (int s = 0; s < 2; s++) {
            int iel = iel_c*2 + s; // Current element index
            int nod, ndof_m, ndof=0;

            // Count global nodes and dof
            // Left vertex node
            if (iel == 0) {
                nod = ELEMENTS[0].vert[0];
                nrnod1 += 1;
                nrdof1 += NREQNS;
                NVERS[nod-1].geom_interf = 0;
            }
            ndof += NREQNS;

            // Right vertex node
            nod = s == 0 ? vertex : ELEMENTS[iel_c].vert[1];
            ndof += NREQNS;
            nrnod1 += 1;
            nrdof1 += NREQNS;
            NVERS[nod-1].geom_interf = 0;

            // Middle node
            nod = NODES[mdle_father-1].sons[s];
            ndof_m = mdle_order*NREQNS;

            if (ndof_m != 0) {
                ndof += ndof_m;
                nrnod1 += 1;
                nrdof1 += ndof_m;
                NODES[nod-1].geom_interf = 0; // 1 mdle per element, no sync needed
            }

            // Store pointer to map from element local dof to global dof
            // Prepare leltvar, laelt
            leltvar += ndof;
            laelt += ndof*ndof;
        }
    }

    // Save number of DOF
    nrdof1_tot = nrdof1;

    #ifdef DEBUG
    if (iprint >= 1){
        printf("solver: nrnod1/nrdof1 = %d/%d\n", nrnod1, nrdof1);
        printf("             leltvar       = %d\n", leltvar);
        printf("             laelt         = %d\n", laelt);
    }
    #endif

    // Test if the allocation was successful
    if (rhs == NULL || nod1_alloc == NULL || stiff == NULL || zxload == NULL) {
        printf("solver: FAILED SECOND ALLOCATION! [ALOC_ZONE]\n");
        exit(EXIT_FAILURE);
    }

    // INPUT FOR FINITE ELEMENT SOLVE 
    nrdof1 = 0;
    nrnod1 = 0;
    naelt = 0;
    int prev_na = 0; // Previous na value
    int prev_totaldof = 0; // Previous total dof value

    for(int iel_c = 0; iel_c < NR_ELEM; iel_c++) {
        int mdle_father = ELEMENTS[iel_c].middle_node;
        int mdle_order = ELEMENTS[iel_c].order; // -1+1
        int vertex = NODES[mdle_father-1].sons[2];
        for (int s = 0; s < 2; s++) {
            int iel = iel_c*2 + s; // Current element index
            int nod, na, ndof;
            int ndoft = 0;
            int next;
            char last;
            int totaldof = 0;

            int mdle = NODES[mdle_father-1].sons[s];

            // will only be 2 vertex nodes in 1D
            totaldof += NR_VERT * NREQNS; // 2 vertex nodes, each with NREQNS dofs

            // Will only be 1 middle node in 1D
            totaldof += mdle_order*NREQNS; // 1 middle node, with ndof2[0] dofs * NREQNS dofs
            
            // Get modified element stiffness matrix and load vector
            int nod1[2];
            if (s == 0) {
                nod1[0] = ELEMENTS[iel_c].vert[0];
                nod1[1] = vertex;
            } else {
                nod1[0] = vertex;
                nod1[1] = ELEMENTS[iel_c].vert[1];
            }
            // MODIFY: change the last argument for the place you have singularities, if you have them (can use intervals)
            elem_extra_mem(mdle, totaldof, stiff, zxload, nod1, 0);

            // Pointer to map from element local dof to global dof
            // Left vertex node
            nod = nod1[0]-1; // -1 To match indexing
            ndof = NREQNS;
            // If first visit to node
            if (NVERS[nod].geom_interf == 0) {
                nrnod1 += 1;
                NVERS[nod].geom_interf = nrnod1;

                nod1_alloc[nrnod1-1] = nrdof1;
                nrdof1 += ndof;

                na = nod1_alloc[NVERS[nod].geom_interf-1];
                for(int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] = zxload[ndoft];
                    ndoft += 1;
                }
            }
            // If not first visit to node
            else {
                na = nod1_alloc[NVERS[nod].geom_interf-1];
                for(int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] += zxload[ndoft];
                    ndoft += 1;
                }
            }

            // Right vertex node
            nod = nod1[1]-1; // -1 To match indexing
            ndof = NREQNS;
            // If first visit to node
            if (NVERS[nod].geom_interf == 0) {
                nrnod1 += 1;
                NVERS[nod].geom_interf = nrnod1;

                nod1_alloc[nrnod1-1] = nrdof1;
                nrdof1 += ndof;

                na = nod1_alloc[NVERS[nod].geom_interf-1];
                for(int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] = zxload[ndoft];
                    ndoft += 1;
                }
            }
            // If not first visit to node
            else {
                na = nod1_alloc[NVERS[nod].geom_interf-1];
                for(int k = 1; k <= ndof; k++) {
                    rhs[na + k - 1] += zxload[ndoft];
                    ndoft += 1;
                }
            }

            // Middle node
            nod = mdle-1; // -1 To match indexing
            ndof = mdle_order*NREQNS;
            if (ndof != 0) {
                // If first visit to node
                if (NODES[nod].geom_interf == 0) {
                    nrnod1 += 1;
                    NODES[nod].geom_interf = nrnod1;
                    #ifdef DEBUG
                    if (iprint >= 3) {
                        printf("solver: nrnod1, nrdof1 = %d %d\n", nrnod1, nrdof1);
                    }
                    #endif
                    nod1_alloc[nrnod1-1] = nrdof1;
                    nrdof1 += ndof;

                    na = nod1_alloc[NODES[nod].geom_interf-1];
                    for (int k = 1; k <= ndof; k++) {
                        rhs[na + k - 1] = zxload[ndoft];
                        ndoft += 1;
                    }
                }
                // If not first visit to node
                else {
                    na = nod1_alloc[NODES[nod].geom_interf-1];
                    for (int k = 1; k <= ndof; k++) {
                        rhs[na + k - 1] += zxload[ndoft];

                        ndoft += 1;
                    }
                }
            }

            // Accumulate the element stiffness matrix into the global stiffness matrix
            nod = nod1[1]-1;
            na = nod1_alloc[NVERS[nod].geom_interf-1]; // index 0
            //naelt = mount_global_stiffness_matrix(iel, totaldof, naelt_dup, na, prev_totaldof, prev_na);
            last = (iel_c == NR_ELEM - 1) && (s == 1); // Last element in the last pair
            if (!last) {
                if (s == 0) {
                    next = mdle_order + NR_VERT * NREQNS;
                } else {
                    // For the second element in the pair, next is the order of the next element + 1
                    next = ELEMENTS[iel_c+1].order + NR_VERT * NREQNS;
                }
            }
            naelt = mount_global_stiffness_matrix_CSR(iel, last, totaldof, naelt, na, prev_totaldof, prev_na, next);

            // Store totaldof for the next element
            prev_totaldof = totaldof;
            // Store right vertex node na for the next element
            prev_na = na; // index 1
        }
    }

    void *pt[64] = {0};
    MKL_INT iparm[64] = {0};
    MKL_INT maxfct = 1, mnum = 1, phase, error = 0, msglvl = 0; // 1 system, 1 matrix, phase we are doing, error code, message level
    MKL_INT mtype = 11; // Real unsymmetric matrix
    MKL_INT nrhs = 1;
    MKL_INT n = nrdof1_tot; // Number of rows
    innit_iparm(iparm); // Initialize iparm with default values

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

    // Loop through finite elements
    for (int iel_c = 0; iel_c < NR_ELEM; iel_c++) {
        int mdle_father = ELEMENTS[iel_c].middle_node;
        int mdle_order = ELEMENTS[iel_c].order; // -1+1
        int vertex = NODES[mdle_father-1].sons[2];
        for (int s = 0; s < 2; s++) {
            int iel = iel_c*2 + s; // Current element index
            int nod, na, ndof;

            // Left vertex node
            if (iel == 0) {
                nod = ELEMENTS[0].vert[0]-1;
                na = nod1_alloc[NVERS[nod].geom_interf-1];

                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    NVERS[nod].zdofs[ivar] = x[na];
                    rhs[na] = 0.0; // Reset rhs to 0.0
                    na += 1;
                }
                NVERS[nod].geom_interf = 0;
            }
            // Right vertex node
            nod = s == 0 ? vertex-1 : ELEMENTS[iel_c].vert[1]-1; // -1 To match the indexing
            na = nod1_alloc[NVERS[nod].geom_interf-1];

            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[ivar] = x[na];
                rhs[na] = 0.0; // Reset rhs to 0.0
                na += 1;
            }
            NVERS[nod].geom_interf = 0;

            // Middle node
            ndof = mdle_order*NREQNS;
            if (ndof != 0) {
                nod = NODES[mdle_father-1].sons[s]-1;
                na = nod1_alloc[NODES[nod].geom_interf-1];

                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int k = 0; k < ndof; k++) {
                        NODES[nod].zdofs[ivar][k] = x[na];
                        rhs[na] = 0.0; // Reset rhs to 0.0
                        na += 1;
                    }
                }
                NODES[nod].geom_interf = 0;
            }
        }
    }
}