#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"

#include "../datstrs/nelcon.h"
#include "../datstrs/findap.h"
#include "../constr_util/history.h"
#include "../SOLVER/solver.h"

#include "dealloc_coarse_grid.h"

#include "dependencies.h"

#include "store_coarse_grid.h"

char alloc;

void fill_dofs(int iel, int mdle_order) {
    int ndof = (mdle_order + 2) * NREQNS; // Number of dofs for the element
    if (iel == 0) {
        dofs1[iel*2] = ndof;
    } else {
        dofs1[iel*2] = dofs1[(iel-1)*2] + ndof;
    }
    
    // Add ndof-1 to the previous element
    if (iel != 0) {
        dofs1[(iel-1)*2+1] += ndof - 1; // The "wing" of the array
    }

    if (iel == 0) {
        // Number of entries to the global stiffness matrix
        // Next element needs to add ndof-1 of his order to this entry
        dofs1[1] = ndof*ndof; 
    // Assumes the mesh has always more than 1 element
    } else {
        dofs1[iel*2+1] = dofs1[(iel-1)*2+1] + (ndof-1)*(ndof-1) + (ndof-1);
    }

    // Has we hpref is always the same, we know the number of dofs for each element in the fine mesh
    // Each iel, will have 2 sons, each with dof number of  ((mdle_order+1) + 2) * NREQNS;
    ndof = (mdle_order + 1 + 2) * NREQNS;
    for(int s = 0; s < 2; s++) {
        int iel_son = iel*2 + s;
        
        if (iel_son == 0) {
            dofs2[iel_son*2] = ndof; // Number of dofs for the son element
        } else {
            dofs2[iel_son*2] = dofs2[(iel_son-1)*2] + ndof; // Number of dofs for the son element
        }

        if (iel_son != 0) {
            dofs2[(iel_son-1)*2+1] += ndof - 1; // The "wing" of the array
        }

        if (iel_son == 0) {
            dofs2[1] = ndof*ndof; // Next element needs to add ndof-1 of his order to this entry
        } else {
            dofs2[iel_son*2+1] = dofs2[(iel_son-1)*2+1] + (ndof-1)*(ndof-1) + (ndof-1);
        }
    }
}

// Initiates array ELEMENTS and stores the current coarse grid information
void store_coarse_grid_1(element_refined *ELEMENTS) {
    // Check if the memory has not been allocated yet
    int threads = omp_get_num_threads();
    NR_ELEM = NRELES;
    num_chunks = NR_ELEM > threads * CHUNKS ? threads * CHUNKS : NR_ELEM;
    base = NR_ELEM / num_chunks;
    rest = NR_ELEM % num_chunks;
    //chunks = NR_ELEM > threads * CHUNKS ? NR_ELEM / threads / CHUNKS : 1;
    
    // Store the element info
    int end_chunk = base + min(1, rest);
    #pragma omp task depend(out: store_deps[0][0])
    {
        // Iter 0
        int mdle = 0;
        int norder = 0;
        nelcon(mdle, &mdle);
        findap(mdle, &norder);
        ELEMENTS[0].middle_node = mdle;
        ELEMENTS[0].order = norder;
        fill_dofs(0, norder-1);

        // Rest of the elements of the chunk
        for (int iel = 1; iel < end_chunk; iel++) {
            mdle = ELEMENTS[iel-1].middle_node;
            norder = 0;
            nelcon(mdle, &mdle);
            findap(mdle, &norder);
            ELEMENTS[iel].middle_node = mdle;
            ELEMENTS[iel].order = norder;
            fill_dofs(iel, norder-1);
        }
    }

    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        int ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: store_deps[0][chunk_id-1]) depend(out: store_deps[0][chunk_id])
        {
            for (int iel = ch; iel < end_chunk; iel++) {
                int mdle = ELEMENTS[iel-1].middle_node;
                int norder = 0;
                nelcon(mdle, &mdle);
                findap(mdle, &norder);
                ELEMENTS[iel].middle_node = mdle;
                ELEMENTS[iel].order = norder;
                fill_dofs(iel, norder-1);
            }
        }
    }
    return;
}

int process_old_element(element_refined *ELEMENTS, element_refined* ELEMENTS_OLD, int iel, int count) {
    // Process the old element
    int mdle = ELEMENTS_OLD[iel].middle_node;
    int norder = 0;
    int j = 0;
    if (ELEMENTS_OLD[iel].ref_flag == 0 || ELEMENTS_OLD[iel].ref_flag == 1) {
        findap(mdle, &norder);
        ELEMENTS[count].middle_node = mdle;
        ELEMENTS[count].order = norder;
        ELEMENTS[count].vert[0] = ELEMENTS_OLD[iel].vert[0];
        ELEMENTS[count].vert[1] = ELEMENTS_OLD[iel].vert[1];
        fill_dofs(count, norder-1);
        j++;
    } else if (ELEMENTS_OLD[iel].ref_flag == -1 || ELEMENTS_OLD[iel].ref_flag == -11) {
        int vertex = NODES[mdle-1].sons[2];
        for (int is = 0; is < 2; is++) {
            int sub_mdle = NODES[mdle-1].sons[is];
            findap(sub_mdle, &norder);
            ELEMENTS[count+j].middle_node = sub_mdle;
            ELEMENTS[count+j].order = norder;
            if (is == 0) {
                ELEMENTS[count+j].vert[0] = ELEMENTS_OLD[iel].vert[0];
                ELEMENTS[count+j].vert[1] = vertex;
            } else if (is == 1) {
                ELEMENTS[count+j].vert[0] = vertex;
                ELEMENTS[count+j].vert[1] = ELEMENTS_OLD[iel].vert[1];
            } else {
                printf("store_coarse_grid: ERROR IN VERTEX !!\n");
                exit(1);
            }
            fill_dofs(count+j, norder-1);
            j++;
        }
    }
    return j;
}

void store_coarse_grid(element_refined *ELEMENTS, element_refined* ELEMENTS_OLD) {  
    // Store the element info
    int ch, end_chunk;
    end_chunk = base + min(1, rest);
    #pragma omp task depend(in: unref_dealloc_store_deps[0][0]) depend(out: store_deps[0][0])
    {
        // Iter 0
        int count=0;
        int index = 0;
        for (int iel = 0; iel < end_chunk; iel++) {
            count += process_old_element(ELEMENTS, ELEMENTS_OLD, iel, count);
        }
        sub_chunk_size[index] = count;
    }

    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: unref_dealloc_store_deps[0][chunk_id], store_deps[0][chunk_id-1]) depend(out: store_deps[0][chunk_id])
        {
            int index = chunk_id;
            int count = sub_chunk_size[index-1];
            for (int iel = ch; iel < end_chunk; iel++) {
                count += process_old_element(ELEMENTS, ELEMENTS_OLD, iel, count);
            }
            sub_chunk_size[index] = count;
        }
    }
    return;
}