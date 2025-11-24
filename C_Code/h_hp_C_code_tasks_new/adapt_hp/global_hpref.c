#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "../meshmods/break.h"
#include "../meshmods/nodmod.h"

#include "id.h"
#include "dependencies.h"

#include "global_hpref.h"

// Array for each thread to store the updates to the number of dof, nodes, vertices and elements
int *ll_NRDOFS;
int *ll_NRNODS;
int *ll_NRVERS;
int *ll_NRELES;

void innit_global_hpref() {

    int max_threads = omp_get_max_threads();
    ll_NRDOFS = (int *)malloc(max_threads * sizeof(int));
    ll_NRNODS = (int *)malloc(max_threads * sizeof(int));
    ll_NRVERS = (int *)malloc(max_threads * sizeof(int));
    ll_NRELES = (int *)malloc(max_threads * sizeof(int));	
    for (int i = 0; i < max_threads; i++) {
        ll_NRDOFS[i] = 0;
        ll_NRNODS[i] = 0;
        ll_NRVERS[i] = 0;
        ll_NRELES[i] = 0;
    }
}

void compact_results() {
    // Compact the results from the threads into the global variables
    for (int i = 0; i < omp_get_num_threads(); i++) {
            NRDOFS += ll_NRDOFS[i];
            NRNODS += ll_NRNODS[i];
            NRVERS += ll_NRVERS[i];
            NRELES += ll_NRELES[i];
            ll_NRDOFS[i] = 0;
            ll_NRNODS[i] = 0;
            ll_NRVERS[i] = 0;
            ll_NRELES[i] = 0;
    }
}

// Performs a global hp-refinement and rotates current dof to the second
// position in the data structure arrays
void global_hpref_reduct_first(element_refined *ELEMENTS) {
    int ch, end_chunk;


    end_chunk = base + min(1, rest);
    #pragma omp task depend(in: hpref_deps[0][0]) depend(out: shift_deps[0][0])
    {
        int mdle, norder, nson;
        for (int iel = 0; iel < end_chunk; iel++) {
            mdle = ELEMENTS[iel].middle_node;
            break_el_reduct_extra_mem_first(mdle, &ll_NRDOFS[id_thread], &ll_NRNODS[id_thread], &ll_NRVERS[id_thread], &ll_NRELES[id_thread], ELEMENTS[iel].vert);

            norder = ELEMENTS[iel].order;

            // Increase the order of approximation for the element sons
            for (int is = 0; is < 2; is++) {
                nson = NODES[mdle-1].sons[is];
                nodmod_reduct(nson, norder + 1, &ll_NRDOFS[id_thread]);
            }
        }
    }
    for (int chunk_id = 1; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #ifdef STEP2
        #pragma omp task depend(in: hpref_deps[0][chunk_id]) depend(out: shift_deps[0][chunk_id])
        #else
        #pragma omp task depend(in: hpref_deps[0][chunk_id-1], hpref_deps[0][chunk_id]) depend(out: shift_deps[0][chunk_id])
        #endif
        {
            int mdle, norder, nson;
            for (int iel = ch; iel < end_chunk; iel++) {
                mdle = ELEMENTS[iel].middle_node;
                break_el_reduct_extra_mem_first(mdle, &ll_NRDOFS[id_thread], &ll_NRNODS[id_thread], &ll_NRVERS[id_thread], &ll_NRELES[id_thread], ELEMENTS[iel].vert);

                norder = ELEMENTS[iel].order;

                // Increase the order of approximation for the element sons
                for (int is = 0; is < 2; is++) {
                    nson = NODES[mdle-1].sons[is];
                    nodmod_reduct(nson, norder + 1, &ll_NRDOFS[id_thread]);
                }
            }
        }
    }
    
    
}