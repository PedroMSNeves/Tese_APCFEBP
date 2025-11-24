#include <stdio.h>
#include <stdlib.h>
#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"

#include "dependencies.h"

#include "dealloc_coarse_grid.h"

// Deallocates arrays storing the info on the coarse grid
void dealloc_coarse_grid_solo(element_refined *ELEMENTS) {
    // Deallocate the memory for the elements
    for (int iel = 0; iel < NR_ELEM; iel++) {
        if (ELEMENTS[iel].zusolhp != NULL) {
            for (int k = 0; k < 2; k++){
                if(ELEMENTS[iel].zusolhp[k] != NULL) {
                    for (int i = 0; i < NREQNS;i++) {
                        if(ELEMENTS[iel].zusolhp[k][i] != NULL) {
                            free(ELEMENTS[iel].zusolhp[k][i]);
                            ELEMENTS[iel].zusolhp[k][i] = NULL;
                        }
                    }
                    free(ELEMENTS[iel].zusolhp[k]);
                    ELEMENTS[iel].zusolhp[k] = NULL;
                }
            }
            free(ELEMENTS[iel].zusolhp);
            ELEMENTS[iel].zusolhp = NULL;
        }
    }
}

void dealloc_coarse_grid(element_refined *ELEMENTS) {
    // Deallocate the memory for the elements
    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        int ch = chunk_id * base + min(chunk_id, rest);
        int end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in : unref_dealloc_store_deps[0][chunk_id])
        {
            for (int iel = ch; iel < end_chunk; iel++) {
                if (ELEMENTS[iel].zusolhp != NULL) {
                    for (int k = 0; k < 2; k++){
                        for (int i = 0; i < NREQNS;i++) {
                            if(ELEMENTS[iel].zusolhp[k][i] != NULL) {
                                free(ELEMENTS[iel].zusolhp[k][i]);
                                ELEMENTS[iel].zusolhp[k][i] = NULL;
                            }
                        }
                        free(ELEMENTS[iel].zusolhp[k]);
                        ELEMENTS[iel].zusolhp[k] = NULL;
                    }
                    free(ELEMENTS[iel].zusolhp);
                    ELEMENTS[iel].zusolhp = NULL;
                }
            }
        }
    }
}