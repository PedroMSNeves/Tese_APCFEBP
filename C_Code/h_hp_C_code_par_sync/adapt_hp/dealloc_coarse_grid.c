#include <stdio.h>
#include <stdlib.h>
#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"

#include "dealloc_coarse_grid.h"

// Deallocates arrays storing the info on the coarse grid
void dealloc_coarse_grid(element_refined* ELEMENTS) {
    /*#pragma omp single nowait
    {
        if (ELEMENTS == NULL) {
            printf("dealloc_coarse_grid: 2\n");
            printf("MEMORY NOT DEALLOCATED !!\n");
            exit(1);
        }
    }*/
    
    // Deallocate the memory for the elements
    #pragma omp for schedule(dynamic) nowait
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
    // Deallocate the memory for the array
    /*#pragma omp single
    {
        free(ELEMENTS);
        ELEMENTS = NULL;
    }*/
}