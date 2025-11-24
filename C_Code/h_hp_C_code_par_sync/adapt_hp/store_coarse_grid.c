#include <stdio.h>
#include <stdlib.h>
//#include <complex.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"

#include "../datstrs/nelcon.h"
#include "../datstrs/findap.h"
#include "../constr_util/history.h"

#include "dealloc_coarse_grid.h"

#include "store_coarse_grid.h"

// Initiates array ELEMENTS and stores the current coarse grid information
void store_coarse_grid_1(element_refined *ELEMENTS) {
    int mdle = 0;
    int norder = 0;
    // Check if the memory has not been allocated yet
    //#pragma omp single nowait
    //{
    /*if (ELEMENTS != NULL) {
        // Memory has not been deallocated
        // If it comes here, the hp_adapt did something wrong
        //dealloc_coarse_grid();
        printf("store_coarse_grid: 1\n"); 
        printf("MEMORY NOT DEALLOCATED !!\n");
        exit(1);
    }*/
    NR_ELEM = NRELES;

    // Allocate memory for elements in the mesh
    /*ELEMENTS = (element_refined *)malloc(NR_ELEM * sizeof(element_refined)); // Before NRELES
    if (ELEMENTS == NULL) {
        printf("store_coarse_grid: MEMORY NOT ALLOCATED !!\n");
        exit(1);
    }*/

    // Store the element info
    for (int iel = 0; iel < NR_ELEM; iel++) { // Before <= NRELES
        nelcon(mdle, &mdle);
        //history(mdle, tree);
        findap(mdle, &norder);
        ELEMENTS[iel].middle_node = mdle;
        ELEMENTS[iel].order = norder;
    }
    //}
    return;
}

void process_old_element(element_refined *ELEMENTS, element_refined* ELEMENTS_OLD, int iel, int count) {
    // Process the old element
    int mdle = ELEMENTS_OLD[iel].middle_node;
    int norder = 0;
    //int j = 0;
    if (ELEMENTS_OLD[iel].ref_flag == 0 || ELEMENTS_OLD[iel].ref_flag == 1) {
        findap(mdle, &norder);
        ELEMENTS[count].middle_node = mdle;
        ELEMENTS[count].order = norder;
        ELEMENTS[count].vert[0] = ELEMENTS_OLD[iel].vert[0];
        ELEMENTS[count].vert[1] = ELEMENTS_OLD[iel].vert[1];
        //j++;
    } else if (ELEMENTS_OLD[iel].ref_flag == -1 || ELEMENTS_OLD[iel].ref_flag == -11) {
        int vertex = NODES[mdle-1].sons[2];
        for (int is = 0; is < 2; is++) {
            int sub_mdle = NODES[mdle-1].sons[is];
            findap(sub_mdle, &norder);
            ELEMENTS[count+is].middle_node = sub_mdle;
            ELEMENTS[count+is].order = norder;
            if (is == 0) {
                ELEMENTS[count+is].vert[0] = ELEMENTS_OLD[iel].vert[0];
                ELEMENTS[count+is].vert[1] = vertex;
            } else if (is == 1) {
                ELEMENTS[count+is].vert[0] = vertex;
                ELEMENTS[count+is].vert[1] = ELEMENTS_OLD[iel].vert[1];
            } else {
                printf("store_coarse_grid: ERROR IN VERTEX !!\n");
                exit(1);
            }
            //j++;
        }
    }
    //return j;
}


void store_coarse_grid(element_refined *ELEMENTS, element_refined *ELEMENTS_OLD, int* arr) {
    int mdle = 0;
    int norder = 0;
    int count = 0;
    // Check if the memory has not been allocated yet
    //#pragma omp single nowait
    //{
    /*if (ELEMENTS != NULL) {
        // Memory has not been deallocated
        // If it comes here, the hp_adapt did something wrong
        //dealloc_coarse_grid();
        printf("store_coarse_grid: 1\n"); 
        printf("MEMORY NOT DEALLOCATED !!\n");
        exit(1);
    }*/
    //NR_ELEM = NRELES;

    // Allocate memory for elements in the mesh
    /*ELEMENTS = (element_refined *)malloc(NR_ELEM * sizeof(element_refined)); // Before NRELES
    if (ELEMENTS == NULL) {
        printf("store_coarse_grid: MEMORY NOT ALLOCATED !!\n");
        exit(1);
    }*/

    // Store the element info
    #pragma omp for schedule(dynamic)
    for (int iel = 0; iel < NR_ELEM; iel++) { // Before <= NRELES
        //nelcon(mdle, &mdle);
        //history(mdle, tree);
        process_old_element(ELEMENTS, ELEMENTS_OLD, iel, iel==0? 0 : arr[iel-1]);
    }
    #pragma omp single
    {
        NR_ELEM = NRELES;
    }
    return;
}