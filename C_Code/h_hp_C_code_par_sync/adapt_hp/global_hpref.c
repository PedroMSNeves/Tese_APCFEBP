#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"
#include "../module/tree.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "../meshmods/break.h"
#include "../meshmods/nodmod.h"

#include "global_hpref.h"

int l_NRDOFS = 0, l_NRNODS = 0, l_NRVERS = 0, l_NRELES = 0;
// Performs a global hp-refinement and rotates current dof to the second
// position in the data structure arrays
void global_hpref_reduct(element_refined* ELEMENTS) {
    //int nr_elem_to_refine = NRELES;
    int mdle, norder, nson;
    int max,ndof;
    int nver, nnod;
    // Break the elements from the list
    /*#pragma omp for schedule(dynamic)
    for (int iel = 0; iel < NR_ELEM; iel++) { // Before nr_elem_to_refine
        mdle = ELEMENTS[iel].middle_node;
        break_el(mdle);
    }*/

    // Perform global p-refinement
    #pragma omp for schedule(dynamic) reduction(+:l_NRDOFS, l_NRNODS, l_NRVERS, l_NRELES)
    for (int iel = 0; iel < NR_ELEM; iel++) { // I joined both loops
        mdle = ELEMENTS[iel].middle_node;
        //break_el(mdle);
        //break_el_reduct(mdle, &l_NRDOFS, &l_NRNODS, &l_NRVERS, &l_NRELES);
        break_el_reduct_extra_mem(mdle, &l_NRDOFS, &l_NRNODS, &l_NRVERS, &l_NRELES, ELEMENTS[iel].vert);

        norder = ELEMENTS[iel].order;

        // Increase the order of approximation for the element sons
        for (int is = 0; is < 2; is++) {
            nson = NODES[mdle-1].sons[is];
            //nodmod(nson, norder + 1);
            nodmod_reduct(nson, norder + 1, &l_NRDOFS);
        }
    }
    /*#pragma omp single
    {
        NRNODS += l_NRNODS;
        NRVERS += l_NRVERS;
    }
    // Save current dof by shifting them to the second position
    #pragma omp for schedule(dynamic) nowait
    for (int nod = 0; nod < NRVERS; nod++) {
        // Vertices first
        for (int ivar = 0; ivar < NREQNS; ivar++) {
            NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
        }
    }
    // High-order nodes
    #pragma omp for schedule(dynamic) nowait // safe to nowait because solver has syncs
    for (int nod = 0; nod < NRNODS; nod++) {
        int ndof = NODES[nod].order - 1;
        if (ndof > 0) {
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < ndof; j++) {
                    NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                }
            }
        }
    }*/
    #pragma omp for schedule(dynamic) nowait
    for (int iel = 0; iel < NR_ELEM; iel++) {
        // Original vertices first
        int nod;
        int mdle = ELEMENTS[iel].middle_node;
        int ndof;
        /* Only first element needs to shift the most left vertex*/
        if (iel == 0) {
            nod = ELEMENTS[0].vert[0]-1;
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
            }
        }
        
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
        nod = mdle-1; // no need for this?? because solver 2 will not use this nodes?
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
    #pragma omp single nowait
    {
        NRNODS += l_NRNODS;
        NRVERS += l_NRVERS;
        NRDOFS += l_NRDOFS;
        NRELES += l_NRELES;
        l_NRDOFS = 0;
        l_NRNODS = 0;
        l_NRVERS = 0;
        l_NRELES = 0;
    }
    //#pragma omp single
    //nver = NRVERS+l_NRVERS;
    //nnod = NRNODS+l_NRNODS;
    //max = nver > nnod ? nver : nnod; //NRVERS+l_NRVERS > NRNODS+l_NRNODS ? NRVERS+l_NRVERS : NRNODS+l_NRNODS;
    
    
    // Save current dof by shifting them to the second position
    /*#pragma omp for schedule(dynamic) // 2 for's together
    for (int nod = 0; nod < max; nod++) {
        // Vertices first
        if (nod < nver){
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
            }
        }
        // High-order nodes
        if (nod < nnod) {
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
    #pragma omp single nowait
    {
        NRDOFS += l_NRDOFS;
        NRNODS += l_NRNODS;
        NRVERS += l_NRVERS;
        NRELES += l_NRELES;
        l_NRDOFS = 0;
        l_NRNODS = 0;
        l_NRVERS = 0;
        l_NRELES = 0;
    }*/
    // High-order nodes
    /*#pragma omp for schedule(dynamic) nowait // safe to nowait because solver has syncs
    for (int nod = 0; nod < NRNODS; nod++) {
        int ndof = NODES[nod].order - 1;
        if (ndof > 0) {
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < ndof; j++) {
                    NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                }
            }
        }
    }*/
}
#if 0
void global_hpref() {
    //int nr_elem_to_refine = NRELES;
    int mdle, norder, nson;
    int max,ndof;
    // Break the elements from the list
    /*#pragma omp for schedule(dynamic)
    for (int iel = 0; iel < NR_ELEM; iel++) { // Before nr_elem_to_refine
        mdle = ELEMENTS[iel].middle_node;
        break_el(mdle);
    }*/

    // Perform global p-refinement
    #pragma omp for schedule(dynamic) 
    for (int iel = 0; iel < NR_ELEM; iel++) { // I joined both loops
        mdle = ELEMENTS[iel].middle_node;
        break_el(mdle);

        norder = ELEMENTS[iel].order;

        // Increase the order of approximation for the element sons
        for (int is = 0; is < 2; is++) {
            nson = NODES[mdle-1].sons[is];
            nodmod(nson, norder + 1);
        }
    }
    // Save current dof by shifting them to the second position
    // Vertices first
    #pragma omp for schedule(dynamic) nowait
    for (int nod = 0; nod < NRVERS; nod++) {
        for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
        }
    }
    // High-order nodes
    #pragma omp for schedule(dynamic) nowait // safe to nowait because solver has syncs
    for (int nod = 0; nod < NRNODS; nod++) {
        int ndof = NODES[nod].order - 1;
        if (ndof > 0) {
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                for (int j = 0; j < ndof; j++) {
                    NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                }
            }
        }
    }
    /*max = NRVERS > NRNODS ? NRVERS : NRNODS;
    // Save current dof by shifting them to the second position
    #pragma omp for schedule(dynamic) nowait
    for (int nod = 0; nod < max; nod++) {
        // Vertices first
        if (nod < NRVERS){
            for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
            }
        }
        // High-order nodes
        if (nod < NRNODS) {
            ndof = NODES[nod].order - 1;
            if (ndof > 0) {
                for (int ivar = 0; ivar < NREQNS; ivar++) {
                    for (int j = 0; j < ndof; j++) {
                        NODES[nod].zdofs[NREQNS + ivar][j] = NODES[nod].zdofs[ivar][j];
                    }
                }
            }
        }
    }*/
}
#endif