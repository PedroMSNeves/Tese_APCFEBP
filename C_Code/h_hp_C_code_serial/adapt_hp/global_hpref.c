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

// Performs a global hp-refinement and rotates current dof to the second
// position in the data structure arrays
void global_hpref(element_refined *ELEMENTS) {
    int mdle, norder, nson;
    int max,ndof;
    // Break the elements from the list && Perform global p-refinement
    for (int iel = 0; iel < NR_ELEM; iel++) { // I joined both loops
        mdle = ELEMENTS[iel].middle_node;
        //break_el(mdle);
        break_el_extra_mem(mdle, ELEMENTS[iel].vert); // Break the element and store the vertices

        norder = ELEMENTS[iel].order;

        // Increase the order of approximation for the element sons
        for (int is = 0; is < 2; is++) {
            nson = NODES[mdle-1].sons[is];
            nodmod(nson, norder + 1);
        }
    }
    // Save current dof by shifting them to the second position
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
    // Vertices first
    /*for (int nod = 0; nod < NRVERS; nod++) {
        for (int ivar = 0; ivar < NREQNS; ivar++) {
                NVERS[nod].zdofs[NREQNS + ivar] = NVERS[nod].zdofs[ivar];
        }
    }
    // High-order nodes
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