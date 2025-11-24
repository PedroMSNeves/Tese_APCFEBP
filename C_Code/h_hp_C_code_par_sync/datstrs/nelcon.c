#include <stdlib.h>
#include <stdio.h>
#include "../module/data_structure1D.h"
#include "../utilities/locate.h"
#include "../utilities/pause.h"

#include "nelcon.h"

void nelcon(int Mdle0, int *Mdle1) {
    int iprint = 0;
    int mdle = Mdle0;
    int nel, nfath, noson;

    while (1) {
        // Select next initial mesh element
        if (mdle == 0) {
            nel = 1;
            mdle = ELEMS[nel-1].nodes[2];
            break;
        } else {
            // Not the first element in the mesh
            nfath = NODES[mdle-1].father;

            // Initial mesh element
            if (nfath < 0) {
                // Move to the next initial mesh element
                nel = -nfath + 1;
                if (nel > NRELIS) {
                    printf("nelcon: LAST ELEMENT ON INPUT !!\n");
                    exit(1);
                }
                // Get the next element middle node
                mdle = ELEMS[nel-1].nodes[2];
                break;
            } else {
                locate(mdle, NODES[nfath-1].sons, 2, &noson);

                // If mdle is not the last son in the family
                if (noson == 1) {
                    mdle = NODES[nfath-1].sons[1];
                    break;
                } else {
                    // Move up on the tree
                    mdle = nfath;
                }
            }
        }
    }
    while (1) {
        #ifdef DEBUG
        if (iprint == 1) {
            printf("nelcon: AFTER STEP 1: Mdle0, mdle = %d, %d\n", Mdle0, mdle);
        }
        #endif

        // Check if node of an active element
        if (NODES[mdle-1].sons[0] == 0) {
            *Mdle1 = mdle;
            #ifdef DEBUG
            if (iprint == 1) {
                printf("nelcon: FINAL Mdle1 = %d\n", *Mdle1);
                pause();
            }
            #endif
            return;
        } else {
            // Move down to the first son
            mdle = NODES[mdle-1].sons[0];
        }
    }
}