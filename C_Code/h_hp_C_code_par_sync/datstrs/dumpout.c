#include <stdlib.h>
#include <stdio.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../adapt_hp/alloc_node.h"

#include "dumpout.h"

void dumpout(FILE *file, const char *Dumpfile) {
    int iel, nod, ndof;

    // Open the dump file
    file = fopen(Dumpfile, "w");
    if (file == NULL) {
        fprintf(stderr, "Error opening file %s\n", Dumpfile);
        exit(1);
    }

    // Store data structure parameters and pointers
    fprintf(file, "%d %d %d %d %d %d %d %d %d %d %d\n",
            NRELIS, NRELES, NRVERS, NRNODS, NREQNS, NRDOFS,
            MAXVERS, MAXNODS, MAXEQNS, NPVERS, NPNODS);

    // Store the info about the elements
    for (iel = 1; iel <= NRELIS; iel++) {
        fprintf(file, "%d %d %d %d %d\n",
                ELEMS[iel-1].nodes[0], ELEMS[iel-1].nodes[1], ELEMS[iel-1].nodes[2],
                ELEMS[iel-1].neig[0], ELEMS[iel-1].neig[1]);
    }

    // Store the info about the vertices
    for (nod = 1; nod <= MAXVERS; nod++) {
        fprintf(file, "%d\n", NVERS[nod-1].bcond);
        fprintf(file, "%d\n", NVERS[nod-1].father);
        fprintf(file, "%lf\n", NVERS[nod-1].coord);
        for (int i = 1; i <= MAXEQNS-1; i++) {
            fprintf(file, "%lf ", NVERS[nod-1].zdofs[i-1]);
        }
        fprintf(file, "%lf\n", NVERS[nod-1].zdofs[MAXEQNS-1]);
    }

    // Store the info about the higher order nodes
    for (nod = 1; nod <= MAXNODS; nod++) {
        fprintf(file, "%d\n", NODES[nod-1].order);
        fprintf(file, "%d\n", NODES[nod-1].father);
        for (int i = 1; i <= 2; i++) {
            fprintf(file, "%d ", NODES[nod-1].sons[i-1]);
        }
        fprintf(file, "%d\n", NODES[nod-1].sons[2]);
        ndof = NODES[nod-1].order - 1;
        if (ndof > 0) {
            for (int i = 1; i <= MAXEQNS; i++) {
                if (NODES[nod-1].zdofs[i-1] != NULL) {
                    for (int j = 1; j <= ndof-1; j++) {
                        fprintf(file, "%lf ", NODES[nod-1].zdofs[i-1][j-1]);
                    }
                    if(i >= MAXEQNS || NODES[nod-1].zdofs[i] == NULL) {
                        fprintf(file, "%lf\n", NODES[nod-1].zdofs[i-1][ndof-1]);
                    } else {
                        fprintf(file, "%lf ", NODES[nod-1].zdofs[i-1][ndof-1]);
                    }
                } else break;
            }
        }
    }

    // Close the dump file
    fclose(file);
}