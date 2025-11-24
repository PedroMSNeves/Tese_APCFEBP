#include <stdio.h>
#include <stdlib.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../meshgen/allocds.h"
#include "../utilities/discard_line.h"
#include "../adapt_hp/alloc_node.h"

#include "dumpin.h"

void dumpin(FILE *file, const char *Dumpfile) {
    int iel, nod, ndof;
    int maxeqns_old;

    // Open the dump file
    file = fopen(Dumpfile, "r");
    if (file == NULL) {
        fprintf(stderr, "Error opening file %s\n", Dumpfile);
        exit(1);
    }

    // Read in the data
    fscanf(file, "%d %d %d %d %d %d %d %d %d %d %d",
           &NRELIS, &NRELES, &NRVERS, &NRNODS, &NREQNS, &NRDOFS,
           &MAXVERS, &MAXNODS, &maxeqns_old, &NPVERS, &NPNODS);
    discard_line(file);

    if (maxeqns_old != MAXEQNS) {
        fprintf(stderr, "dumpin: RECOMPILE THE CODE: MAXEQNS, maxeqns_old = %d %d\n", MAXEQNS, maxeqns_old);
        exit(1);
    }

    // Allocate memory for the data structure arrays
    allocds();

    // Read in the info about the elements
    for (iel = 1; iel <= NRELIS; iel++) {
        fscanf(file, "%d %d %d %d %d",
               &ELEMS[iel-1].nodes[0], &ELEMS[iel-1].nodes[1], &ELEMS[iel-1].nodes[2],
               &ELEMS[iel-1].neig[0], &ELEMS[iel-1].neig[1]);
        discard_line(file);
    }

    // Read in the info about the vertices
    for (nod = 1; nod <= MAXVERS; nod++) {
        fscanf(file, "%d", &NVERS[nod-1].bcond);
        discard_line(file);
        fscanf(file, "%d", &NVERS[nod-1].father);
        discard_line(file);
        fscanf(file, "%lf", &NVERS[nod-1].coord);
        discard_line(file);
        for (int i = 1; i <= MAXEQNS; i++) {
            fscanf(file, "%lf", &NVERS[nod-1].zdofs[i-1]);
        }
        discard_line(file); // needed here to pass the zdofs line
    }

    // Read in the info about the higher order nodes
    for (nod = 1; nod <= MAXNODS; nod++) {
        fscanf(file, "%d", &NODES[nod-1].order);
        discard_line(file);
        fscanf(file, "%d", &NODES[nod-1].father);
        discard_line(file);
        for (int i = 1; i <= 3; i++) {
            fscanf(file, "%d", &NODES[nod-1].sons[i-1]);
        }
        discard_line(file);
        ndof = NODES[nod-1].order - 1;
        if (ndof > 0) {
            NODES[nod-1].zdofs = (double **)malloc(MAXEQNS * sizeof(double *));
            // The loop is diferent from the original code
            // read in fortran reads one line, so here we read values into zdofs
            // while we still have values to read in the same line
            // if we reach the end of the line, we break the loop
            int flag = 0; // used to break both loops
            for (int i = 1; i <= MAXEQNS; i++) {
                NODES[nod-1].zdofs[i-1] = (double *)malloc(ndof * sizeof(double));
                for (int j = 1; j <= ndof; j++) {
                    if (fscanf(file, "%lf", &NODES[nod-1].zdofs[i-1][j-1]) != 1) {
                        printf("Error reading in the data\n");
                        exit(1);
                    }
                }
                char c;
                // Eat up any white spaces
                while ((c = fgetc(file)) == ' ');

                // if we reach the end of the line, break the loop
                if (c == '\n' || c == EOF) {
                    flag = 1;
                    break;
                } else { // ifnot, put the character back
                    ungetc(c, file);
                }
            }
            // if(flag) already ate the \n
            if(!flag) {
                discard_line(file);
            }
        }
    }

    // Close the dump file
    fclose(file);
}