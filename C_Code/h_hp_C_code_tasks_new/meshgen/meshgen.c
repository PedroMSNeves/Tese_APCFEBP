#include <stdio.h>
#include <stdlib.h>
#include "../commons/cinout.h"
#include "../commons/syscom.h"
#include "../commons/cdata.h"
#include "../module/data_structure1D.h"
#include "allocds.h"
#include "../utilities/discard_line.h"
#include "../adapt_hp/alloc_node.h"

#include "meshgen.h"

void meshgen() { // VERIFY IF WORKS AS INTENDED, BECAUSE OF C IS 0 INDEXED AND FORTRAN IS 1 INDEXED
    int nod, nel, norder, ibc1, ibc2, ndof;
    double dx;

    // Read in the maximum number of elements and nodes
    fscanf(NIN, "%d,%d", &MAXVERS, &MAXNODS);
    discard_line(NIN);

    // Read in the number of elements for the initial mesh
    fscanf(NIN, "%d", &NRELIS);
    discard_line(NIN);

    // Read in the initial order of approximation
    fscanf(NIN, "%d", &norder);
    discard_line(NIN);

    // Read in the length of the interval for the BVP
    fscanf(NIN, "%lf", &XL);
    discard_line(NIN);

    // Read in BC flags
    fscanf(NIN, "%d %d", &ibc1, &ibc2);
    discard_line(NIN);

    // Number of scalar unknowns (equations to solve)
    fscanf(NIN, "%d", &NREQNS);
    discard_line(NIN);

    // Echo the read-in data
    fprintf(stdout, "meshgen:\n");
    fprintf(stdout, "maximum nr of vertex nodes, MAXVERS = %d\n", MAXVERS);
    fprintf(stdout, "maximum nr of middle nodes, MAXNODS = %d\n", MAXNODS);
    fprintf(stdout, "nr of init mesh elements,   NRELIS  = %d\n", NRELIS);
    fprintf(stdout, "initial order of approx,    norder  = %d\n", norder);
    fprintf(stdout, "interval length,            XL      = %.2f\n", XL);
    fprintf(stdout, "BC flags,                   ibc1,ibc2 = %d %d\n", ibc1, ibc2);
    fprintf(stdout, "number of eqns to solve     NREQNS  = %d\n", NREQNS);

    fprintf(NOUT, "meshgen:\n");
    fprintf(NOUT, "maximum nr of vertex nodes, MAXVERS = %d\n", MAXVERS);
    fprintf(NOUT, "maximum nr of middle nodes, MAXNODS = %d\n", MAXNODS);
    fprintf(NOUT, "nr of init mesh elements,   NRELIS  = %d\n", NRELIS);
    fprintf(NOUT, "initial order of approx,    norder  = %d\n", norder);
    fprintf(NOUT, "interval length,            XL      = %.2f\n", XL);
    fprintf(NOUT, "BC flags,                   ibc1,ibc2 = %d %d\n", ibc1, ibc2);
    fprintf(NOUT, "number of eqns to solve     NREQNS  = %d\n", NREQNS);

    // Initiate the data structure parameters
    NRELES = NRELIS;
    NRVERS = NRELIS + 1;
    NRNODS = NRELIS;
    NRDOFS = norder * NRELIS + 1;

    // Initiate pointers
    //NPVERS = NRVERS + 1;
    //NPNODS = NRNODS + 1;

    // Allocate memory for the data structure arrays
    allocds();

    // Link free entries in data structure arrays
    for (nod = NRVERS + 1; nod <= MAXVERS-1; nod++) {
        NVERS[nod-1].father = nod + 1;
        // the '-10' label indicates that the node is not in use
        NVERS[nod-1].bcond = -10;
    }
    NVERS[MAXVERS-1].father = 0;
    NVERS[MAXVERS-1].bcond = -10;
    atomic_store(&NPVERS, NRVERS + 1);

    for (nod = NRNODS + 1; nod <= MAXNODS-1; nod++) {
        NODES[nod-1].father = nod + 1;
    }
    NODES[MAXNODS-1].father = 0;
    atomic_store(&NPNODS, NRNODS + 1);

    // Generate element data
    for (nel = 1; nel <= NRELIS; nel++) {
        // Connectivities
        ELEMS[nel-1].nodes[0] = nel;
        ELEMS[nel-1].nodes[1] = nel + 1;
        ELEMS[nel-1].nodes[2] = nel;
        if (nel == 1) {
            ELEMS[nel-1].neig[0] = 0;
        } else {
            ELEMS[nel-1].neig[0] = nel - 1;
        }
        if (nel == NRELES) {
            ELEMS[nel-1].neig[1] = 0;
        } else {
            ELEMS[nel-1].neig[1] = nel + 1;
        }
    }

    // Initial mesh is assumed to be uniform
    dx = XL / NRELIS;

    // Generate vertex nodes data
    for (nod = 1; nod <= NRVERS; nod++) {
        // Set up the coordinate
        NVERS[nod-1].coord = (nod - 1) * dx;

        // Initiate dof with zeros
        for (int i = 1; i <= MAXEQNS; i++) {
            NVERS[nod-1].zdofs[i-1] = ZERO;
        }

        // Set up the BC flag
        if (nod == 1) {
            NVERS[nod-1].bcond = ibc1;
        } else if (nod == NRELIS + 1) {
            NVERS[nod-1].bcond = ibc2;
        } else {
            NVERS[nod-1].bcond = 0;
        }

        // Father points to the right initial mesh element number
        NVERS[nod-1].father = -nod;
    }

    // Generate middle nodes data
    for (nod = 1; nod <= NRNODS; nod++) {
        NODES[nod-1].order = norder;

        // Father points to the initial mesh element number
        NODES[nod-1].father = -nod;
        for (int i = 1; i <= 3; i++) {
            NODES[nod-1].sons[i-1] = 0;
        }

        // Allocate memory for the dof
        ndof = norder - 1;
        if (ndof > 0) {
            NODES[nod-1].zdofs = (double **)malloc(MAXEQNS * sizeof(double *));
            for (int i = 1; i <= MAXEQNS; i++) {
                NODES[nod-1].zdofs[i-1] = (double *)malloc(ndof * sizeof(double));
                for (int j = 1; j <= ndof; j++) {
                    NODES[nod-1].zdofs[i-1][j-1] = ZERO;
                }
            }
        }
    }
}