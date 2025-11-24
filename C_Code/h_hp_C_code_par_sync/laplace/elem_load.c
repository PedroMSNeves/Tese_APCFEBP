#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <omp.h>
#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../datstrs/findap.h"
#include "../datstrs/nodcor.h"
#include "../constr_util/history.h"
#include "load_contr.h"
#include "../utilities/pause.h"

#include "elem_load.h"

// Normal element treatment
void elem_load_extra_mem(int Mdle, double Zbload[NPMAX + 1], int* verts) {
    // Explanation of local variables
    //norder   - order of approximation for the element
    //xsub     - master element coordinates of subelements vertices
    //zdbload  - corresponding load vector contributions
    //xnod     - geometry dof
    //zdof     - solution dof
    const int MAXLIST = 10000;
    int iprint;
    int norder, nrdof, nrsubel, k, j;
    double xsub[MAXLIST][2], zdbload[MAXLIST][NPMAX + 1], dlength[MAXLIST];
    double xnod[2], zbload_new[NPMAX + 1];
    double valmax, erradm, err_diff;
    //int id = omp_get_thread_num();
    //TREE* tree;
    /*if (Mdle == 9) {
        iprint = 0;
    } else {
        iprint = 0;
    }*/
    #ifdef DEBUG
    if (iprint == 1) {
        printf("elem_load: Mdle = %d\n", Mdle);
    }
    #endif
    // Determine order of approximation
    findap(Mdle, &norder);

    // Number of dof
    nrdof = norder + 1;

    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    /*for(int i = 0; i < 3; i++) {
        Tree[id]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id]);*/

    // Determine nodes coordinates
    //nodcor(Mdle, xnod, Tree[id]);
    nodcor_extra_mem(xnod, verts);

    //free(tree);
    //tree = NULL;
    // Initiate the number of subelements for integration
    nrsubel = 1;
    xsub[0][0] = 0.0;
    xsub[0][1] = 1.0;
    // Compute the load vector for the element
    load_contr(norder, xnod, xsub[0], zdbload[0], dlength);
    // Initiate the load vector
    for (k = 1; k <= nrdof; k++) {
        Zbload[k-1] = zdbload[0][k-1];
    }

    // Initiate the admissible error
    valmax = 0.0;
    for (k = 1; k <= nrdof; k++) {
        valmax = fmax(valmax, fabs(zdbload[0][k-1]));
    }
    erradm = fmax(valmax * 1.0e-3, 1.0e-12);

    // Loop through subelements
    while (nrsubel > 0) {
        // Refine the subelement into two smaller subelements
        if (nrsubel + 2 > MAXLIST) {
            #ifdef DEBUG
                printf("elem_load: INCREASE maxlist %lf %lf\n", xnod[0], xnod[1]);
            #endif
            return;
        }
        k = nrsubel+1;
        xsub[k-1][0] = xsub[0][0];
        xsub[k-1][1] = (xsub[0][0] + xsub[0][1]) / 2.0;
        load_contr(norder, xnod, xsub[k-1], zdbload[k-1], &dlength[k-1]);
        k = nrsubel + 2;
        xsub[k-1][0] = (xsub[0][0] + xsub[0][1]) / 2.0;
        xsub[k-1][1] = xsub[0][1];
        load_contr(norder, xnod, xsub[k-1], zdbload[k-1], &dlength[k-1]);
        // Compute the new value of the load vector
        for (k = 1; k <= nrdof; k++) {
            zbload_new[k-1] = ZERO;
        }
        for (k = 1; k <= 2; k++) {
            for (j = 1; j <= nrdof; j++) {
                zbload_new[j-1] += zdbload[nrsubel + k-1][j-1];
            }
        }

        // Compute the max difference between the old and new vectors
        err_diff = 0.0;
        for (j = 1; j <= nrdof; j++) {
            err_diff = fmax(err_diff, fabs(zdbload[0][j-1] - zbload_new[j-1]));
        }
        #ifdef DEBUG
        if (iprint == 1) {
            printf("elem_load: xsub, err_diff = %12.5e %12.5e %12.5e\n", xsub[0][0], xsub[0][1], err_diff);
            for (k = 0; k < nrdof; k++) {
                printf("OLD LOAD = %12.5e\n", zdbload[0][k]);
                printf("NEW LOAD = %12.5e\n", zbload_new[k]);
            }
        }
        #endif
        // If the error tolerance has been met
        if (err_diff <= erradm * dlength[0]) {
            nrsubel--;
            erradm -= (erradm * dlength[0] - err_diff);
        } else {
            nrsubel++;
        }

        // Replace the old contribution with the new contribution
        for (j = 1; j <= nrdof; j++) {
            Zbload[j-1] = Zbload[j-1] + zbload_new[j-1] - zdbload[0][j-1];
        }

        // Restack the subelement data
        for (j = 1; j <= nrsubel; j++) {
            xsub[j-1][0] = xsub[j][0];
            xsub[j-1][1] = xsub[j][1];
            for (k = 1; k <= nrdof; k++) {
                zdbload[j-1][k-1] = zdbload[j][k-1];
            }
            dlength[j-1] = dlength[j];
        }
    }
}
// For singularities
void elem_load_extra_mem_sing(int Mdle, double Zbload[NPMAX + 1], int* verts) {
    // Explanation of local variables
    //norder   - order of approximation for the element
    //xsub     - master element coordinates of subelements vertices
    //zdbload  - corresponding load vector contributions
    //xnod     - geometry dof
    //zdof     - solution dof
    const int MAXLIST = 200;
    int iprint;
    int norder, nrdof, nrsubel, k, j;
    double xsub[MAXLIST][2], zdbload[MAXLIST][NPMAX + 1], dlength[MAXLIST];
    double xnod[2], zbload_new[NPMAX + 1];
    double valmax, erradm, err_diff;
    //int id = omp_get_thread_num();
    //TREE* tree;
    /*if (Mdle == 9) {
        iprint = 0;
    } else {
        iprint = 0;
    }*/
    #ifdef DEBUG
    if (iprint == 1) {
        printf("elem_load: Mdle = %d\n", Mdle);
    }
    #endif
    // Determine order of approximation
    findap(Mdle, &norder);

    // Number of dof
    nrdof = norder + 1;

    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    /*for(int i = 0; i < 3; i++) {
        Tree[id]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id]);*/

    // Determine nodes coordinates
    //nodcor(Mdle, xnod, Tree[id]);
    nodcor_extra_mem(xnod, verts);

    //free(tree);
    //tree = NULL;
    // Initiate the number of subelements for integration
    nrsubel = 1;
    xsub[0][0] = 0.0;
    xsub[0][1] = 1.0;
    // Compute the load vector for the element
    load_contr(norder, xnod, xsub[0], zdbload[0], dlength);
    // Initiate the load vector
    for (k = 1; k <= nrdof; k++) {
        Zbload[k-1] = zdbload[0][k-1];
    }

    // Initiate the admissible error
    valmax = 0.0;
    for (k = 1; k <= nrdof; k++) {
        valmax = fmax(valmax, fabs(zdbload[0][k-1]));
    }
    erradm = fmax(valmax * 1.0e-3, 1.0e-12);

    // Loop through subelements
    while (nrsubel > 0) {
        // Refine the subelement into two smaller subelements
        if (nrsubel + 2 > MAXLIST) {
            #ifdef DEBUG
                printf("elem_load: INCREASE maxlist\n");
            #endif
            return;
        }
        k = nrsubel+1;
        xsub[k-1][0] = xsub[0][0];
        xsub[k-1][1] = (xsub[0][0] + xsub[0][1]) / 2.0;
        load_contr(norder, xnod, xsub[k-1], zdbload[k-1], &dlength[k-1]);
        k = nrsubel + 2;
        xsub[k-1][0] = (xsub[0][0] + xsub[0][1]) / 2.0;
        xsub[k-1][1] = xsub[0][1];
        load_contr(norder, xnod, xsub[k-1], zdbload[k-1], &dlength[k-1]);
        // Compute the new value of the load vector
        for (k = 1; k <= nrdof; k++) {
            zbload_new[k-1] = ZERO;
        }
        for (k = 1; k <= 2; k++) {
            for (j = 1; j <= nrdof; j++) {
                zbload_new[j-1] += zdbload[nrsubel + k-1][j-1];
            }
        }

        // Compute the max difference between the old and new vectors
        err_diff = 0.0;
        for (j = 1; j <= nrdof; j++) {
            err_diff = fmax(err_diff, fabs(zdbload[0][j-1] - zbload_new[j-1]));
        }
        #ifdef DEBUG
        if (iprint == 1) {
            printf("elem_load: xsub, err_diff = %12.5e %12.5e %12.5e\n", xsub[0][0], xsub[0][1], err_diff);
            for (k = 0; k < nrdof; k++) {
                printf("OLD LOAD = %12.5e\n", zdbload[0][k]);
                printf("NEW LOAD = %12.5e\n", zbload_new[k]);
            }
        }
        #endif
        // If the error tolerance has been met
        if (err_diff <= erradm * dlength[0]) {
            nrsubel--;
            erradm -= (erradm * dlength[0] - err_diff);
        } else {
            nrsubel++;
        }

        // Replace the old contribution with the new contribution
        for (j = 1; j <= nrdof; j++) {
            Zbload[j-1] = Zbload[j-1] + zbload_new[j-1] - zdbload[0][j-1];
        }

        // Restack the subelement data
        for (j = 1; j <= nrsubel; j++) {
            xsub[j-1][0] = xsub[j][0];
            xsub[j-1][1] = xsub[j][1];
            for (k = 1; k <= nrdof; k++) {
                zdbload[j-1][k-1] = zdbload[j][k-1];
            }
            dlength[j-1] = dlength[j];
        }
    }
}

void elem_load(int Mdle, double Zbload[NPMAX + 1]) {
    // Explanation of local variables
    //norder   - order of approximation for the element
    //xsub     - master element coordinates of subelements vertices
    //zdbload  - corresponding load vector contributions
    //xnod     - geometry dof
    //zdof     - solution dof
    const int MAXLIST = 200;
    int iprint;
    int norder, nrdof, nrsubel, k, j;
    double xsub[MAXLIST][2], zdbload[MAXLIST][NPMAX + 1], dlength[MAXLIST];
    double xnod[2], zbload_new[NPMAX + 1];
    double valmax, erradm, err_diff;
    int id = omp_get_thread_num();
    //TREE* tree;
    /*if (Mdle == 9) {
        iprint = 0;
    } else {
        iprint = 0;
    }*/
    #ifdef DEBUG
    if (iprint == 1) {
        printf("elem_load: Mdle = %d\n", Mdle);
    }
    #endif
    // Determine order of approximation
    findap(Mdle, &norder);

    // Number of dof
    nrdof = norder + 1;

    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree[id]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id]);

    // Determine nodes coordinates
    nodcor(Mdle, xnod, Tree[id]);

    //free(tree);
    //tree = NULL;
    // Initiate the number of subelements for integration
    nrsubel = 1;
    xsub[0][0] = 0.0;
    xsub[0][1] = 1.0;
    // Compute the load vector for the element
    load_contr(norder, xnod, xsub[0], zdbload[0], dlength);
    // Initiate the load vector
    for (k = 1; k <= nrdof; k++) {
        Zbload[k-1] = zdbload[0][k-1];
    }

    // Initiate the admissible error
    valmax = 0.0;
    for (k = 1; k <= nrdof; k++) {
        valmax = fmax(valmax, fabs(zdbload[0][k-1]));
    }
    erradm = fmax(valmax * 1.0e-3, 1.0e-12);

    // Loop through subelements
    while (nrsubel > 0) {
        // Refine the subelement into two smaller subelements
        if (nrsubel + 2 > MAXLIST) {
            printf("elem_load: INCREASE maxlist\n");
            return;
        }
        k = nrsubel+1;
        xsub[k-1][0] = xsub[0][0];
        xsub[k-1][1] = (xsub[0][0] + xsub[0][1]) / 2.0;
        load_contr(norder, xnod, xsub[k-1], zdbload[k-1], &dlength[k-1]);
        k = nrsubel + 2;
        xsub[k-1][0] = (xsub[0][0] + xsub[0][1]) / 2.0;
        xsub[k-1][1] = xsub[0][1];
        load_contr(norder, xnod, xsub[k-1], zdbload[k-1], &dlength[k-1]);
        // Compute the new value of the load vector
        for (k = 1; k <= nrdof; k++) {
            zbload_new[k-1] = ZERO;
        }
        for (k = 1; k <= 2; k++) {
            for (j = 1; j <= nrdof; j++) {
                zbload_new[j-1] += zdbload[nrsubel + k-1][j-1];
            }
        }

        // Compute the max difference between the old and new vectors
        err_diff = 0.0;
        for (j = 1; j <= nrdof; j++) {
            err_diff = fmax(err_diff, fabs(zdbload[0][j-1] - zbload_new[j-1]));
        }
        #ifdef DEBUG
        if (iprint == 1) {
            printf("elem_load: xsub, err_diff = %12.5e %12.5e %12.5e\n", xsub[0][0], xsub[0][1], err_diff);
            for (k = 0; k < nrdof; k++) {
                printf("OLD LOAD = %12.5e\n", zdbload[0][k]);
                printf("NEW LOAD = %12.5e\n", zbload_new[k]);
            }
        }
        #endif
        // If the error tolerance has been met
        if (err_diff <= erradm * dlength[0]) {
            nrsubel--;
            erradm -= (erradm * dlength[0] - err_diff);
        } else {
            nrsubel++;
        }

        // Replace the old contribution with the new contribution
        for (j = 1; j <= nrdof; j++) {
            Zbload[j-1] = Zbload[j-1] + zbload_new[j-1] - zdbload[0][j-1];
        }

        // Restack the subelement data
        for (j = 1; j <= nrsubel; j++) {
            xsub[j-1][0] = xsub[j][0];
            xsub[j-1][1] = xsub[j][1];
            for (k = 1; k <= nrdof; k++) {
                zdbload[j-1][k-1] = zdbload[j][k-1];
            }
            dlength[j-1] = dlength[j];
        }
    }
}