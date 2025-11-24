#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <omp.h>

#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../datstrs/findap.h"
#include "../datstrs/nodcor.h"
#include "../datstrs/solelm.h"
#include "../constr_util/history.h"
#include "error_contr.h"
#include "../utilities/pause.h"

#include "elem_error.h"

void elem_error(int Mdle, double *Error, double *Rnorm) {
    const int MAXLIST = 200;
    int norder, nrsubel, k, j, iprint = 0;
    double xsub[MAXLIST][2], derror[MAXLIST], dnorm[MAXLIST], dlength[MAXLIST];
    double xnod[2], zdof[MAXEQNS][NPMAX+1];
    double erradm, errnew, rnormnew, err_diff;
    int id = omp_get_thread_num();
    //TREE* tree;

    /*if (Mdle == 9) {
        iprint = 0;
    } else {
        iprint = 0;
    }*/
    #ifdef DEBUG
    if (iprint == 1) {
        printf("elem_error: Mdle = %d\n", Mdle);
    }
    #endif
    // Determine order of approximation
    findap(Mdle, &norder);

    //tree = (TREE *)malloc(sizeof(TREE));

    // Determine nodal connectivities
    for(int i = 0; i < 3; i++) {
        Tree[id]->ELEM_NODES[i] = 0;
    }
    history(Mdle, Tree[id]);

    // Determine nodes coordinates
    nodcor(Mdle, xnod, Tree[id]);

    // Determine element dof
    solelm(Mdle, zdof, Tree[id]);
    //free(tree);
    //tree = NULL;
    // Initiate the number of subelements for integration
    nrsubel = 1;
    xsub[0][0] = 0.0;
    xsub[0][1] = 1.0;
    // Compute the error for the element
    error_contr(norder, xnod, zdof, xsub[0], &derror[0], &dnorm[0], &dlength[0]);

    // Initiate error and norm
    *Error = derror[0];
    *Rnorm = dnorm[0];

    // Initiate the admissible error
    erradm = fmax(dnorm[0] * 0.00005, 1.0e-15);

    // Loop through subelements
    while (nrsubel > 0) {
        // Refine the subelement into two smaller subelements and compute the corresponding errors
        if (nrsubel + 2 > MAXLIST) {
            #ifdef DEBUG
                printf("elem_error: INCREASE maxlist\n");
            #endif
            return;
        }
        k = nrsubel+1;
        xsub[k-1][0] = xsub[0][0];
        xsub[k-1][1] = (xsub[0][0] + xsub[0][1]) / 2.0;
        error_contr(norder, xnod, zdof, xsub[k-1], &derror[k-1], &dnorm[k-1], &dlength[k-1]);
        k = nrsubel+2;
        xsub[k-1][0] = (xsub[0][0] + xsub[0][1]) / 2.0;
        xsub[k-1][1] = xsub[0][1];
        error_contr(norder, xnod, zdof, xsub[k-1], &derror[k-1], &dnorm[k-1], &dlength[k-1]);

        // Compute the difference in the integration errors
        errnew = 0.0;
        rnormnew = 0.0;
        for (k = 1; k <= 2; k++) {
            errnew += derror[nrsubel + k-1];
            rnormnew += dnorm[nrsubel + k-1];
        }
        err_diff = fabs(derror[0] - errnew);
        if (iprint == 1) {
            printf("elem_error: xsub = %12.5e %12.5e\n", xsub[0][0], xsub[0][1]);
            printf("            old,new error,erradm,dlength = %12.5e %12.5e %12.5e %8.3f\n", derror[0], errnew, erradm, dlength[0]);
            printf("            old, new norms = %12.5e %12.5e\n", dnorm[0], rnormnew);
            pause();
        }

        // If the error tolerance has been met
        if (err_diff <= erradm * dlength[0]) {
            nrsubel--;

            // Relax the error tolerance constant
            erradm = erradm - (erradm * dlength[0] - err_diff);
        } else {
            nrsubel++;
        }

        // Replace the old contributions with the new ones
        *Error = *Error + errnew - derror[0];
        *Rnorm = *Rnorm + rnormnew - dnorm[0];

        // Restack the subelement data
        for (j = 1; j <= nrsubel; j++) {
            xsub[j-1][0] = xsub[j][0];
            xsub[j-1][1] = xsub[j][1];
            derror[j-1] = derror[j];
            dnorm[j-1] = dnorm[j];
            dlength[j-1] = dlength[j];
        }
    }
}