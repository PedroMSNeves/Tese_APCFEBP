#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../commons/syscom.h"
#include "../commons/cpmax.h"
#include "../commons/crrr.h"

#include "element_ext.h"	

void element_ext(int Nord, double Extend[2*NPMAX+1][NPMAX+1]) {
    int na[5], nap[3];
    //int iprint = 0;

    // Location of first dof for refined and unrefined elements
    na[0] = 0; na[1] = 1; na[2] = 2; na[3] = 2 + Nord - 1; na[4] = 2 * Nord;
    nap[0] = 0; nap[1] = 1; nap[2] = 2;

    // Initiate the extension matrix
    for (int i = 1; i <= 2*NPMAX+1; i++) {
        for (int j = 1; j <= NPMAX+1; j++) {
            Extend[i-1][j-1] = 0.0;
        }
    }

    // First parent vertex node
    Extend[na[0]][nap[0]] = 1.0;
    Extend[na[4]][nap[0]] = 0.5;

    // Second parent vertex node
    Extend[na[1]][nap[1]] = 1.0;
    Extend[na[4]][nap[1]] = 0.5;

    // Parent middle node
    for (int jp = 1; jp <= Nord - 1; jp++) {
        // Vertex node
        for (int j = 1; j <= 1; j++) {
            Extend[na[4] + j-1][nap[2] + jp-1] = RRR[2][jp-1][0][j-1];
        }

        // Left mid-edge node
        for (int j = 1; j <= Nord - 1; j++) {
            Extend[na[2] + j-1][nap[2] + jp-1] = RRR[2][jp-1][1][j-1];
        }

        // Right mid-edge node
        for (int j = 1; j <= Nord - 1; j++) {
            Extend[na[3] + j-1][nap[2] + jp-1] = RRR[2][jp-1][2][j-1];
        }
    }
}