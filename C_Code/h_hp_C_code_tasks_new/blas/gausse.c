#include <stdio.h>
#include "../commons/syscom.h"
#include "tri.h"
#include "rhsub.h"

#include "gausse.h"

void gausse(double **Gk, int Igk, double *Gf, double *U, int N) {
    // Call the tri function to perform Gaussian elimination without pivoting
    tri(Gk, Igk, N);
    
    // Call the rhsub function to solve the system
    rhsub(Gk, U, Gf, Igk, N);
}