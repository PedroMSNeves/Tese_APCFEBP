#ifndef INTERPOLATION_H
#define INTERPOLATION_H

#include "../commons/cpmax.h" // NPMAX

#define MDOFI (NPMAX + 1)

// Define the interpolation matrices for 1D element
extern double AINTI[NPMAX + 1][NPMAX + 1][2];

#endif // INTERPOLATION_H