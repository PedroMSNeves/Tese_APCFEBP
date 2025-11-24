#ifndef CONTROL_H
#define CONTROL_H

/*  ...a flag controling the choice of shape functions
        SHAPE_FLAG = 1  Peano shape functions
                   = 2  Integrated Legendre polynomials*/

// Global variables
extern int SHAPE_FLAG; // Flag controlling the choice of shape functions
extern int NEXACT;     // Flag indicating whether the exact solution is known
extern int INT_FLAG;   // Adaptive integration flag

#endif // CONTROL_H