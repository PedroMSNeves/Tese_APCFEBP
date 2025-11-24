#ifndef FRSOLMOD_H
#define FRSOLMOD_H

//#include <complex.h>

// Global variables
int *IN;           // Nicknames and working space for the prefront
int *IAWORK;       // Working space for the prefront

// Destination vectors and pointer
int *IDESVE;       // Destination vectors
int **NDESVE;      // Pointer to destination vectors
int NPDESV;        // Pointer

// Element local load vector and stiffness matrix
double *ZBLOC;           // Local load vector (double precision)
double **ZALOC;          // Stiffness matrix (double precision)
int MAXDOF;              // Maximum degrees of freedom

// Space reserved for frontal solver
#define MFRSOL 100000
double *ZWORKFRS;         // Working space for frontal solver (double precision)

#endif // FRSOLMOD_H