#ifndef ERROR_ESTIMATION_H
#define ERROR_ESTIMATION_H

// Global variables
int *LIST_EL;           // List of elements (dynamically allocated)
int NRELEM_REF;         // Number of refined elements
double *ELEMENT_ERROR;  // Error estimates for elements (dynamically allocated)
int NERR_FLAG = 0;          // NERR_FLAG = 0 if the module has not been used yet, = 1 otherwise

#endif // ERROR_ESTIMATION_H