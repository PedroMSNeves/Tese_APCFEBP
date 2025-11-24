#include "data_structure1D.h"

// Constants
#define MAXEQNS 2

// Global variables
int NRELIS; // Number of elements in the initial mesh
int NRELES; // Number of active elements
int NRVERS; // Number of vertex nodes
int NRNODS; // Number of middle nodes
int NREQNS; // Number of equations to solve
int NRDOFS; // Total number of active dof

int MAXVERS; // Maximum number of vertex nodes
int MAXNODS; // Maximum number of middle nodes

//int NPVERS; // Pointer to the next free entry in VERTS(:)
//int NPNODS; // Pointer to the next free entry in NODES(:)

// Data structure arrays
vertex *NVERS;  // Array of vertex structures
node *NODES;    // Array of node structures
element *ELEMS; // Array of element structures