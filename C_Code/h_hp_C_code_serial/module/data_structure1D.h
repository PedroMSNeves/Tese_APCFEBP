#ifndef DATA_STRUCTURE1D_H
#define DATA_STRUCTURE1D_H

//#include <complex.h>

// Constants
#define MAXEQNS 2

// Global variables
extern int NRELIS; // Number of elements in the initial mesh
extern int NRELES; // Number of active elements
extern int NRVERS; // Number of vertex nodes
extern int NRNODS; // Number of middle nodes
extern int NREQNS; // Number of equations to solve
extern int NRDOFS; // Total number of active dof

extern int MAXVERS; // Maximum number of vertex nodes
extern int MAXNODS; // Maximum number of middle nodes

extern int NPVERS; // Pointer to the next free entry in VERTS(:)
extern int NPNODS; // Pointer to the next free entry in NODES(:)

// Structure definitions
typedef struct {
    int nodes[3]; // Nodal connectivities for the element
    int neig[2];  // Element neighbors
} element;

typedef struct {
    int bcond;    // Boundary condition flag
    int father;   // Father of the node
    int geom_interf; // Geometric interface (used in the solver)
    double coord; // Node coordinate
    double zdofs[MAXEQNS]; // Solution dof (double precision)
} vertex;

typedef struct {
    int order;    // Order of the node
    int father;   // Father of the node
    int geom_interf; // Geometric interface (used in the solver)
    int sons[3];  // Sons of the node
    double **zdofs; // Solution dof (double precision, pointer)
} node;

// Data structure arrays
extern vertex *NVERS;  // Array of vertex structures
extern node *NODES;    // Array of node structures
extern element *ELEMS; // Array of element structures

#endif // DATA_STRUCTURE1D_H