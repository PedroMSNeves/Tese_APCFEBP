#ifndef HP_REFINEMENTS_H
#define HP_REFINEMENTS_H

#include "nr_elem.h"
#include "data_structure1D.h" // for MAXEQNS access

// Define the structure for element_refined
typedef struct {
    int middle_node;        // Middle node
    int order;              // Order
    int vert[2];            // Vertex nodes
    int ref_flag;           // Refinement flag
    int orders[2];          // Orders
    double error;           // Error
    double interp_error;    // Interpolation error
    double rate;            // Rate
    double xnodhp[2][2];    // Node coordinates for hp-refinement
    double ***zusolhp;         // Solution pointer (double precision)
} element_refined;

// Global variables
//extern element_refined *ELEMENTS;       // List of element attributes (dynamically allocated)

#endif // HP_REFINEMENTS_H