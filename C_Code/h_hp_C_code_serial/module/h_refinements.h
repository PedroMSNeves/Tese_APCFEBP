#ifndef H_REFINEMENTS_H
#define H_REFINEMENTS_H

#include "nr_elem.h"

// Define the structure for element_h_refined
typedef struct {
    int middle_node;    // Middle node
    double error;       // Error
} element_h_refined;

// Global variables
extern element_h_refined *ELEMENTS_H;     // List of element attributes (dynamically allocated)

#endif // H_REFINEMENTS_H