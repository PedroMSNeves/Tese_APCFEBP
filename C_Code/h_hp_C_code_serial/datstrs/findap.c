#include "../module/data_structure1D.h"

#include "findap.h"

void findap(int Mdle, int *Norder) {
    // Set the element approximation order equal to the order of the node
    *Norder = NODES[Mdle-1].order;
}
