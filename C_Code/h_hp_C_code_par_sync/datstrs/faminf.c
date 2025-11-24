#include "../module/data_structure1D.h"
#include "../utilities/locate.h"

#include "faminf.h"

void faminf(int Mdle, int *Nfath, int *Noson) {
    // Get Mdle's father
    *Nfath = NODES[Mdle-1].father;

    // Return if the initial mesh element
    if (*Nfath <= 0) {
        *Noson = 0;
    } else {
        locate(Mdle, NODES[*Nfath-1].sons, 2, Noson);
    }
}