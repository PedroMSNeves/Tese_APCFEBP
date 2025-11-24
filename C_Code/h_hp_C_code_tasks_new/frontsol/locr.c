#include <stdlib.h> // For abs function
#include "../commons/syscom.h"
#include "commons/surfsc2.h"

#include "locr.h"

int locr(int Nrh, int Iin) {
    int ii = abs(Iin);
    return (Nrh - 1) * MFW + ii;
}