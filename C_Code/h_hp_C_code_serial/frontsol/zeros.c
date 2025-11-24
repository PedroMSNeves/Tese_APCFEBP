#include <stddef.h>
#include "../commons/syscom.h"
#include "commons/surfsc2.h"

#include "zeros.h"

void zeros(double* Flhs) {
    const double dzero = 0.0;

    // If the new frontwidth is equal to the old frontwidth, there is nothing to zero
    if (NFW == LFW) return;

    // Set the zeroing bounds
    int mi = (LFW * (LFW + 1)) / 2 + 1;
    int mj = (NFW * (NFW + 1)) / 2;

    // Zero out the elements in the range [mi, mj]
    for (int i = mi; i <= mj; i++) {
        Flhs[i - 1] = dzero;
    }
}
