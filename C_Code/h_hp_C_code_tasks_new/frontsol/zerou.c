#include <stddef.h>
#include "../commons/syscom.h"
#include "commons/surfsc2.h"

#include "zerou.h"

void zerou(double* Flhs) {
    const double dzero = 0.0;

    // If the new frontwidth is equal to the old frontwidth, there is nothing to zero
    if (NFW == LFW) return;

    int mi = LFW * NFW + 1;
    int mj = NFW * NFW;
    int mk = LFW * LFW + 1;

    // Zero out the elements in the range [mi, mj]
    for (int i = mi; i <= mj; i++) {
        Flhs[i - 1] = dzero;
    }

    // If LFW is zero, return
    if (LFW == 0) return;

    mj = NFW - LFW;

    // Zero out the elements in the specified ranges
    for (int i = 1; i <= LFW; i++) {
        for (int j = 1; j <= mj; j++) {
            mi = mi - 1;
            Flhs[mi - 1] = dzero;
        }

        for (int j = 1; j <= LFW; j++) {
            mi = mi - 1;
            mk = mk - 1;
            Flhs[mi - 1] = Flhs[mk - 1];
        }
    }
}