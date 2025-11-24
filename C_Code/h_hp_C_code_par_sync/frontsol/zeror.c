#include <stddef.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "zeror.h"

void zeror(double* Frhs) {
    const double dzero = 0.0;

    // If the new frontwidth is equal to the old frontwidth, there is nothing to zero
    if (LFW == NFW) return;

    for (int in = 1; in <= NRHS; in++) {
        int ia = (in - 1) * MFW;
        int m = LFW + 1;

        for (int i = m; i <= NFW; i++) {
            Frhs[ia + i - 1] = dzero;
        }
    }
}