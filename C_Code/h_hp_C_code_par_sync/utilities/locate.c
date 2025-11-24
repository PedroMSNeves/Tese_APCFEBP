#include <stddef.h>

#include "locate.h"

void locate(int Nel, const int *List, int Nlist, int *Number) {
    for (int i = 1; i <= Nlist; i++) {
        if (List[i-1] == Nel) {
            *Number = i;
            return;
        }
    }
    *Number = 0; // Element not found
}