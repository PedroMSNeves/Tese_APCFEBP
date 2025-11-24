#include <stddef.h>
#include "../commons/syscom.h"

#include "setzi.h"

void setzi(int *Ia, int N){
    for (int i = 1; i <= N; i++) {
        Ia[i-1] = 0;
    }
}