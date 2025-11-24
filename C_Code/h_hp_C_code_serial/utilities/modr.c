#include "modr.h"

int modr(int i, int j) {
    return i - (i / j) * j;
}