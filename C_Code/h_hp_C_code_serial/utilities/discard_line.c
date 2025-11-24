#include <stdio.h>

#include "discard_line.h"

void discard_line(FILE *file) {
    int ch;
    while ((ch = fgetc(file)) != '\n' && ch != EOF);
}