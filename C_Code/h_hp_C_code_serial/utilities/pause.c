#include <stdio.h>

#include "pause.h"

void pause() {
    printf("PAUSE - type anything\n");
    getchar(); // Wait for user input
}