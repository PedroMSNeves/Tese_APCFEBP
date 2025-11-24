#include <stdio.h>
#include "../module/control.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../utilities/pause.h"
#include "../utilities/discard_line.h"

#include "read_control.h"

void read_control() {
    // Read in control parameters
    fscanf(NCONTR, "%d", &SHAPE_FLAG);
    switch (SHAPE_FLAG) {
        case 1:
            printf("read_control: PEANO SHAPE FUNCTIONS USED\n");
            break;
        case 2:
            printf("read_control: LEGENDRE POLYNOMIALS USED\n");
            break;
        default:
            printf("read_control: UNKNOWN SHAPE FLAG\n");
            break;
    }
    discard_line(NCONTR); // Probably not needed
    fscanf(NCONTR, "%d", &NEXACT);
    switch (NEXACT) {
        case 0:
            printf("read_control: EXACT SOLUTION UNKNOWN\n");
            break;
        case 1:
            printf("read_control: EXACT SOLUTION KNOWN\n");
            break;
        default:
            printf("read_control: UNKNOWN EXACT FLAG\n");
            break;
    }
    discard_line(NCONTR); // Probably not needed
    fscanf(NCONTR, "%d", &INT_FLAG);
    switch (INT_FLAG) {
        case 0:
            printf("read_control: NO ADAPTIVE INTEGRATION USED\n");
            break;
        case 1:
            printf("read_control: ADAPTIVE INTEGRATION USED\n");
            break;
        default:
            printf("read_control: UNKNOWN INTEGRATION FLAG\n");
            break;
    }
    discard_line(NCONTR); // Probably not needed
    pause();
}