#include <stdio.h>
#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "opfil.h"

void opfil(void) {

    NIN = fopen("files/input", "r");
    if (NIN == NULL) {
        perror("Error opening input file");
        return;
    }

    NOUT = fopen("files/output", "w");
    if (NOUT == NULL) {
        perror("Error opening output file");
        fclose(NIN);
        return;
    }

    NCONTR = fopen("files/control", "r");
    if (NCONTR == NULL) {
        perror("Error opening control file");
        fclose(NIN);
        fclose(NOUT);
        return;
    }

    NRESULT = fopen("files/result", "w");
    if (NRESULT == NULL) {
        perror("Error opening result file");
        fclose(NIN);
        fclose(NOUT);
        fclose(NCONTR);
        return;
    }
}