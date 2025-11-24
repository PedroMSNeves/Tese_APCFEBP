#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../module/tree.h"
#include "../module/data_structure1D.h"
#include "../module/frsolmod.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "../frontsol/commons/surfsc1.h"
#include "../frontsol/commons/surfsc2.h"

#include "../frontsol/surfsp.h"
#include "../frontsol/surfss.h"

#include "../datstrs/nelcon.h"
#include "../datstrs/findap.h"

#include "../constr_util/history.h"
#include "../utilities/pause.h"

#include "solve1.h"

void solve1() {
    int iprint = 0;
    TREE* tree;
    if (iprint == 1) {
        printf("solve1: NRELES = %d\n", NRELES);
        pause();
    }

    int nrnick = 0, mdle = 0;
    MAXDOF = 0;
    for (int iel = 1; iel <= NRELES; iel++) {
        int norder, nrdof;
        nelcon(mdle, &mdle);
        findap(mdle, &norder);
        nrdof = norder + 1;

        nrnick += 2;
        if (norder > 1) nrnick += 1;

        if (nrdof > MAXDOF) MAXDOF = nrdof;
    }

    if (iprint == 1) {
        printf("solve1: MAXDOF = %d\n", MAXDOF);
    }

    IN = (int *)malloc(NRELES * sizeof(int));
    IAWORK = (int *)malloc((2 * nrnick + 3 * MAXDOF) * sizeof(int));
    for (int i = 1; i <= NRELES; i++) {
        IN[i-1] = 0;
    }
    for (int i = 1; i <= 2 * nrnick + 3 * MAXDOF; i++) {
        IAWORK[i-1] = 0;
    }
    if (IN == NULL || IAWORK == NULL) {
        printf("solve1: IN OR IAWORK NOT ALLOCATED\n");
        exit(1);
    }

    int kel = 0, kk = 0;
    mdle = 0;
    tree = (TREE *)malloc(sizeof(TREE));
    for (int iel = 1; iel <= NRELES; iel++) {
        int norder, nod1[2], nod2, inick;
        nelcon(mdle, &mdle);
        history(mdle,tree);
        nod1[0] = tree->ELEM_NODES[0];
        nod1[1] = tree->ELEM_NODES[1];
        nod2 = tree->ELEM_NODES[2];
        norder = NODES[nod2-1].order;

        kel += 1;

        inick = 0;

        for (int i = 1; i <= 2; i++) {
            inick += 1;
            kk += 1;
            IAWORK[kk - 1] = nod1[i-1] * 1000 + 1;
        }

        if (norder > 1) {
            inick += 1;
            kk += 1;
            IAWORK[kk - 1] = (MAXVERS + nod2) * 1000 + norder - 1;
        }

        IN[kel - 1] = inick;
    }
    free(tree); 
    tree = NULL;
    if (iprint == 1) {
        printf("solve1:..............................\n");
        kk = 0;
        mdle = 0;
        for (int iel = 1; iel <= NRELES; iel++) {
            nelcon(mdle, &mdle);
            printf("mdle,IN(mdle) = %d,%d\n", mdle, IN[mdle - 1]);
            printf("nicknames = .......\n");
            for (int i = 1; i <= IN[mdle - 1]; i++) {
                kk += 1;
                printf("i,nick(i) = %d,%d\n", i, IAWORK[kk - 1]);
            }
            pause();
        }
    }

    NFSOUT = 0;
    ISYM = 2;
    IRESOL = 0;
    NRHS = 1;
    //NTAPEB = 0;
    //NTAPEU = 21;
    //NTAPEL = 0;
    MA = MFRSOL;
    IWRT = 0;
    IASSEM = 1;
    IPRSTR = 0;
    IPRPIV = 0;
    IPRDES = 0;
    IERR = 0;
    IPFSLF = 0;
    IPFSLE = 0;
    IPFSXX = 0;
    IPFSBK = 0;
    NICMUL = 1000;
    //NUMEL = NRELES;
    NUMELM = NRELES;

    NPDESV = 1;
    IDESVE = (int *)malloc(nrnick * sizeof(int));
    NDESVE = (int **)malloc(2 * sizeof(int *));
    for (int i = 1; i <= 2; i++) {
        NDESVE[i-1] = (int *)malloc(NRELES * sizeof(int));
    }

    if (IDESVE == NULL || NDESVE == NULL) {
        printf("solve1: IDESVE or NDESVE NOT allocated\n");
        exit(1);
    }

    MA = 2 * nrnick + 3 * MAXDOF;
    int ms, mu, mr;
    if (iprint == 1) printf("solve1: CALLING PREFRONT\n");
    surfsp(IN, IAWORK, &ms, &mu, &mr);
    if (IERR == 1) exit(1);

    free(IN);
    free(IAWORK);
    IN = NULL;
    IAWORK = NULL;

    if (IN != NULL || IAWORK != NULL) {
        printf("solve1:IN or IAWORK NOT deallocateded");
        exit(1);
    }

    ZBLOC = (double *)malloc(MAXDOF * sizeof(double));
    ZALOC = (double **)malloc(MAXDOF * sizeof(double *));
    for (int i = 1; i <= MAXDOF; i++) {
        ZALOC[i-1] = (double *)malloc(MAXDOF * sizeof(double));
    }

    if (ZBLOC == NULL || ZALOC == NULL) {
        printf("solve1: ZALOC or ZBLOC NOT allocated\n");
        exit(1);
    }

    if (ISYM == 1 || ISYM == 4) {
        if (ms + mr > MFRSOL) {
            printf("solve1: MFRSOL TOO SMALL %d,%d,%d\n", MA, MA, MFRSOL);
            exit(1);
        }
    } else {
        if (mu + mr > MFRSOL) {
            printf("solve1: MFRSOL TOO SMALL %d,%d,%d\n", MA, MA, MFRSOL);
            exit(1);
        }
    }

    ZWORKFRS = (double *)malloc(MFRSOL * sizeof(double));
    if (ZWORKFRS == NULL) {
        printf("solve1: ZWORKFRS NOT ALLOCATED\n");
        exit(1);
    }

    MA = MFRSOL;
    for (int i = 1; i <= MFRSOL; i++) {
        ZWORKFRS[i-1] = ZERO;
    }

    if (iprint == 1) printf("solve1: CALLING FRONTAL SOLVER\n");
    surfss(ZWORKFRS);
    if (IERR != 0) {
        printf("ERROR IN SURFSS\n");
        exit(1);
    } else {
        if (iprint == 1) {
            printf("solve1: SURFSS COMPLETED\n");
        }
    }

    free(ZWORKFRS);
    free(ZBLOC);
    ZWORKFRS = NULL;
    ZBLOC = NULL;
    for (int i = 1; i <= MAXDOF; i++) {
        free(ZALOC[i-1]);
    }
    free(ZALOC);
    ZALOC = NULL;
    free(IDESVE);
    IDESVE = NULL;
    for (int i = 1; i <= 2; i++) {
        free(NDESVE[i-1]);
    }
    free(NDESVE);
    NDESVE = NULL;
    if (ZWORKFRS != NULL || ZBLOC != NULL || ZALOC != NULL || IDESVE != NULL || NDESVE != NULL) {
        printf("solve1: sth NOT deallocated\n");
        exit(1);
    }

    return;
}