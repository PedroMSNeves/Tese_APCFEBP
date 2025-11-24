#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "zecond.h"
#include "zdirio.h"
#include "frwcp.h"
#include "bckwrd.h"

#include "complt.h"

void complt(double *Awrk) {
    int n, ia1, ial, iam, ian, iae, iaf, iab;
    double dt, t0;
    int iful;

    // Call zecond to get the initial time
    zecond(&t0);

    NNEGP = 0;
    NPOSP = 0;
    IERR = 0;

    // Set up the storage cut lengths
    n = NUMELM + MLDEST + 2 * MDOF;

    // Symmetric
    if (ISYM == 1 || ISYM == 4) {
        MELEM = MDOF * (MDOF + 1) / 2 + MDOF * NRHS;
        MKF = MFW * (MFW + 1) / 2;
    } else { // Unsymmetric
        MELEM = MDOF * (MDOF + NRHS);
        MKF = MFW * MFW;
    }

    MFWR = MKF + MFW * NRHS;
    MELEM = IASSEM * MELEM;
    MW = MELEM + MFWR;
    MBUF = MA - MW - n;

    if (MBUF < 1000) {
        printf("COMPLT: TOO LITTLE BUFFER !! MBUF = %d\n", MBUF);
        exit(1);
    }

    // Save the value of MBUF & MW to check against during resolution
    if (ISYM == 3) {
        MBUFSV[0][0] = MBUF;
        MBUFSV[0][1] = MW;
    } else if (ISYM == 4) {
        MBUFSV[1][0] = MBUF;
        MBUFSV[1][1] = MW;
    }

    // Open direct access buffer files
    //zdirio('U', "OPEN", 0, &MBUF, Awrk, &IERR);
    //if (ISYM == 3) zdirio('L', "OPEN", 0, &MBUF, Awrk, &IERR);
    IERR = 10 * IERR;
    if (IERR != 0) return;

    // Debug print
    if (IPRSTR == 1) {
        if (ISYM == 1 || ISYM == 4) {
            fprintf(NFSOUT,"SYMMETRIC FORWARD ELIMINATION\n");
        } else {
            fprintf(NFSOUT,"UNSYMMETRIC FORWARD ELIMINATION\n");
        }
        if (ISYM == 2 || ISYM == 1) fprintf(NFSOUT,"RESOLUTION INACTIVATED\n");
        fprintf(NFSOUT,"OVER HEAD: %d\nELEMENT: %d\nFRONT: %d\nBUFFER: %d\nTOTAL STORAGE: %d\n", n, MELEM, MFWR, MBUF, MA);
    }

    // Check that the buffer workspace is large enough
    if (MBUF < MFW + NRHS) {
        IERR = 6;
        int minn = MA + MFW + NRHS - MBUF;
        fprintf(NFSOUT,"ERROR IN SURFS: NOT ENOUGH ROOM IN BUFFER\nMINIMUM SIZE OF WORK ARRAY = %d\n", minn);
        return;
    }

    // Set pointers into the workspace
    ia1 = 1;
    ial = ia1 + NUMELM;
    iam = ial + MLDEST;
    ian = iam + MDOF;
    iae = ian + MDOF;
    iaf = iae + MELEM;
    iab = iaf + MFWR;

    // Debug print
    if (IPFSST == 1) {
        fprintf(NFSOUT,"COMPLT: NUMELM, MLDEST, MDOF, NRHS, MELEM, MKF, MFWR\n%d %d %d %d %d %d %d\n", NUMELM, MLDEST, MDOF, NRHS, MELEM, MKF, MFWR);
        fprintf(NFSOUT,"COMPLT: MBUF, MA, MW, ia1, ial, iam, ian, iae, iaf, iab\n%d %d %d %d %d %d %d %d %d %d\n", MBUF, MA, MW, ia1, ial, iam, ian, iae, iaf, iab);
    }

    // Forward elimination of all elements (lhs and rhs)
    frwcp(&Awrk[ia1-1], &Awrk[ial-1], &Awrk[iam-1], &Awrk[ian-1], &Awrk[iae-1], &Awrk[iaf-1], &Awrk[iab-1]);

    // Call zecond to get the final time
    double tf;
    zecond(&tf);
    dt = tf - t0;

    if (IPRSTR == 1) {
        fprintf(NFSOUT,"TIME IN FORWARD ELIMINATION: %f\n", dt);
        iful = IFU * IDUMP + IFL;
        if (iful != 0) fprintf(NFSOUT,"BUFFER DUMPS: %d\n", iful);
    }

    if (IERR != 0) return;

    if (NRHS != 0) {
        // Backward substitution of all elements
        bckwrd(&Awrk[ia1-1], &Awrk[ial-1], &Awrk[iam-1], &Awrk[ian-1], &Awrk[iae-1], &Awrk[iaf-1], &Awrk[iab-1], &Awrk[iab-1]);

        // Call zecond to get the final time
        double tb;
        zecond(&tb);
        dt = tb - tf;
        if (IPRSTR == 1) fprintf(NFSOUT,"TIME IN BACK SUBSTITUTION: %f\n", dt);
    }

    // Normal exit
    return;
}