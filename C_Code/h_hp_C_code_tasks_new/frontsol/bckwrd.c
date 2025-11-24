#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "../commons/syscom.h"
#include "../commons/cinout.h"

#include "commons/surfsc1.h"
#include "commons/surfsc2.h"

#include "../solver1/solin1.h"
#include "../solver1/solout.h"
#include "../utilities/pause.h"

#include "dest.h"
#include "elmsol.h"
#include "zdirio.h"

#include "bckwrd.h"

void bckwrd(double *Alelm, double *Aldest, double *Amdest, double *Andest, double *Elem, double *Frnt, double *Bbuf, double *Ubuf) {
    int iprint = 0;
    int iuu = 1;
    int jel = NUMELM + 1;
    int IB = 0;
    int ifui = IFU;
    int ifbi = IFB;

    IFU = IFU + 1;
    IFB = IFB + 1;

    for (int iel = 1; iel <= NUMELM; iel++) {
        jel = jel - 1;
        int negiel = -jel;
        int numdes = 0;

        solin1(jel, &numdes, Aldest);

        if (iprint == 1) {
            printf("IN BCKWRD BEFORE CALL TO dest= \n");
            printf("jel,numdes = %d %d\n", jel, numdes);
            for (int ii = 1; ii <= numdes; ii++) {
                printf("Aldest = %e\n", Aldest[ii-1]);
            }
            pause();
        }

        if (numdes == 0) continue;

        int ne = 0;
        dest(numdes, Aldest, &ne, Amdest, Andest);

        if (iprint == 1) {
            printf("IN BCKWRD NDOFM AFTER CALL TO dest= %d\n", NDOFM);
            pause();
        }

        if (jel != 1) {
            LFW = Alelm[jel - 2];
            if (LFW > NFW) NFW = LFW;
        }

        NFW = NFW - ne + 1;
        int j = ne + 1;

        if (IPFSST == 1 || IPFSST == negiel) {
            fprintf(NFSOUT, "BCKWRD: jel,NRHS,NDOFM,NFW,LFW,NE\n");
            fprintf(NFSOUT, "%d %d %d %d %d %d\n", jel, NRHS, NDOFM, NFW, LFW, ne);
        }

        for (int ie = 1; ie <= ne; ie++) {
            j = j - 1;

            if (iuu <= 1) {
                if (IDUMP == 1 || IRESOL == 1) {
                    IFU = IFU - 1;
                    int ill = 0;
                    int jerr = 0;
                    //zdirio('U', "READ", IFU, &ill, Ubuf, &jerr);

                    if (ISYM == 3 && IRESOL == 1) ifui = IFU;

                    IERR = 10 * jerr;
                    if (jerr != 0) return;

                    iuu = ill + 1;
                } else {
                    IFU = IFU - 1;
                    iuu = LENU + 1;
                }
            }

            int iuuold = iuu;
            iuu = iuu - NFW - NRHSF;

            if (IPFSBK == 1 || IPFSBK == negiel) {
                fprintf(NFSOUT, "BCKWRD: jel,ie,Andest(j)\n");
                fprintf(NFSOUT, "%d %d %e\n", jel, ie, Andest[j-1]);
                for (int i = iuu; i <= iuuold; i++) {
                    fprintf(NFSOUT, "BCKWRD: (Ubuf(i),i=iuu,iuuold)\n");
                    fprintf(NFSOUT, "%e\n", Ubuf[i-1]);
                }
            }

            if (IRESOL != 1) {
                int n = iuu + NFW;
                elmsol(Andest[j-1], &Ubuf[iuu-1], &Ubuf[n-1], Frnt);

                if (IPFSBK == 1 || IPFSBK == negiel) {
                    for (int i = 1; i <= NRHS; i++) {
                        fprintf(NFSOUT, "BCKWRD: (Ubuf(n+i),i=1,NRHS)\n");
                        fprintf(NFSOUT, "%e\n", Ubuf[n + i-1]);
                    }
                }
            } else {
                if (IB <= 0) {
                    IFB = IFB - 1;
                    int ill = 0;
                    int jerr = 0;
                    //zdirio('B', "READ", IFB, &ill, Bbuf, &jerr);

                    IERR = 10 * jerr;
                    if (jerr != 0) return;

                    IB = ill - NRHS + 1;
                }

                elmsol(Andest[j-1], &Ubuf[iuu-1], &Bbuf[IB-1], Frnt);

                if (IPFSBK == 1 || IPFSBK == negiel) {
                    for (int i = 1; i <= NRHS; i++) {
                        fprintf(NFSOUT, "BCKWRD: (Bbuf(IB+i),i=1,NRHS)\n");
                        fprintf(NFSOUT, "%e\n", Bbuf[IB + i-1]);
                    }
                }

                IB = IB - NRHS;
            }

            NFW = NFW + 1;
        }

        if (IASSEM == 0) {
            solout(jel, NDOFM, NRHS, Frnt);
        } else {
            int k = 1;
            for (int j = 1; j <= NRHS; j++) {
                for (int i = 1; i <= NDOFM; i++) {
                    int md = Amdest[i-1];
                    md = abs(md);
                    int l = (j - 1) * MFW + md;
                    Elem[k-1] = Frnt[l-1];
                    k = k + 1;
                }
            }

            if (iprint == 1) {
                printf("IN BCKWRD jel,NDOFM = %d %d\n", jel, NDOFM);
                pause();
            }

            solout(jel, NDOFM, NRHS, Elem);

            if (IPFSXX == 1 || IPFSXX == negiel) {
                int lenx = NDOFM * NRHS;
                for (int i = 1; i <= lenx; i++) {
                    fprintf(NFSOUT, "BCKWRD: (Elem(i),i=1,lenx)\n");
                    fprintf(NFSOUT, "%e\n", Elem[i-1]);
                }
            }
        }
    }

    IFU = ifui;
    IFB = ifbi;
}