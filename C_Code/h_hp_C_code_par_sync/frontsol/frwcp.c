#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "../solver1/solin1.h"
#include "../solver1/solin2.h"

#include "dest.h"
#include "zeros.h"
#include "zerou.h"
#include "zeror.h"
#include "symasm.h"
#include "unsasm.h"
#include "semrhs.h"
#include "elmrhs.h"
#include "zdirio.h"
#include "symelm.h"
#include "unselm.h"

#include "../commons/cinout.h"

#include "frwcp.h"

void frwcp(double *Alelm, double *Aldest, double *Amdest, double *Andest, double *Elem, double *Frnt, double *Buf) {
    IFU = 0;
    IFL = 0;
    NRHSF = NRHS;
    IU = 1;
    IL = MBUF;
    NFW = 0;
    LFW = 0;
    IDUMP = 0;
    LENU = 0;
    int iunsr = 0;
    if (ISYM == 3) iunsr = 1;

    for (int iel = 1; iel <= NUMELM; iel++) {
        int negiel = -iel;
        int numdes = 0; // This should be set by solin1
        solin1(iel, &numdes, Aldest);
        if (numdes == 0) continue;

        int ne = 0;
        dest(numdes, Aldest, &ne, Amdest, Andest);

        if (LFW > NFW) NFW = LFW;
        KFW = NFW;
        int mke = MKF;

        if (ISYM == 1 || ISYM == 4) {
            if (IASSEM == 1) mke = NDOFM * (NDOFM + 1) / 2;
            zeros(Frnt);
        } else {
            if (IASSEM == 1) mke = NDOFM * NDOFM;
            zerou(Frnt);
        }

        if (NRHS != 0) zeror(&Frnt[MKF]);

        int ifg = 2;
        solin2(iel, Elem, &Elem[mke]);

        if (IPFSST == 1 || IPFSST == negiel) {
            printf("FRWCP: iel,NRHS,NDOFM,NFW,KFW,LFW,NE,mke,mkf\n");
            printf("%d %d %d %d %d %d %d %d %d\n", iel, NRHS, NDOFM, NFW, KFW, LFW, ne, mke, MKF);
        }

        if (IPFSLH == 1 || IPFSLH == negiel) {
            printf("FRWCP: Elem: Element LHS\n");
            for (int i = 1; i <= mke; i++) {
                printf("%e ", Elem[i-1]);
            }
            printf("\n");
        }

        if (IPFSRH == 1 || IPFSRH == negiel) {
            printf("FRWCP: Elem: Element RHS\n");
            for (int j = 1; j <= NRHS; j++) {
                for (int i = 1; i <= NDOFM; i++) {
                    printf("%e ", Elem[mke + i-1]);
                }
                printf("\n");
            }
        }

        if (IASSEM != 0) {
            for (int id = 1; id <= NDOFM; id++) {
                Amdest[id-1] = fabs(Amdest[id-1]);
            }

            if (ISYM == 1 || ISYM == 4) {
                symasm(Amdest, Elem, Frnt);
            } else {
                unsasm(Amdest, Elem, Frnt);
            }

            if (IERR != 0) return;

            if (NRHS != 0) {
                semrhs(Amdest, &Elem[mke], &Frnt[MKF]);
            }

            if (IPFSLF == 1 || IPFSLF == negiel) {
                int lenf = (NFW * (NFW + 1)) / 2;
                if (ISYM == 2 || ISYM == 3) lenf = NFW * NFW;
                printf("FRWCP: Frnt: Assembled LHS\n");
                for (int i = 1; i <= lenf; i++) {
                    printf("%e ", Frnt[i-1]);
                }
                printf("\n");
            }

            if (IPFSRF == 1 || IPFSRF == negiel) {
                printf("FRWCP: Frnt: Assembled RHS\n");
                for (int j = 1; j <= NRHS; j++) {
                    for (int i = 1; i <= NFW; i++) {
                        printf("%e ", Frnt[MKF + i-1]);
                    }
                    printf("\n");
                }
            }
        }

        for (int ie = 1; ie <= ne; ie++) {
            int newu = IU + NFW + NRHS - 1;
            int newl = IL + 1 - NFW * iunsr;

            if (newu >= newl) {
                IFU++;
                int len = IU - 1;
                int jerr;
                //zdirio('U', "WRITE", IFU, &len, Buf, &jerr);
                IDUMP = 1;
                IERR = 10 * jerr;
                if (jerr != 0) return;
                IU = 1;

                if (ISYM == 3) {
                    IFL++;
                    len = MBUF - IL;
                    //zdirio('L', "WRITE", IFL, &len, &Buf[IL + 1], &jerr);
                    IL = MBUF;
                    IERR = 10 * jerr;
                    if (jerr != 0) return;
                }

                if (IPFSZD == 1) {
                    printf("FRWCP: IFU,IFL,IL,IU,MBUF\n");
                    printf("%d %d %d %d %d\n", IFU, IFL, IL, IU, MBUF);
                }

                if (IPFSBF == 1) {
                    printf("FRWCP: First 40 items in Buf:\n");
                    for (int i = 1; i <= 40; i++) {
                        printf("%e ", Buf[i-1]);
                    }
                    printf("\n");

                    if (ISYM == 3) {
                        printf("FRWCP: First 40 items in Buf(IL+1):\n");
                        for (int i = IL + 1; i <= IL + 40; i++) {
                            printf("%e ", Buf[i-1]);
                        }
                        printf("\n");
                    }
                }
            }

            int m = IU;
            if (ISYM == 1 || ISYM == 4) {
                symelm(iel, Andest[ie-1], Frnt, &Buf[IU-1]);
            } else {
                unselm(iel, Andest[ie-1], Frnt, &Buf[IU-1]);
            }

            if (IPFSLE == 1 || IPFSLE == negiel) {
                int lenf = (NFW * (NFW + 1)) / 2;
                if (ISYM == 2 || ISYM == 3) lenf = NFW * NFW;
                printf("FRWCP: iel,Andest(ie): %d %e\n", iel, Andest[ie-1]);
                printf("Frnt: Eliminated LHS\n");
                for (int i = 1; i <= lenf; i++) {
                    printf("%e ", Frnt[i-1]);
                }
                printf("\n");
            }

            IU = IU + NRHS + NFW;

            if (IERR == 2) {
                printf("ERROR IN FRWCP: ZERO PIVOT IN ELEMENT: %d\n", iel);
                return;
            }

            if (NRHS != 0) {
                if (ISYM == 1 || ISYM == 4) {
                    elmrhs(Andest[ie-1], 1, &Frnt[MKF], &Buf[m-1], &Buf[m + NFW-1]);
                } else {
                    elmrhs(Andest[ie-1], KFW, &Frnt[MKF], &Frnt[NFW-1], &Buf[m + NFW-1]);
                }

                if (IPFSRE == 1 || IPFSRE == negiel) {
                    printf("FRWCP: iel,Andest(ie): %d %e\n", iel, Andest[ie-1]);
                    printf("Frnt: Eliminated RHS\n");
                    for (int j = 1; j <= NRHS; j++) {
                        for (int i = 1; i <= NFW; i++) {
                            printf("%e ", Frnt[MKF + i-1]);
                        }
                        printf("\n");
                    }
                }
            }

            if (ISYM == 3) {
                int m = NFW;
                int n = NFW - 1;
                n = fmax(n, 1);

                for (int j = 1; j <= n; j++) {
                    Buf[IL-1] = Frnt[m-1];
                    IL = IL - 1;
                    m = m + KFW;
                }
            }

            NFW = NFW - 1;
        }

        LFW = NFW;
        Alelm[iel-1] = LFW;

        if ((ISYM == 2 || ISYM == 3) && ne != 0) {
            int n = KFW;
            int m = NFW + 1;

            for (int i = 2; i <= NFW; i++) {
                for (int j = 1; j <= NFW; j++) {
                    Frnt[m-1] = Frnt[n + j-1];
                    m = m + 1;
                }
                n = n + KFW;
            }
        }
    }

    IFU++;
    int jerr = 0;

    if (ISYM == 4 || IFU > 1 || ISYM == 3) {
        IDUMP = 1;
        int len = IU - 1;
        //zdirio('U', "WRITE", IFU, &len, Buf, &jerr);
    } else {
        LENU = IU - 1;
    }

    IERR = 10 * jerr;
    if (jerr != 0) return;

    if (ISYM == 3) {
        IFL++;
        int len = MBUF - IL;
        //zdirio('L', "WRITE", IFL, &len, &Buf[IL + 1], &jerr);
        IERR = 10 * jerr;
        if (jerr != 0) return;
    }

    if (IPFSBF == 1) {
        printf("FRWCP: First 40 items in Buf:\n");
        for (int i = 1; i <= 40; i++) {
            printf("%e ", Buf[i-1]);
        }
        printf("\n");

        if (ISYM == 3) {
            printf("FRWCP: First 40 items in Buf(il+1):\n");
            for (int i = IL + 1; i <= IL + 40; i++) {
                printf("%e ", Buf[i-1]);
            }
            printf("\n");
        }
    }
}