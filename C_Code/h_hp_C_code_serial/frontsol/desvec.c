#include <stdio.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"
#include "commons/surfsc2.h"
#include "../solver1/preout.h"
#include "../utilities/modr.h"

#include "desvec.h"

void desvec(int *In, int *Ia, int *Ibb, int *Ic, int *Ntot) {

    // Initialize
    MDOF = 0;
    MFW = 0;
    int ides = 1;
    int ip = 0;
    int jdn = 0;
    *Ntot = 0;

    // Initialize the destination vector storage
    for (int i = 1; i <= NFN; i++) {
        Ibb[i-1] = 0;
    }

    // Loop through the elements
    for (int iel = 1; iel <= NUMELM; iel++) {
        // If the element contains no nodes or multipliers, then skip it
        int n = In[iel-1];
        if (n == 0) continue;

        // Initialize
        int nt = 0;
        int ips = ip;
        int ipc = 1;
        int ne = 0;
        int ntt = 0;

        // Loop through the nicknames
        for (int id = 1; id <= n; id++) {
            int ifrst = 0;

            // Pull up the nickname
            ip += 1;
            int inic = Ia[ip-1];

            // Unpack the number of dof associated with this nickname
            NDOFM = modr(inic, NICMUL);
            nt += NDOFM;

            // Set the front destination
            int jdes;
            if (Ibb[ip-1] > 0) {
                jdes = Ibb[ip-1];
                ifrst = 1;
            } else {
                jdes = ides;
                ides += NDOFM;
                if (ides - 1 > MFW) MFW = ides - 1;
            }

            // Pack the destination vector (preliminary; destflag is not set)
            Ibb[ip-1] = jdes * 10 * NICMUL + NDOFM * 10;

            int jp = ip + 1;
            if (jp <= NFN) {
                // Loop through all the remaining nicknames and search for the next matching
                for (int jjd = jp; jjd <= NFN; jjd++) {
                    int jd = jjd;

                    // Check for a matching nickname
                    if (inic == Ia[jd-1]) {
                        // A match was found, so set the next occurrence to the current destination
                        Ibb[jd-1] = jdes;

                        // Set the destflag for this dest vec (either the first or intermediate occurrence)
                        Ibb[ip-1] += ifrst;
                        if (jd > jdn) jdn = jd;

                        // Skip to the next nickname
                        goto next_nickname;
                    }
                }
            }

            // No matching nickname was found, so this one is to exit the front
            // Set the final occurrence flag in destvec (ifrst=0 or 1) so we are setting destflag=2 or 3
            Ibb[ip-1] += 2 + ifrst;

            // Stick the front dest and number of dof for each elimination node in this element into temp storage
            Ic[ipc-1] = jdes;
            Ic[ipc] = NDOFM;
            ipc += 2;

            // Increment the number of nodes to eliminate
            ne += 1;

            // Increment the total number of dof to eliminate for this element
            ntt += NDOFM;

        next_nickname:
            continue;
        }

        // Increment the total number of dof for the model
        *Ntot += ntt;

        // Check if there is a new max dof/node
        if (nt > MDOF) MDOF = nt;

        // If this isn't the last element and we need to eliminate nodes from the front
        if (iel < NUMELM && ne != 0) {
            // Set the new total number of number of dof in the front
            ides -= ntt;
            int jp = ips + n + 1;

            // For nodes in later elements which were given front destinations, we must now change their front dests to reflect that some nodes are eliminated
            if (jp <= jdn) {
                // Search through the remaining nicknames
                for (int jd = jp; jd <= jdn; jd++) {
                    // Check if this nickname was given a front dest already
                    if (Ibb[jd-1] != 0) {
                        int ipc = 1;
                        int nt = 0;

                        // Look through those front dests which are being eliminated
                        for (int i = 1; i <= ne; i++) {
                            // If the front dest of this nickname is greater than or equal to the one we are eliminating, then increment the number of dof by that being eliminated
                            if (Ibb[jd-1] >= Ic[ipc-1]) nt += Ic[ipc];
                            ipc += 2;
                        }

                        // Reduce the front dest of this nickname by the number of dof eliminated below it in the front
                        Ibb[jd-1] -= nt;
                    }
                }
            }
        }

        // Call the user-supplied routine which stores the element destination vectors into some global storage scheme
        preout(iel, &n, &Ia[ips], &Ibb[ips]);

        // Debug print
        if (IPRDES == 1) {
            fprintf(NFSOUT, "DESVEC: iel,nnod %8d %8d  (Ibb(ips+i),i=1,n)", iel, n);
            for (int i = 1; i <= n; i++) {
                if (i % 10 == 1) fprintf(NFSOUT, "\n          ");
                fprintf(NFSOUT, "%8d", Ibb[ips + i-1]);
            }
            fprintf(NFSOUT, "\n");
        }
    }
}