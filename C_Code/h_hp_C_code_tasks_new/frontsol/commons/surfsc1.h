#ifndef SURFSC1_H
#define SURFSC1_H

// Frontal Solver Common Block
// ---------------------------
// This common is used to pass control info between the calling program
// and SURFS and between routines internal to SURFS.  
// The variables in this common are set by users interfacing with SURFS.   

// Important Notes to Users Interfacing with SURFS
// --------------------------------------------
// *) If you are using resolution, then take care in sub.solin2 not to 
//    zero out or touch the element LHS workspace which is sent through the 
//    calling arguments when sub.solin2 is called with iflag=1 
//    where;  iflag=1: get element rhs only ; iflag=2: get lhs and rhs 
//
// *) A note on using resolution. You must set ISYM to 3 or 4 so that
//    the appropriate eliminated lhs data is written to diskfile.  
//    Then call surfs with IRESOL=0 at least once to obtain an eliminated lhs.
//    Subsequent calls may be made with IRESOL=1, using this eliminated lhs. 
//
// *) SURFS uses scratch files for equation buffering, (when it has to)
//    These scratch files are opened with the following unit numbers:   
//
//       No resolution:                       19, 18, 20  (ISYM=1,2) 
//       Unsymmetric with resolution capability: 21, 22, 23  (ISYM=3) 
//       Symmetric with resolution capability:  24, 25, 26  (ISYM=4)
//
//    Note that separate unit numbers are used for the resolution capability
//    so that one may solve different sets of equations and still be able
//    to perform a resolution of a previous set.
//    (i.e., ISYM=3, IRESOL=0,... ISYM=2, ISYM=2,..., ISYM=3, IRESOL=1) 
//
//    Note that right now you cannot do two different ISYM=3, IRESOL=0 (or 4)
//    in a row since only one set of buffer tapes is available  

// Description of Variables
// ------------------------  
// NFSOUT = The output diskfile unit number for printed output (i.e., 6, in general)  
// NICMUL = The multiplier to be used in packing and unpacking NDOF 
//          from the destination vectors.
//          This number reflects the number of digits which you think 
//          are necessary to hold the number 
//          (i.e., NICMUL=10 ==> NDOF=0-9, NICMUL=100 ==> NDOF=0-99, etc)
#include <stdio.h>

int ISYM;       // Symmetry of the coefficient matrix
int NUMELM;     // Number of Elements
int IRESOL;     // Resolution flag
int NRHS;       // Number of RHS to be processed
int MA;         // Length of array IA in SUB.SURFSP and the length of the work array A in SUB.SURFSS
int IWRT;       // Buffer dump flag
int IASSEM;     // Assembly flag
int IERR;       // Error flag
int NNEGP;      // Number of negative pivots
int NPOSP;      // Number of positive pivots
int IPRSTR;     // Print flag for storage allocations and processing times
int IPRPIV;     // Print flag for pivots
int IPRDES;     // Print flag for destination vectors
FILE *NFSOUT;     // Output diskfile unit number
int NICMUL;     // Multiplier for packing/unpacking NDOF
int IPFSDB;     // Debug print flag
int IPFSS1;     // Print flag for entering contents of this common block
int IPFSST;     // Print flag for storage variables
int IPFSLH;     // Print flag for element lhs
int IPFSRH;     // Print flag for element rhs
int IPFSLF;     // Print flag for assembled front lhs
int IPFSRF;     // Print flag for assembled front rhs
int IPFSZD;     // Print flag for buffer dump info
int IPFSLE;     // Print flag for eliminated lhs
int IPFSRE;     // Print flag for eliminated rhs
int IPFSBF;     // Print flag for first few items in the buffer
int IPFSBK;     // Print flag for backward elimination info
int IPFSXX;     // Print flag for the solution sent to solout

#endif // SURFSC1_H