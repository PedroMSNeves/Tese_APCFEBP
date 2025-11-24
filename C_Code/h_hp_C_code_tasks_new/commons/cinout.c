#include "cinout.h"

// Had to change types of NIN, NOUT, NDUMP, NCONTR, NRESULT to FILE* from int
FILE *NIN;
FILE *NOUT;
FILE *NDUMP;
FILE *NCONTR;
FILE *NRESULT;
/*     NIN     - standard input
       NOUT    - standard output
       NDUMP   - dump file
       NCONTR  - file with global control parameters
       NRESULT - results file
*/