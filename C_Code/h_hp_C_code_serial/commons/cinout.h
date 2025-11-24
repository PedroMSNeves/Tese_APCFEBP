#ifndef CINOUT_H
#define CINOUT_H

#include <stdio.h>

// Had to change types of NIN, NOUT, NDUMP, NCONTR, NRESULT to FILE* from int
extern FILE *NIN;
extern FILE *NOUT;
extern FILE *NDUMP;
extern FILE *NCONTR;
extern FILE *NRESULT;
/*     NIN     - standard input
       NOUT    - standard output
       NDUMP   - dump file
       NCONTR  - file with global control parameters
       NRESULT - results file
*/
#endif // CINOUT_H