#ifndef ZDIRIO1_H
#define ZDIRIO1_H

// MAXREC = THE MAXIMUM RECORD LENGTH FOR A DIRECT ACCESS FILE
// LENWRD = THE NUMBER OF MACHINE WORDS IN A FLOATING POINT WORD
//          VAX, IBM, APOLLO (MOST OTHER MACHINES) = 8
//          CDC = 1

int MAXREC = 10000;  // Maximum record length for a direct access file
int LENWRD = 8;  // Number of machine words in a floating point word

#endif // ZDIRIO1_H