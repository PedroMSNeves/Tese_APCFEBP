#include <stddef.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include "../commons/syscom.h"
#include "commons/surfsc1.h"

#include "zdirio.h"

#define irecpmax 100000
#define maxrec 10000
#define lenwrd 8

typedef struct FS{
    int number;
    FILE* file;
    struct FS* next;
    struct FS* prev;
} FileStruct;

FileStruct* file_list = NULL;
int size = 0;

// Inserts file in list
void insert_file(int number, FILE* file) { 
    //possivelmente meter a ordenar pelo number
    FileStruct* new_file = (FileStruct*)malloc(sizeof(FileStruct));

    if (file_list != NULL) {
        file_list->prev = new_file;
        new_file->next = file_list;
    }

    new_file->number = number;
    new_file->file = file;

    file_list = new_file;

    size++;
}
// Returns 1 if file is in list, 0 otherwise
FILE* find_file(int number) {
    FileStruct* aux = file_list;
    while (aux != NULL) {
        if (aux->number == number) {
            return aux->file;
        }
        aux = aux->next;
    }
    return NULL;
}
// Removes from list and closes file
void remove_file(int number) {
    FileStruct* aux = file_list;
    while (aux != NULL) {
        if (aux->number == number) {
            if (aux->prev != NULL) {
                aux->prev->next = aux->next;
            }
            if (aux->next != NULL) {
                aux->next->prev = aux->prev;
            }
            fclose(aux->file);
            free(aux);
            size--;
            return;
        }
        aux = aux->next;
    }
}

int nbuf[9], lenf[9], lbuf[9] = {19, 18, 20, 21, 22, 23, 24, 25, 26}, irsave[9];
int numfile, ntape0, lenop19;

void zdirio(const char Unname, const char* Commnd, int Irec, int* Len, double* Sbuf, int* Jerr) {
    int iunit = 0, ntape = 0, lenop = 0, ioffst = 0, irecp = 0;

    // Determine the offset based on ISYM
    if (ISYM == 3) {
        ioffst = 3;
    } else if (ISYM == 4) {
        ioffst = 6;
    }

    // Determine the unit number from the unit name
    if (Unname == 'U') {
        iunit = ioffst + 1;
    } else if (Unname == 'B') {
        iunit = ioffst + 2;
    } else if (Unname == 'L') {
        iunit = ioffst + 3;
    } else {
        //jump to 9999
        goto unknown_command;
    }

    ntape = lbuf[iunit - 1];

    // Check for OPEN command
    if (strncmp(Commnd, "OPEN", 4) == 0) {
        FILE* new_file;
        lenop = (*Len + 1) * lenwrd;

        if (lenop >= maxrec) {
            nbuf[iunit - 1] = 1 + lenop / maxrec;
            lenop = maxrec;
            lenf[iunit - 1] = (maxrec / lenwrd) - 1;
        } else {
            nbuf[iunit - 1] = 1;
            lenf[iunit - 1] = *Len;
        }
        irsave[iunit - 1] = 0;

        remove_file(ntape);  //close (ntape,err=5)
        char str[100];
        sprintf(str, "f%d", ntape);
        new_file = fopen(str, "wb+");
        if (new_file == NULL) {
            goto error_open;
        }
        insert_file(ntape, new_file);

        // Check if ntape is 19 and save lenop
        if (ntape == 19) {
            lenop19 = lenop;
        }
        // Normal return
        goto normal_exit;
    } else if (strcmp(Commnd, "WRITE") == 0) {
        irsave[iunit-1] = fmax(irsave[iunit-1], Irec);

        // Calculate the first buffer to write
        int irecp = 1 + (Irec - 1) * nbuf[iunit-1];
        int lenw = fmin(lenf[iunit-1], *Len);

        // Write the first buffer
        int slen = *Len;

        // Check if irecp is 1
        if (irecp == 1) {
            numfile = 1;
            ntape0 = ntape;
        }

        if ((irecp - 1) / irecpmax * irecpmax == (irecp - 1) && irecp != 1) { //not tested
            int numfile_old = (irecp - 1) / irecpmax;
            numfile = numfile_old + 1;

            int ntape0_old = ntape + (numfile_old - 1) + 11 * fmin(numfile_old - 1, 1);
            // Close the old file
            remove_file(ntape0_old);

            ntape0 = ntape + (numfile - 1) + 11 * fmin(numfile - 1, 1);
            // Open the new file
            printf("ZDIRIO: standard open write, ntape=%d\n", ntape0);
            char str[100];
            sprintf(str, "f%d", ntape0);
            FILE *new_file = fopen(str, "wb+");
            if (new_file == NULL) {
                goto error_open;
            }
            insert_file(ntape0, new_file);
        }
        int irecp0 = irecp - (numfile - 1) * irecpmax;

        FILE* file = find_file(ntape0);
        // Write the buffer
        if (fseek(file, irecp0-1, SEEK_SET) != 0) {
            goto error_write;
        }
        if (fwrite(&slen, sizeof(double), 1, file) != 1) {
            goto error_write;
        }
        // Write the data
        if (fwrite(Sbuf, sizeof(double), lenw, file) != lenw) {
            goto error_write;
        }
        if (*Len == lenw) {
            // Normal return
            goto normal_exit;
        }
        int iend = lenw;
loop:
        irecp++;
        int inow = iend + 1;
        iend = inow + lenf[iunit-1];
        if (iend > *Len) {
            iend = *Len;
        }
        if ((irecp - 1) / irecpmax * irecpmax == (irecp - 1) && irecp != 1) { // not tested
            int numfile_old = (irecp - 1) / irecpmax;
            numfile = numfile_old + 1;

            int ntape0_old = ntape + (numfile_old - 1) + 11 * fmin(numfile_old - 1, 1);
            
            // Close the old file
            remove_file(ntape0_old);

            ntape0 = ntape + (numfile - 1) + 11 * fmin(numfile - 1, 1);
            // Open the new file
            printf("ZDIRIO: standard write2, ntape=%d\n", ntape0);
            char str[100];
            sprintf(str, "f%d", ntape0);
            FILE *new_file = fopen(str, "wb+");
            if (new_file == NULL) {
                goto error_open;
            }
            insert_file(ntape0, new_file);
        }
        irecp0 = irecp - (numfile - 1) * irecpmax;

        // Move the file pointer to the desired position
        if (fseek(file, irecp0-1, SEEK_SET) != 0) {
            goto error_write;
        }

        // Write the data
        if (fwrite(&Sbuf[inow - 1], sizeof(double), iend - inow + 1, file) != (size_t)(iend - inow + 1)) {
            goto error_write;
        }

        if (*Len == iend) {
            goto normal_exit;
        }
        goto loop;
    } else if (strcmp(Commnd, "READ") == 0) {
        int irecsv = irsave[iunit-1];
        if (Irec < 0) {
            Irec = irecsv;
        }
        irecp = 1 + (Irec - 1) * nbuf[iunit-1];
        int numfile_new = 1 + (irecp - 1) / irecpmax;

        if (numfile != numfile_new) {
            int numfile_old = numfile;
            numfile = numfile_new;

            int ntape0_old = ntape + (numfile_old - 1) + 11 * fmin(numfile_old - 1, 1);

            // Close the old file
            remove_file(ntape0_old);

            ntape0 = ntape + (numfile - 1) + 11 * fmin(numfile - 1, 1);

            // Open the new file
            printf("ZDIRIO: standard read, ntape=%d\n", ntape0);
            char str[100];
            sprintf(str, "f%d", ntape0);
            FILE *new_file = fopen(str, "wb+");
            if (new_file == NULL) {
                goto error_open;
            }
            insert_file(ntape0, new_file);
        }
        int irecp0 = irecp - (numfile - 1) * irecpmax;

        FILE* file = find_file(ntape0);
        if (fseek(file, irecp0-1, SEEK_SET) != 0) {
            goto error_read;
        }

        // Read the length
        int* slen;
        if (fread(slen, sizeof(double), 1, file) != 1) {
            goto error_read;
        }
        *Len = *slen;
        int lenr = fmin(lenf[iunit-1], *Len);

        if (fread(Sbuf, sizeof(double), lenr, file) != (size_t)(lenr)) {
            goto error_read;
        }

        if (*Len == lenr) {
            goto normal_exit;
        }

        int iend = lenr;

loop2:
        irecp++;
        int inow = iend + 1;
        iend = inow + lenf[iunit-1];
        if (iend > *Len) {
            iend = *Len;
        }
        numfile_new = 1 + (irecp - 1) / irecpmax;
        
        if (numfile != numfile_new) {
            int numfile_old = numfile;
            numfile = numfile_new;

            int ntape0_old = ntape + (numfile_old - 1) + 11 * fmin(numfile_old - 1, 1);

            // Close the old file
            remove_file(ntape0_old);

            ntape0 = ntape + (numfile - 1) + 11 * fmin(numfile - 1, 1);

            // Open the new file
            printf("ZDIRIO: standard read2, ntape=%d\n", ntape0);
            char str[100];
            sprintf(str, "f%d", ntape0);
            FILE *new_file = fopen(str, "wb+");
            if (new_file == NULL) {
                goto error_open;
            }
            insert_file(ntape0, new_file);
        }
        irecp0 = irecp - (numfile - 1) * irecpmax;
        
        if (fseek(file, irecp0-1, SEEK_SET) != 0) {
            goto error_read;
        }

        if (fread(&Sbuf[inow - 1], sizeof(double), iend - inow + 1, file) != (size_t)(iend - inow + 1)) {
            goto error_read;
        }

        if (*Len == iend) {
            goto normal_exit;
        }
        goto loop2;

    } else if (strcmp(Commnd, "CLOSE") == 0) {
        remove_file(ntape);

        irsave[iunit-1] = 0;
        nbuf[iunit-1] = 0;
        lenf[iunit-1] = 0;
        // Normal return
        goto normal_exit;
    }
    else {
        //jump to 9999
        goto unknown_command;
    }

    // Normal exit
normal_exit:
    *Jerr = 0;
    if (IPFSZD == 1) {
        fprintf(NFSOUT, "ZDIRIO: Unname,Commnd,ntape,Irec,Len,irecp,nbuf(iunit),lenf(iunit)\n");
        fprintf(NFSOUT, "          %s %s %d %d %d %d %d %d\n", &Unname, Commnd, ntape, Irec, *Len, irecp, nbuf[iunit-1], lenf[iunit-1]);
    }
    return;

    // Error exits
error_open:
    *Jerr = 1;
    fprintf(NFSOUT, "ERROR IN OPENING DIRECT ACCESS FILE\n");
    fprintf(NFSOUT, "\n\n     TAPE NAME %s  UNIT - %d\n", &Unname, ntape);
    return;

error_write:
    *Jerr = 2;
    fprintf(NFSOUT, "ERROR IN WRITING TO DIRECT ACCESS FILE\n");
    fprintf(NFSOUT, "\n\n                BUFFER - %s  UNIT - %d\n", &Unname, ntape);
    fprintf(NFSOUT, "                RECORD - %d  LENGTH - %d\n", Irec, *Len);
    //fprintf(NFSOUT, "                IOSTAT - %d\n", iostat);
    return;

error_read:
    *Jerr = 3;
    fprintf(NFSOUT, "ERROR IN READING FROM DIRECT ACCESS FILE\n");
    fprintf(NFSOUT, "\n\n                BUFFER - %s  UNIT - %d\n", &Unname, ntape);
    fprintf(NFSOUT, "                RECORD - %d  LENGTH - %d\n", Irec, *Len);
    return;

unknown_command:
    *Jerr = 5;
    fprintf(NFSOUT, "IO PROBLEMS: UNKNOWN COMMAND\n");
    fprintf(NFSOUT, "\n\nUNNAME,COMMND,IREC,LEN,NTAPE %s  %s  %d  %d  %d\n", &Unname, Commnd, Irec, *Len, ntape);
    return;
}