#ifndef ELEM_H
#define ELEM_H

void elem_extra_mem(int Mdle, int Maxdof, double **Zaloc, double *Zbloc, int* verts, int position);
void elem(int Mdle, int Maxdof, double **Zaloc, double *Zbloc);

#endif // ELEM_H