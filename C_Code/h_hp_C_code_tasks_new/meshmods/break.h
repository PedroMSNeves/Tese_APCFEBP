#ifndef BREAK_H
#define BREAK_H

void break_el_reduct_extra_mem_first(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES, int *verts);
void break_el_reduct_extra_mem(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES, int *verts);
void break_el_reduct(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES);
void break_el(int Mdle);

#endif // BREAK_H