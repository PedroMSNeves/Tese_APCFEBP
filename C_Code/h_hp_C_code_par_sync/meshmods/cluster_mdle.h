#ifndef CLUSTER_MDLE_H
#define CLUSTER_MDLE_H

void cluster_mdle_reduct(int Mdle, int *local_NRDOFS, int *local_NRNODS, int *local_NRVERS, int *local_NRELES);
void cluster_mdle(int Mdle);

#endif // CLUSTER_MDLE_H