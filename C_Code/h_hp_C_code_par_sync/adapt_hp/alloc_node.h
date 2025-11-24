#ifndef ALLOC_NODE_H
#define ALLOC_NODE_H

#include <stdatomic.h>

#define LOCAL_POOL_SIZE 100000

typedef struct {
    int cache[LOCAL_POOL_SIZE];
    int top;
} local_pool_t;

extern _Atomic int NPNODS;
extern _Atomic int NPVERS;

extern local_pool_t local_npvers_pool;
#pragma omp threadprivate(local_npvers_pool)

extern local_pool_t local_npnodes_pool;
#pragma omp threadprivate(local_npnodes_pool)

int alloc_node();
void free_node(int idx);
int alloc_vers();
void free_vers(int idx);

#endif // ALLOC_NODE_H