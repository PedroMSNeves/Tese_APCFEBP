#include "../module/data_structure1D.h"

#include "alloc_node.h"

_Atomic int NPNODS;
_Atomic int NPVERS;

local_pool_t local_npnodes_pool;
local_pool_t local_npvers_pool;

// Nodes allocation/free


// Global pools for nodes
/*int alloc_node() {
    int idx, next;
    do {
        idx = atomic_load(&NPNODS);
        if (idx == 0) return -1; // No free nodes
        next = NODES[idx - 1].father;
    } while (!atomic_compare_exchange_weak(&NPNODS, &idx, next));
    return idx;
}

void free_node(int idx) {
    int head;
    do {
        head = atomic_load(&NPNODS);
        NODES[idx - 1].father = head;
    } while (!atomic_compare_exchange_weak(&NPNODS, &head, idx));
}*/

// Local pools for nodes
int alloc_node() {
    if (local_npnodes_pool.top > 0) {
        return local_npnodes_pool.cache[--local_npnodes_pool.top];
    }

    // refill cache from global list
    for (int i = 0; i < LOCAL_POOL_SIZE; ++i) {
        int head;
        do {
            head = atomic_load(&NPNODS);
            if (head == 0) break;
        } while (!atomic_compare_exchange_weak(&NPNODS, &head, NODES[head - 1].father));

        if (head == 0) break;
        local_npnodes_pool.cache[local_npnodes_pool.top++] = head;
    }

    if (local_npnodes_pool.top == 0) return -1;
    return local_npnodes_pool.cache[--local_npnodes_pool.top];
}

void free_node(int idx) {
    if (local_npnodes_pool.top < LOCAL_POOL_SIZE) {
        local_npnodes_pool.cache[local_npnodes_pool.top++] = idx;
        return;
    }

    int head;
    do {
        head = atomic_load(&NPNODS);
        NODES[idx - 1].father = head;
    } while (!atomic_compare_exchange_weak(&NPNODS, &head, idx));
}


// NVERS allocation/free

// Global pools for NVERS
/*int alloc_vers() {
    int idx, next;
    do {
        idx = atomic_load(&NPVERS);
        if (idx == 0) return -1; // No free version nodes
        next = NVERS[idx - 1].father;
    } while (!atomic_compare_exchange_weak(&NPVERS, &idx, next));
    return idx;
}

void free_vers(int idx) {
    int head;
    do {
        head = atomic_load(&NPVERS);
        NVERS[idx - 1].father = head;
    } while (!atomic_compare_exchange_weak(&NPVERS, &head, idx));
}*/

// Local pools for NVERS
int alloc_vers() {
    if (local_npvers_pool.top > 0) {
        return local_npvers_pool.cache[--local_npvers_pool.top];
    }

    // refill cache from global pool
    for (int i = 0; i < LOCAL_POOL_SIZE; ++i) {
        int head;
        do {
            head = atomic_load(&NPVERS);
            if (head == 0) break;
        } while (!atomic_compare_exchange_weak(&NPVERS, &head, NVERS[head - 1].father));

        if (head == 0) break;
        local_npvers_pool.cache[local_npvers_pool.top++] = head;
    }

    if (local_npvers_pool.top == 0) return -1;
    return local_npvers_pool.cache[--local_npvers_pool.top];
}

void free_vers(int idx) {
    if (local_npvers_pool.top < LOCAL_POOL_SIZE) {
        local_npvers_pool.cache[local_npvers_pool.top++] = idx;
        return;
    }

    // push directly to global list if local is full
    int head;
    do {
        head = atomic_load(&NPVERS);
        NVERS[idx - 1].father = head;
    } while (!atomic_compare_exchange_weak(&NPVERS, &head, idx));
}
