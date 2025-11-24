#ifndef DEPENDENCIES_H
#define DEPENDENCIES_H

#define min(a,b) ((a) < (b) ? (a) : (b))

#define CHUNKS 16
#define STORE_DEPS 1
#define FOR_DEPS 1
//#define DEPS 1
#ifdef STEP2
#define EXACT_DEPS 1
#endif
#define HPREF_DEPS 1
#define SHIFT_DEPS 1
//#define HPREF_DEPS2 1
#define COMP_ERR_DEPS 1
#define ERR_ELEM_DEPS 1
#define UNREF_DEPS 1
#define UNREF_DEALLOC_STORE_DEPS 1

extern int num_chunks;
extern int base;
extern int rest;
//extern int chunks;
extern int *sub_chunk_size;
// extern double *shared_dofs;
extern char *store_deps[STORE_DEPS];
extern char *for_deps[FOR_DEPS];
//extern char solver_deps[DEPS];
#ifdef STEP2
extern char *exact_deps[EXACT_DEPS];
#endif
extern char *hpref_deps[HPREF_DEPS];
extern char *shift_deps[SHIFT_DEPS];
//extern char *hpref_deps2[HPREF_DEPS2];
extern char *comp_err_deps[COMP_ERR_DEPS];
extern char *err_elem_deps[ERR_ELEM_DEPS];
extern char *unref_deps[UNREF_DEPS];
extern char *unref_dealloc_store_deps[UNREF_DEALLOC_STORE_DEPS];

void innit_deps();

#endif // DEPENDENCIES_H