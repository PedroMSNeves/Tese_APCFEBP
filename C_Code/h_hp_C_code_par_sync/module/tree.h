#ifndef TREE_H
#define TREE_H

// Maximum number of generations
#define MAXGEN 10000

struct tree {
    int NGEN; // generation level
    //int NEL; // initial mesh element

    // refinement history for the element, for 'i'-th generation
    int NEL_HIST[MAXGEN]; //- i-th ancestor
    int NSON_HIST[MAXGEN]; //- element number in the family
    int ELEM_NODES[3]; // Connectivities for the element
};
typedef struct tree TREE;

extern TREE **Tree;
#endif // TREE_H