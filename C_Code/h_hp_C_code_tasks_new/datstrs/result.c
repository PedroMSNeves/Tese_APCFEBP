#include <stdio.h>
#include <stdlib.h>

#ifdef JSON
#include <cjson/cJSON.h>
#endif

#include "../module/data_structure1D.h"
#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"
#include "../module/hp_refinements.h"
#include "../adapt_hp/alloc_node.h"

#include "result.h"

void result() {
    int iel, nod, j;
    //int iprint = 0;

    // Print header
    fprintf( NOUT,"  \n");
    fprintf( NOUT,"*************DATA STRUCTURE IN 1Dhp***************\n");
    fprintf( NOUT,"NUMBER OF THE INITIAL MESH ELEMENTS = %8d\n", NRELIS);
    fprintf( NOUT,"NUMBER OF ACTIVE ELEMENTS           = %8d\n", NRELES);
    fprintf( NOUT,"NUMBER OF VERTEX NODES              = %8d\n", NRVERS);
    fprintf( NOUT,"NUMBER OF MIDDLE NODES              = %8d\n", NRNODS);
    fprintf( NOUT,"NUMBER OF EQUATIONS                 = %8d\n", NREQNS);
    fprintf( NOUT,"NUMBER OF DOF                       = %8d\n", NRDOFS);
    fprintf( NOUT,"MAXVERS,MAXNODS  = %7d%7d\n", MAXVERS, MAXNODS);

    // Loop through initial mesh elements
    for (iel = 1; iel <= NRELIS; iel++) {
        fprintf( NOUT,"---------------------------------------------\n");
        fprintf( NOUT,"ELEMENT = %4d\n", iel);
        fprintf( NOUT,"  ELEMENT NODES: %4d%4d%4d\n", ELEMS[iel-1].nodes[0], ELEMS[iel-1].nodes[1], ELEMS[iel-1].nodes[2]);
        fprintf( NOUT,"  ELEMENT NEIGHBORS: %4d%4d\n", ELEMS[iel-1].neig[0], ELEMS[iel-1].neig[1]);
    }

    // Loop through vertex nodes
    for (nod = 1; nod <= MAXVERS; nod++) {
        // Skip if the node is not in use
        if (NVERS[nod-1].bcond == -10) continue;
        fprintf( NOUT,"---------------------------------------------\n");
        fprintf( NOUT,"VERTEX NODE = %4d\n", nod);
        fprintf( NOUT,"  BC FLAG: %2d\n", NVERS[nod-1].bcond);
        fprintf( NOUT,"  FATHER: %4d\n", NVERS[nod-1].father);
        fprintf( NOUT,"  COORDINATE: %8.3f\n", NVERS[nod-1].coord);
        fprintf( NOUT,"  SOLUTION DOF:");
        for (j = 1; j <= MAXEQNS; j++) {
            fprintf( NOUT," % .12E", NVERS[nod-1].zdofs[j-1]);
        }
        fprintf( NOUT,"\n");
    }

    // Loop through middle nodes
    for (nod = 1; nod <= MAXNODS; nod++) {
        // Skip if the node is not in use
        if (NODES[nod-1].order == 0) continue;
        fprintf( NOUT,"---------------------------------------------\n");
        fprintf( NOUT,"MIDDLE NODE = %4d\n", nod);
        fprintf( NOUT,"  ORDER: %2d\n", NODES[nod-1].order);
        fprintf( NOUT,"  FATHER: %4d\n", NODES[nod-1].father);
        fprintf( NOUT,"  SONS: %4d%4d%4d\n", NODES[nod-1].sons[0], NODES[nod-1].sons[1], NODES[nod-1].sons[2]);
        fprintf( NOUT,"  SOLUTION DOFS:\n");
        for (j = 1; j <= NODES[nod-1].order - 1; j++) {
            fprintf( NOUT,"               ");
            for (int i = 1; i <= MAXEQNS; i++) {
                if (NODES[nod-1].zdofs[i-1] == NULL) break;
                fprintf( NOUT," % .12E", NODES[nod-1].zdofs[i-1][j-1]);
            }
            fprintf( NOUT,"\n");
        }
    }

    fprintf( NOUT,"POINTERS: NPVERS,NPNODS = %4d%4d\n", NPVERS, NPNODS);
    fprintf( NOUT,"****************************************************\n");
    fflush(NOUT);
}
#ifdef JSON
void save_json_to_file(const char *filename, cJSON *json_obj) {
    char *json_str = cJSON_Print(json_obj);
    if (!json_str) {
        fprintf(stderr, "Failed to print JSON object\n");
        return;
    }

    FILE *fp = fopen(filename, "w");
    if (!fp) {
        fprintf(stderr, "Failed to open file %s for writing\n", filename);
        free(json_str);
        return;
    }

    fprintf(fp, "%s\n", json_str);
    fclose(fp);
    free(json_str);
}

void result_to_json(element_refined* ELEMENTS) {
    printf("Storing results in JSON format\n"); fflush(stdout);
    cJSON *root = cJSON_CreateObject();
    printf("Creating JSON root object\n"); fflush(stdout);
    cJSON_AddItemToObject(root, "NRELES", cJSON_CreateNumber(NRELES));
    printf("Storing %d elements in JSON format\n", NRELES); fflush(stdout);
    for (int iel = 0; iel < NRELES; iel++) {
        char elem_name[50];
        cJSON *elem = cJSON_CreateObject();
        cJSON *dofs_json = cJSON_CreateArray();

        // Left Vertex info
        int vert = ELEMENTS[iel].vert[0];
        cJSON_AddNumberToObject(elem, "left_coord", NVERS[vert-1].coord);
        int bcond = NVERS[vert-1].bcond;
        cJSON_AddNumberToObject(elem, "left_bcond", bcond);
        cJSON_AddItemToArray(dofs_json, cJSON_CreateNumber(NVERS[vert-1].zdofs[0]));

        // Right Vertex info
        vert = ELEMENTS[iel].vert[1];
        cJSON_AddNumberToObject(elem, "right_coord", NVERS[vert-1].coord);
        bcond = NVERS[vert-1].bcond;
        cJSON_AddNumberToObject(elem, "right_bcond", bcond);
        cJSON_AddItemToArray(dofs_json, cJSON_CreateNumber(NVERS[vert-1].zdofs[0]));

        // Order is p value, so mdle is p-1 and each vertex is 1
        int order = ELEMENTS[iel].order;
        cJSON_AddNumberToObject(elem, "order", order);

        // Mdle dofs
        int mdle = ELEMENTS[iel].middle_node;
        for (int i = 0; i < order-1; i++) {
            cJSON_AddItemToArray(dofs_json, cJSON_CreateNumber(NODES[mdle-1].zdofs[0][i]));
        }
        cJSON_AddItemToObject(elem, "dof_values", dofs_json);
        sprintf(elem_name, "Element %d", iel);
        cJSON_AddItemToObject(root, elem_name, elem);
    }
    save_json_to_file("files/result.json", root);
}
#endif

/*void result_DOFS() {
    int nod, j;
    //int iprint = 0;


    // Loop through vertex nodes
    for (nod = 1; nod <= MAXVERS; nod++) {
        // Skip if the node is not in use
        if (NVERS[nod-1].bcond == -10) continue;
        for (j = 1; j <= MAXEQNS; j++) {
            fprintf( NOUT,"% .17E\n", NVERS[nod-1].zdofs[j-1]);
        }
        fprintf( NOUT,"\n");
    }
    fprintf( NOUT,"\n");

    // Loop through middle nodes
    for (nod = 1; nod <= MAXNODS; nod++) {
        // Skip if the node is not in use
        if (NODES[nod-1].order == 0) continue;
        for (j = 1; j <= NODES[nod-1].order - 1; j++) {
            for (int i = 1; i <= MAXEQNS; i++) {
                if (NODES[nod-1].zdofs[i-1] == NULL) break;
                fprintf( NOUT,"% .17E\n", NODES[nod-1].zdofs[i-1][j-1]);
            }
            fprintf( NOUT,"\n");
        }
    }
    fprintf( NOUT,"\n\n");
    fflush(NOUT);
}
void result_ELEMENTS(int nod) {
    int j;
    //int iprint = 0;

    // Print header
    fprintf( NOUT,"  \n");
    fprintf( NOUT,"*************DATA STRUCTURE IN 1Dhp***************\n");
    fprintf( NOUT,"NUMBER OF MESH ELEMENTS = %8d\n", NR_ELEM);

    // Loop through middle nodes
        // Skip if the node is not in use
        fprintf( NOUT,"---------------------------------------------\n");
        fprintf( NOUT,"MIDDLE NODE = %4d\n", ELEMENTS[nod-1].middle_node);
        fprintf( NOUT,"  ORDER: %2d\n", ELEMENTS[nod-1].order);
        fprintf( NOUT,"  REF_FLAG: %4d\n", ELEMENTS[nod-1].ref_flag);
        fprintf( NOUT,"  ERRORS: %12.5e %12.5e\n", ELEMENTS[nod-1].error, ELEMENTS[nod-1].interp_error);
        fprintf( NOUT,"  RATE: %12.5e\n", ELEMENTS[nod-1].rate);
        fprintf( NOUT,"  SOLUTION DOFS:\n");
        for (int k = 1; k<= NREQNS; k++) {
            for (j = 1; j <= ELEMENTS[nod-1].order; j++) {
                fprintf( NOUT,"               ");
                for (int i = 1; i <= 2; i++) {
                    //if (ELEMENTS[nod-1].zusolhp[i-1] == NULL) break;
                    fprintf( NOUT," %12.5e", ELEMENTS[nod-1].zusolhp[i-1][k-1][j-1]);
                }
                fprintf( NOUT,"\n");
            }
        }
        for (int i = 1; i <= 2; i++) {
            for (int j = 1; j <= 2; j++) {
                fprintf( NOUT," %12.5e", ELEMENTS[nod-1].xnodhp[j-1][i-1]);
            }
            fprintf( NOUT,"\n");
        }
        fflush(NOUT);
    

    fprintf( NOUT,"POINTERS: NPVERS,NPNODS = %4d%4d\n", NPVERS, NPNODS);
    fprintf( NOUT,"****************************************************\n");
    fflush(NOUT);
}*/