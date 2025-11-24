#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#include "../module/data_structure1D.h"
#include "../module/hp_refinements.h"

#include "../commons/syscom.h"
#include "../commons/cinout.h"
#include "../commons/cpmax.h"

#include "project_element.h"

#include "../utilities/pause.h"

#include "id.h"
#include "dependencies.h"

#include "hp_elements.h"

double *rate_max_buffer;
double rate_max = 0.0;
double rate_adm;

// Initiate the max rate
void innit_rate_max() {
    rate_max_buffer = (double *)malloc(omp_get_max_threads() * sizeof(double));
    if (rate_max_buffer == NULL) {
        printf("hp_elements: MEMORY FOR RATE MAX NOT ALLOCATED !!\n");
        exit(1);
    }
    for (int i = 0; i < omp_get_num_threads(); i++) {
        rate_max_buffer[i] = 0.0;
    }
}

void compact_rate_max() {
    rate_max = 0.0;
    for (int i = 0; i < omp_get_num_threads(); i++) {
        rate_max = fmax(rate_max, rate_max_buffer[i]);
        rate_max_buffer[i] = 0.0;
    }
}

// Determines optimal refinements for coarse mesh elements
// Args - None
// -OUT: refinement flags and optimal orders for h-refined elements
//       stored in module hp_refinements
void hp_elements(element_refined *ELEMENTS) {
    // Loop through elements of the coarse mesh
    int ch, end_chunk;

    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(in: err_elem_deps[0][chunk_id])
        {
            for (int iel = ch; iel < end_chunk; iel++) {
                // Geometry and actual dof for an hp-refined element 
                double xnodhp[2][2];
                double zusolhp[2][MAXEQNS][NPMAX + 1];
                // Orders of approximation for an optimally h-refined element
                int nord[2];
                int mdle = ELEMENTS[iel].middle_node;

                // Copy the geometry and solution dof
                int nrdof = ELEMENTS[iel].order + 2;
                for (int k = 0; k < 2; k++) {
                    for (int i = 0; i < MAXEQNS; i++) {
                        for (int j = 0; j < NPMAX + 1; j++) {
                            zusolhp[k][i][j] = ZERO;
                        }
                    }
                }
                for (int i = 0; i < 2; i++) {
                    for (int j = 0; j < 2; j++) {
                        xnodhp[i][j] = ELEMENTS[iel].xnodhp[i][j];
                    }
                }
                for (int k = 0; k < 2; k++) {
                    for (int i = 0; i < NREQNS; i++) {
                        for (int j = 0; j < nrdof; j++) { 
                            zusolhp[k][i][j] = ELEMENTS[iel].zusolhp[k][i][j];
                        }
                    }
                }

                int idec = 1;
                int nref;
                project_element(idec, ELEMENTS[iel].order, xnodhp, zusolhp, &nref, nord, &ELEMENTS[iel].rate, &ELEMENTS[iel].interp_error);

                // Update the max rate
                rate_max_buffer[id_thread] = fmax(rate_max_buffer[id_thread], ELEMENTS[iel].rate);

                switch (nref) {
                    // p-refinement has won
                    case 0:
                        if (ELEMENTS[iel].order < NPMAX - 2) {
                            ELEMENTS[iel].ref_flag = 1;
                        } else {
                            //printf("MAX ORDER HAS BEEN REACHED\n");
                            //pause();
                            // Redefine the refinement flag
                            ELEMENTS[iel].ref_flag = -11;
                            // Store the orders of approximation
                            ELEMENTS[iel].orders[0] = nord[0];
                            ELEMENTS[iel].orders[1] = nord[1];
                        }
                        break;
                    // h-refinement has won
                    case 1:
                        ELEMENTS[iel].ref_flag = -1;
                        // Store the orders of approximation
                        ELEMENTS[iel].orders[0] = nord[0];
                        ELEMENTS[iel].orders[1] = nord[1];
                        break;
                }

                // Update the max interpolation error
                #ifdef DEBUG
                double error_max = fmax(error_max, ELEMENTS[iel - 1].interp_error);
                if (iprint == 1) {
                    printf("hp_elements: iel, mdle, ref_flag, rate, nord, interpolation error = %4d %5d %4d %12.5e %2d %2d %12.5e\n",
                        iel+1, mdle, ELEMENTS[iel].ref_flag, ELEMENTS[iel].rate, nord[0], nord[1], ELEMENTS[iel].interp_error);
                }
                #endif
            }
        }
        
    }

    #pragma omp taskwait
    compact_rate_max();

    // Set the admissible rate
    rate_adm = rate_max / 3.0;

    // Loop through elements of the coarse mesh
    for (int chunk_id = 0; chunk_id < num_chunks; chunk_id++) {
        ch = chunk_id * base + min(chunk_id, rest);
        end_chunk = (chunk_id + 1) * base + min(chunk_id + 1, rest);
        #pragma omp task depend(out: unref_deps[0][chunk_id])
        {
            for (int iel = ch; iel < end_chunk; iel++) {
                // Geometry and actual dof for an hp-refined element 
                double xnodhp[2][2];
                double zusolhp[2][MAXEQNS][NPMAX + 1];
                // Orders of approximation for an optimally h-refined element
                int nord[2];
                // Reset the refinement flag to zero if the rate is too small
                if (ELEMENTS[iel].rate < rate_adm && ELEMENTS[iel].ref_flag == 1) {
                    ELEMENTS[iel].ref_flag = 0;
                }

                // Skip of the element has not been h-refined
                if (ELEMENTS[iel].ref_flag >= 0) continue;

                // Copy the geometry and solution dof
                int nrdof = ELEMENTS[iel].order + 2;
                for (int k = 0; k < 2; k++) {
                    for (int i = 0; i < MAXEQNS; i++) {
                        for (int j = 0; j < NPMAX + 1; j++) {
                            zusolhp[k][i][j] = ZERO;
                        }
                    }
                }
                for (int i = 0; i < 2; i++) {
                    for (int j = 0; j < 2; j++) {
                        xnodhp[i][j] = ELEMENTS[iel].xnodhp[i][j];
                    }
                }
                for (int k = 0; k < 2; k++) {
                    for (int i = 0; i < NREQNS; i++) {
                        for (int j = 0; j < nrdof; j++) {
                            zusolhp[k][i][j] = ELEMENTS[iel].zusolhp[k][i][j];
                        }
                    }
                }

                int idec = 2;
                int nref = 1;
                nord[0] = ELEMENTS[iel].orders[0];
                nord[1] = ELEMENTS[iel].orders[1];
                project_element(idec, ELEMENTS[iel].order, xnodhp, zusolhp, &nref, nord, &rate_adm, &ELEMENTS[iel].interp_error);

                // Store the orders of approximation
                ELEMENTS[iel].orders[0] = nord[0];
                ELEMENTS[iel].orders[1] = nord[1];
            }
        }
    }
}