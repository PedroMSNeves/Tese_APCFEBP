#ifndef HP_STRATEGY_H
#define HP_STRATEGY_H

#include "../module/hp_refinements.h"
extern double TIME;
extern int nrdofs_old;
void innit_hp_strategy();
void innit_elements(element_refined** ELEMENTS);
void hp_strategy_1(element_refined* ELEMENTS, int Iter, double Tol, int *Idec);
void hp_strategy(element_refined* ELEMENTS, element_refined* ELEMENTS_OLD, int Iter, double Tol, int *Idec);

void end_iter(element_refined* ELEMENTS, element_refined* ELEMENTS_OLD);

#endif // HP_STRATEGY_H