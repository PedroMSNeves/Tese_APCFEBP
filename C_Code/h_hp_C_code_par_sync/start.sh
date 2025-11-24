#!/bin/bash

# Set the OpenMP environment variables
export OMP_NESTED=TRUE
export OMP_NUM_THREADS="16"
export MKL_NUM_THREADS="16"
#export OMP_PLACES=cores
#export OMP_PROC_BIND=true
export OMP_DISPLAY_ENV=TRUE

# Display the environment settings to verify
echo "OMP_NESTED=$OMP_NESTED"
echo "OMP_NUM_THREADS=$OMP_NUM_THREADS"
echo "OMP_DISPLAY_ENV=$OMP_DISPLAY_ENV"
echo "MKL_NUM_THREADS=$MKL_NUM_THREADS"
# for *Za_coef = atan(x);*Zda_coef = ZERO;*Zb_coef = 2.0;*Zc_coef = 3.0;
#./prog 0 10 0.015 1000
#./prog 0 10 0.00000000015 1000

#for *Za_coef = 2+sin(1000*X);*Zda_coef = ZERO;*Zb_coef = 2.0;*Zc_coef = 3.0;
#./prog 0 10 0.000000017 1000
#for *Za_coef = 2+sin(10000*X);*Zda_coef = ZERO;*Zb_coef = 2.0;*Zc_coef = 3.0;
#./prog 0 10 0.0000045 1000
#for *Za_coef = 1.1 + sin(1/(X+0.001) + sin(10000*X));*Zda_coef = ZERO;*Zb_coef = 2.0;*Zc_coef = 3.0;
#./prog 0 10 0.005 10000
#para o BIG 1 (igual nas 3 versoes)
#./prog 0 10 0.0000020 1000
#para o BIG 2
# igual para tasks e serial
#./prog 0 10 0.000038 1000 
# igual para tasks e serial e omp classic
#./prog 0 10 0.000119 10000
#para o BIG 3 (diferente entre versoes) (reuniao 20_05_25)
#./prog 0 10 0.000119 10000
#para o BIG 4 (igual entre task, serial e omp classic)
#./prog 0 10 0.000119 10000
#para o BIG 4 (para for rec purposes)
#./prog 0 10 0.000002 10000
#para o BIG 4 (Pardiso no nested)
#./prog 0 10 0.0000062 10000

#P1
./prog 0 10 0.0000000004 10000
#P2
#./prog 0 10 0.000000001 10000
#P3
#./prog 0 10 0.00000001 10000
