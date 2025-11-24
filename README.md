# Thesis developed under the URA-HPC project



In this thesis, we translated a fully automatic *hp*-adaptive finite element algorithm from Fortran into C, optimized it, and implemented two parallel versions with OpenMP, one with a classic OpenMP approach and the other with a task-based with dependency management version.



## Contents



- C_code/

    - h_hp_C_code_par_sync/ -> Classic OpenMP version

    - h_hp_C_code_serial/ -> Optimized serial C implementation

    - h_hp_C_code_tasks_new/ -> Task-based with dependency management version

    - Doxyfile -> Used to create a Doxygen analysis of the implementation



- Results/

    - pdf2 -> Implementation comparison results

    - solver -> Solver Comparison results



- values-for-graphs/ -> Contains the data to create the graphs in the "Results/" folder



- func_graph_tese.ipynb -> Contains the graphs used to verify the correctness of the problems

    - NOTE: The data used to create these graphs was too large to maintain in this repository, so only the graphs remain



- graph_solver.ipynb -> Contains the code to generate the solver comparison graphs



- graph_tese_update.ipynb -> Contains the code to generate the implementation comparison graphs



## Requirements





### Compiler and libraries

- Intel ICX compiler -> Used to compile the C implementations (also includes OpenMP support)

- Intel MKL (Pardiso) -> Used as the linear solver for all versions of the code

    - NOTE: The solver can be easily replaced by another solver.



### Optional

- Doxygen -> For generating the code documentation

- Python 3 + Jupyter Notebooks -> For visualizing and running the .ipynb files



## How to use



The process of compiling and running each implementation is the same.



### Compilation



Run the "make" command inside each implementation folder to compile it.



NOTE: Running the "intel/oneapi/setvars.sh" file may be required before compiling



### Executing the program



The program is automatically executed by running the "start.sh" script.



### Configuring the program



The number of threads used can be modified in the "start.sh" script.



NOTE: This is true even for the serial version, although in that case it only affects the solver. 



The program stopping conditions can also be modified in the "start.sh" file, which uses the following format:



./prog DUMPIN MODE Tol Nitter



#### Where:



- DUMPIN -> usually 0

- Mode -> usually 10

- Tol -> error tolerance to reach

- Nitter - maximum number of iterations acceptable



### Other parameters



- data/exact.c -> to modify the exact solution to simulate

- data/getmat.c -> to modify the coefficients used



- files/input

    - MAXVERS, MAXNODS -> maximum number of vertex and middle nodes

    - NRELIS -> number of initial mesh 

    - NRELIS -> number of elements in the initial mesh

    - norder -> uniform order of approximation for the initial mesh

    - XL -> length of the interval in which the BVP is set

    - BC's flags (left and right conditions):

        - 1 -> Dirichlet BC

        - 2 -> Neumann BC

        - 3 -> Cauchy BC

    - NREQNS -> number of equations



- files/control

    - SHAPE_FLAG -> type of shape functions used

        - 1 -> Peano shape functions

        - 2 -> Legendre polynomials

    -  INT_FLAG -> usage of adaptive integration (usually not required)

    - NEXACT -> signals if we have access to the exact. Right now, this flag has to always be 1, given how we calculate the RHS



- laplace/elem_load

    - MAXLIST -> modify the number of sub-elements considered in the adaptive integration



- lapalece/elem_error

    - MAXLIST -> modify the number of sub-elements considered in the adaptive integration



#### Only on the parallel versions



- adapt_hp/alloc_node

    - LOCAL_POOL_SIZE -> node cache size for each thread



#### Only on the task-based version



- adapt_hp/dependencies.h

    - CHUNKS -> controls task granularity, inside each loop will be created a total of OMP_NUM_THREADS * CHUNKS tasks.