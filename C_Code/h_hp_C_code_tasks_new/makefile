#export OMPI_CC=gcc-13

SRC_DIR = .
OBJ_DIR = ./objects

SRC0 =  $(SRC_DIR)/module/control.h \
	$(SRC_DIR)/module/data_structure1D.h \
	$(SRC_DIR)/module/h_refinements.h \
	$(SRC_DIR)/module/hp_refinements.h \
	$(SRC_DIR)/module/frsolmod.h \
	$(SRC_DIR)/module/interpolation.h \
	$(SRC_DIR)/module/tree.h 

SRC_FILES0 =  $(SRC_DIR)/module/control.c \
	$(SRC_DIR)/module/data_structure1D.c \
	$(SRC_DIR)/module/h_refinements.c \
	$(SRC_DIR)/module/hp_refinements.c \
	$(SRC_DIR)/module/interpolation.c \
	$(SRC_DIR)/module/nr_elem.c \
	$(SRC_DIR)/module/projection.c \
	$(SRC_DIR)/module/tree.c



SRC_FILES1 = $(SRC_DIR)/main/read_control.c \
			 $(SRC_DIR)/main/main.c \

SRC1 = 	$(SRC_DIR)/main/read_control.h

SRC2 = 	$(SRC_DIR)/constr_util/history.h \
	$(SRC_DIR)/constr_util/setcnstr.h

SRC_FILES2 = $(SRC_DIR)/constr_util/history.c \
    $(SRC_DIR)/constr_util/setcnstr.c

SRC3 = 	$(SRC_DIR)/data/exact.h \
	$(SRC_DIR)/data/getc.h \
	$(SRC_DIR)/data/getd.h \
	$(SRC_DIR)/data/getf.h \
	$(SRC_DIR)/data/getg.h \
	$(SRC_DIR)/data/getmat.h 

SRC_FILES3 = $(SRC_DIR)/data/exact.c \
	$(SRC_DIR)/data/getc.c \
    $(SRC_DIR)/data/getd.c \
    $(SRC_DIR)/data/getf.c \
    $(SRC_DIR)/data/getg.c \
    $(SRC_DIR)/data/getmat.c

SRC4 = 	$(SRC_DIR)/datstrs/dumpin.h \
	$(SRC_DIR)/datstrs/dumpout.h \
	$(SRC_DIR)/datstrs/faminf.h \
	$(SRC_DIR)/datstrs/findap.h \
	$(SRC_DIR)/datstrs/nelcon.h \
	$(SRC_DIR)/datstrs/nodcor.h \
	$(SRC_DIR)/datstrs/result.h \
	$(SRC_DIR)/datstrs/solelm.h

SRC_FILES4 = $(SRC_DIR)/datstrs/dumpin.c \
    $(SRC_DIR)/datstrs/dumpout.c \
    $(SRC_DIR)/datstrs/faminf.c \
    $(SRC_DIR)/datstrs/findap.c \
    $(SRC_DIR)/datstrs/nelcon.c \
    $(SRC_DIR)/datstrs/nodcor.c \
    $(SRC_DIR)/datstrs/result.c \
    $(SRC_DIR)/datstrs/solelm.c

SRC5 = 	$(SRC_DIR)/elem_util/const.h \
	$(SRC_DIR)/elem_util/eval_sol.h \
	$(SRC_DIR)/elem_util/shape1.h

SRC_FILES5 = $(SRC_DIR)/elem_util/const.c \
    $(SRC_DIR)/elem_util/eval_sol.c \
    $(SRC_DIR)/elem_util/shape1.c

SRC6 = 	$(SRC_DIR)/meshgen/allocds.h \
	$(SRC_DIR)/meshgen/deallocds.h \
	$(SRC_DIR)/meshgen/meshgen.h 

SRC_FILES6 = $(SRC_DIR)/meshgen/allocds.c \
    $(SRC_DIR)/meshgen/deallocds.c \
    $(SRC_DIR)/meshgen/meshgen.c

SRC7 =  $(SRC_DIR)/solver1/preout.h \
	$(SRC_DIR)/solver1/solin1.h \
	$(SRC_DIR)/solver1/solin2.h \
	$(SRC_DIR)/solver1/solout.h \
	$(SRC_DIR)/solver1/solve1.h 

SRC_FILES7 = $(SRC_DIR)/solver1/preout.c \
    $(SRC_DIR)/solver1/solin1.c \
    $(SRC_DIR)/solver1/solin2.c \
    $(SRC_DIR)/solver1/solout.c \
    $(SRC_DIR)/solver1/solve1.c

SRC8=   $(SRC_DIR)/laplace/elem.h \
	$(SRC_DIR)/laplace/elem_error.h \
	$(SRC_DIR)/laplace/elem_load.h \
	$(SRC_DIR)/laplace/error_contr.h \
	$(SRC_DIR)/laplace/load_contr.h 

SRC_FILES8 = $(SRC_DIR)/laplace/elem.c \
    $(SRC_DIR)/laplace/elem_error.c \
    $(SRC_DIR)/laplace/elem_load.c \
    $(SRC_DIR)/laplace/error_contr.c \
    $(SRC_DIR)/laplace/load_contr.c

SRC9 =  $(SRC_DIR)/meshmods/break.h \
	$(SRC_DIR)/meshmods/break_mdle.h \
	$(SRC_DIR)/meshmods/cluster_mdle.h \
	$(SRC_DIR)/meshmods/nodmod.h

SRC_FILES9 = $(SRC_DIR)/meshmods/break.c \
    $(SRC_DIR)/meshmods/break_mdle.c \
    $(SRC_DIR)/meshmods/cluster_mdle.c \
    $(SRC_DIR)/meshmods/nodmod.c

SRC10 = $(SRC_DIR)/commons/syscom.h \
		$(SRC_DIR)/commons/cdata.h \
		$(SRC_DIR)/commons/cinout.h \
		$(SRC_DIR)/commons/cint.h \
		$(SRC_DIR)/commons/cpmax.h \
		$(SRC_DIR)/commons/crrr.h 

SRC_FILES10 = $(SRC_DIR)/commons/cdata.c \
	$(SRC_DIR)/commons/cinout.c \
	$(SRC_DIR)/commons/cint.c \
	$(SRC_DIR)/commons/crrr.c


SRC21 = $(SRC_DIR)/utilities/findmax.h \
	$(SRC_DIR)/utilities/locate.h \
	$(SRC_DIR)/utilities/opfil.h \
	$(SRC_DIR)/utilities/pause.h \
	$(SRC_DIR)/utilities/discard_line.h \
	$(SRC_DIR)/utilities/modr.h

SRC_FILES21 = $(SRC_DIR)/utilities/findmax.c \
    $(SRC_DIR)/utilities/locate.c \
    $(SRC_DIR)/utilities/opfil.c \
    $(SRC_DIR)/utilities/pause.c \
    $(SRC_DIR)/utilities/discard_line.c \
    $(SRC_DIR)/utilities/modr.c

SRC22 = $(SRC_DIR)/blas/blas.h \
	$(SRC_DIR)/blas/gausse.h \
	$(SRC_DIR)/blas/rhsub.h \
	$(SRC_DIR)/blas/tri.h \
	$(SRC_DIR)/blas/zrhsub.h 

SRC_FILES22 = $(SRC_DIR)/blas/blas.c \
    $(SRC_DIR)/blas/gausse.c \
    $(SRC_DIR)/blas/rhsub.c \
    $(SRC_DIR)/blas/tri.c \
    $(SRC_DIR)/blas/zrhsub.c

SRC23 = $(SRC_DIR)/frontsol/bckwrd.h \
	$(SRC_DIR)/frontsol/complt.h \
	$(SRC_DIR)/frontsol/dest.h \
	$(SRC_DIR)/frontsol/desvec.h \
	$(SRC_DIR)/frontsol/elmrhs.h \
	$(SRC_DIR)/frontsol/elmsol.h \
	$(SRC_DIR)/frontsol/frwcp.h \
	$(SRC_DIR)/frontsol/locr.h \
	$(SRC_DIR)/frontsol/semrhs.h \
	$(SRC_DIR)/frontsol/surfsp.h \
	$(SRC_DIR)/frontsol/surfss.h \
	$(SRC_DIR)/frontsol/symasm.h \
	$(SRC_DIR)/frontsol/symelm.h \
	$(SRC_DIR)/frontsol/unsasm.h \
	$(SRC_DIR)/frontsol/unselm.h \
	$(SRC_DIR)/frontsol/zdirio.h \
	$(SRC_DIR)/frontsol/zecond.h \
	$(SRC_DIR)/frontsol/zeror.h \
	$(SRC_DIR)/frontsol/zeros.h \
	$(SRC_DIR)/frontsol/zerou.h 


SRC_FILES23 = $(SRC_DIR)/frontsol/bckwrd.c \
    $(SRC_DIR)/frontsol/complt.c \
    $(SRC_DIR)/frontsol/dest.c \
    $(SRC_DIR)/frontsol/desvec.c \
    $(SRC_DIR)/frontsol/elmrhs.c \
    $(SRC_DIR)/frontsol/elmsol.c \
    $(SRC_DIR)/frontsol/frwcp.c \
    $(SRC_DIR)/frontsol/locr.c \
    $(SRC_DIR)/frontsol/semrhs.c \
    $(SRC_DIR)/frontsol/surfsp.c \
    $(SRC_DIR)/frontsol/surfss.c \
    $(SRC_DIR)/frontsol/symasm.c \
    $(SRC_DIR)/frontsol/symelm.c \
    $(SRC_DIR)/frontsol/unsasm.c \
    $(SRC_DIR)/frontsol/unselm.c \
    $(SRC_DIR)/frontsol/zdirio.c \
    $(SRC_DIR)/frontsol/zecond.c \
    $(SRC_DIR)/frontsol/zeror.c \
    $(SRC_DIR)/frontsol/zeros.c \
    $(SRC_DIR)/frontsol/zerou.c

SRC24 = $(SRC_DIR)/test/test.h

SRC_FILES24 = $(SRC_DIR)/test/test.c

SRC31 = $(SRC_DIR)/adapt_hp/compute_error.h \
	$(SRC_DIR)/adapt_hp/dealloc_coarse_grid.h \
	$(SRC_DIR)/adapt_hp/element1D_error.h \
	$(SRC_DIR)/adapt_hp/element_ext.h \
	$(SRC_DIR)/adapt_hp/global_hpref.h \
	$(SRC_DIR)/adapt_hp/hp_elements.h \
	$(SRC_DIR)/adapt_hp/hp_strategy.h \
	$(SRC_DIR)/adapt_hp/increase_order.h \
	$(SRC_DIR)/adapt_hp/optimize.h \
	$(SRC_DIR)/adapt_hp/precompute.h \
	$(SRC_DIR)/adapt_hp/project_element.h \
	$(SRC_DIR)/adapt_hp/store_coarse_grid.h \
	$(SRC_DIR)/adapt_hp/id.h \
	$(SRC_DIR)/adapt_hp/dependencies.h \
	$(SRC_DIR)/adapt_hp/alloc_node.h

SRC_FILES31 = $(SRC_DIR)/adapt_hp/compute_error.c \
    $(SRC_DIR)/adapt_hp/dealloc_coarse_grid.c \
    $(SRC_DIR)/adapt_hp/element1D_error.c \
    $(SRC_DIR)/adapt_hp/element_ext.c \
    $(SRC_DIR)/adapt_hp/global_hpref.c \
    $(SRC_DIR)/adapt_hp/hp_elements.c \
    $(SRC_DIR)/adapt_hp/hp_strategy.c \
    $(SRC_DIR)/adapt_hp/increase_order.c \
    $(SRC_DIR)/adapt_hp/optimize.c \
    $(SRC_DIR)/adapt_hp/precompute.c \
    $(SRC_DIR)/adapt_hp/project_element.c \
    $(SRC_DIR)/adapt_hp/store_coarse_grid.c \
	$(SRC_DIR)/adapt_hp/id.c \
	$(SRC_DIR)/adapt_hp/dependencies.c \
	$(SRC_DIR)/adapt_hp/alloc_node.c

SRC32 = $(SRC_DIR)/adapt_h/compute_herror.h \
	$(SRC_DIR)/adapt_h/h_strategy.h 

SRC_FILES32 = $(SRC_DIR)/adapt_h/compute_herror.c \
    $(SRC_DIR)/adapt_h/h_strategy.c


SOURCE_SHARED = $(SRC_FILES1) $(SRC_FILES2) \
		 $(SRC_FILES4) $(SRC_FILES5)  \
		 $(SRC_FILES6) $(SRC_FILES7)  \
		 $(SRC_FILES8) $(SRC_FILES9) \
         $(SRC_FILES21) $(SRC_FILES22) \
		 $(SRC_FILES31) 
#$(SRC_FILES32)

SOURCE_SHARED_MUMPS = $(SRC_FILES0) $(SRC_FILES1) $(SRC_FILES2) \
		 $(SRC_FILES4) $(SRC_FILES5)  \
		 $(SRC_FILES6) $(SRC_FILES8)  \
		 $(SRC_FILES9) $(SRC_FILES10) \
         $(SRC_FILES21) $(SRC_FILES22) \
		 $(SRC_FILES31) 
#$(SRC_FILES32)

SOURCE_ALL = $(SOURCE_SHARED) $(SRC_FILES3) $(SRC_FILES23)

SRC_H_MUMPS = $(SRC_DIR)/SOLVER/solver.h \
			$(SRC_DIR)/SOLVER/logic.h

SRC_MUMPS = $(SRC_DIR)/SOLVER/solver.c \
			$(SRC_DIR)/SOLVER/logic.c

SOURCE_ALL_MUMPS = $(SOURCE_SHARED_MUMPS) $(SRC_FILES3) $(SRC_MUMPS)

MUMPS_INCLUDE_FLAGS_OMEN = -I/home/pedroneves/Tese/MUMPS_5.7.3/include \
					  -I/usr/include/scotch \
					  -I/usr/include/metis

MUMPS_LIB_FLAGS_OMEN = -L/home/pedroneves/Tese/MUMPS_5.7.3/lib \
              -L/usr/lib/x86_64-linux-gnu/openmpi/lib \
              -L/usr/lib \
              -ldmumps -lmumps_common -lpord \
              -lscalapack-openmpi -lblas -llapack \
              -lgfortran -lmpi \
              -lmpi_usempif08 -lmpi_usempi_ignore_tkr -lmpi_mpifh \
              -lscotch -lscotcherr -lmetis -lesmumps

MUMPS_LOCAL = $(HOME)/Tese/MUMPS_5.7.3/lib

PARDISO_INCLUDE_FLAGS = -I$(HOME)/.local/include

PARDISO_LIB_FLAGS = -qmkl -lpthread -lm

PARDISO_FLAGS = $(PARDISO_INCLUDE_FLAGS) $(PARDISO_LIB_FLAGS)

MUMPS_ULAM_INCLUDE_FLAGS = -I$(HOME)/.local/include/mumps \
							-I$(HOME)/.local/include \
							-I$(HOME)/.local/include/scotch \
							-I$(HOME)/.local/include/metis \
							-I$(HOME)/Downloads/MUMPS_5.7.3/include
#-I/usr/include/MUMPS \
#-I/usr/include/scotch \
#-I/usr/include/metis

MUMPS_LOCAL_ULAM = $(HOME)/Downloads/MUMPS_5.7.3/lib

MUMPS_ULAM_LIB_FLAGS = -L$(HOME)/.local/lib64 -L$(HOME)/.local/lib \
						$(MUMPS_LOCAL_ULAM)/libdmumps.a $(MUMPS_LOCAL_ULAM)/libmumps_common.a $(MUMPS_LOCAL_ULAM)/libpord.a \
						-lscalapack -lopenblas \
						-lmpi_mpifh -lmpi_usempi_ignore_tkr -lmpi_usempif08 \
						-lptscotch -lptscotcherr -lscotch -lscotcherr -lptesmumps -lparmetis -lmetis \
						-lpthread -lgfortran

MUMPS_FLAGS_ULAM = $(MUMPS_ULAM_INCLUDE_FLAGS) $(MUMPS_ULAM_LIB_FLAGS)
#-L/usr/lib/x86_64-linux-gnu/openmpi/lib \ -lmpi  -lmpi_usempif08 -lmpi_usempi_ignore_tkr -lmpi_mpifh \

OBJ_FILES = $(patsubst $(SRC_DIR)/%.c,$(OBJ_DIR)/%.o,$(SOURCE_ALL_MUMPS))

#NO DEBUG
SANITIZE ?=
INCLUDE_FLAGS ?=
RECORD ?=
OBJ_DIR = ./objects
#OBJ_FILES := $(shell find $(OBJ_DIR) -name '*.o')

all: INCLUDE_FLAGS := $(PARDISO_INCLUDE_FLAGS)
all: $(OBJ_FILES)
	@echo "Linking..."
	icx -g -o prog $(OBJ_FILES) $(RECORD) -qopenmp -lm -O2 -Wall  $(PARDISO_LIB_FLAGS) -Wl,-v $(SANITIZE)

all_omen: INCLUDE_FLAGS := $(MUMPS_INCLUDE_FLAGS_OMEN)
all_omen: $(OBJ_FILES)
	@echo "Linking..."
	mpicc -g -o prog $(OBJ_FILES) $(RECORD) -fopenmp -lm -O2 -Wall  $(MUMPS_LIB_FLAGS_OMEN) -Wl,-v $(SANITIZE)

all_ulam: INCLUDE_FLAGS := $(MUMPS_ULAM_INCLUDE_FLAGS)
all_ulam: $(OBJ_FILES)
	@echo "Linking..."
	mpicc -g -o prog $(OBJ_FILES) $(RECORD) -fopenmp -lm -O2 -Wall  $(MUMPS_ULAM_LIB_FLAGS) -Wl,-v $(SANITIZE)

#-D_OPENMP=202011 -flto
rec:
	$(MAKE) $(C) RECORD=-DRECORD

exact:
	$(MAKE) $(C) RECORD=-DSTEP2
json: 
	$(MAKE) $(C)  RECORD+=-DJSON RECORD+=-lcjson

json_exact:
	$(MAKE) $(C) RECORD+=-DJSON RECORD+=-DSTEP2 RECORD+=-lcjson

f: 
	$(MAKE) $(C) SANITIZE=-fsanitize=address
#DEBUG WITH FSANITIZE
#all_f: $(OBJ_FILES)
#	@echo "Linking..."
#	mpicc -o prog $(OBJ_FILES) -DDEBUG -fopenmp -g -lm -O2 -Wall -flto $(MUMPS_LIB_FLAGS) -Wl,-v -fsanitize=address
#all_f: CFLAGS = -DDEBUG

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c
	@mkdir -p $(@D)
	@echo "Compiling $<"
	icx -c $< -o $@ $(INCLUDE_FLAGS) $(RECORD) $(CFLAGS) -g -qopenmp -O2 -Wall -MMD -MP

-include $(OBJ_FILES:.o=.d)
# -flto
#DEBUG WITH FSANITIZE
all2_f:
	gcc -g -o prog $(SOURCE_ALL_MUMPS) -fopenmp -lm -O2 -Wall $(PARDISO_FLAGS) -Wl,-v -fsanitize=address
# -DDEBUG 
all2_fd:
	gcc -g -o prog $(SOURCE_ALL_MUMPS) -DDEBUG -fopenmp -lm -O2 -Wall $(PARDISO_FLAGS) -Wl,-v -fsanitize=address

#NO DEBUG
all2:
	gcc -g -o prog $(SOURCE_ALL_MUMPS) -fopenmp -lm -O2 -Wall $(PARDISO_FLAGS) -Wl,-v
#-fsanitize=address
ulam:
	mpicc -o prog $(SOURCE_ALL_MUMPS) -fopenmp -lm -O2 -Wall $(MUMPS_FLAGS_ULAM) -Wl,-v

SOURCE_ALL_MUMPS_NO_MAIN = $(filter-out $(SRC_DIR)/main/main.c, $(SOURCE_ALL_MUMPS))

ulam_main:
	mpicc -o prog ./main/main.o $(SOURCE_ALL_MUMPS_NO_MAIN) -fopenmp -lm -O2 -Wall $(MUMPS_FLAGS_ULAM) -Wl,-v
#-fsanitize=address

no-mumps:
	gcc -o prog $(SOURCE_ALL) -lm -O3 -Wall

clean:
	@echo "Cleaning up..."
	rm -f prog  # Remove the executable
	rm -rf $(OBJ_DIR)  # Remove the directory containing object files