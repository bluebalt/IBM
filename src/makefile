# src/Makefile
# ------------------------------------------------------------------
# (1) Base settings
PROJECT_ROOT = ..
include $(PROJECT_ROOT)/Makefile.inc

# Use absolute paths inside src
PWD         := $(shell pwd)
OBJDIR      = $(PWD)/obj
RUN_DIR     = $(PROJECT_ROOT)/run
LIB_DIR     = $(PWD)/lib
PY_DIR      = $(PROJECT_ROOT)/python
PY_MOD_DIR  = $(PWD)/modules
PREPLOT_DIR = /usr/local/tecplot/360ex_2020r2/bin/preplot
PYTHON := $(shell which python)

# VPATH: HPC Fortran sources
VPATH = global:domain:pascal_tdma:core:debug:post

# (2) HPC source files (without .f90 extension)
#  -> Includes "submodule" so HPC can build submodule.o for a.out
OBJS = \
    global/nvtx \
    global/global \
    global/interface \
    domain/mpi_topology \
    domain/mpi_subdomain \
    domain/cuda_subdomain \
    pascal_tdma/para_range \
    pascal_tdma/tdmas_cuda \
    pascal_tdma/pascal_tdma_cuda \
    pascal_tdma/cuda_pascal_tdma_wrapper \
    core/core_IBM \
    core/core_inflow_XSEM \
    core/core_boundary \
    core/core_momentum \
    core/core_energy \
    core/core_species \
    core/core_pressure \
    core/core_LES \
    core/core_wall \
    post/cuda_post \
    post/cuda_post_instant \
    post/cuda_post_stat \
    post/cuda_post_surrogate \
    debug/cuda_debug \
    debug/debug \
    submodule \
    entrypoint

# Object files in OBJDIR
OBJS_OBJ = $(addprefix $(OBJDIR)/, $(addsuffix .o, $(notdir $(OBJS))))
MOD_DIRS      = $(OBJDIR)
INCLUDE_FLAGS = -I$(OBJDIR)

# Additional compiler flags
NVTXFLAGS       = -L/usr/local/cuda/lib64 -lnvToolsExt -DUSE_NVTX
CUDA_FLAGS      = -cuda -cudalib=cufft,cublas -Minfo=accel
ACC_FLAGS       = -acc=gpu
PRECISION_FLAGS = -DDOUBLE_PRECISION

# ------------------------------------------------------------------
# (3) HPC .f90 -> .o build rule
$(OBJDIR)/%.o: %.f90
	@mkdir -p $(OBJDIR)
	@echo "Compiling $< ..."
	$(FC) $(FFLAGS) -c $< -o $(OBJDIR)/$(basename $(notdir $<)).o \
	    -module $(OBJDIR) \
	    $(INCLUDE_FLAGS) $(NVTXFLAGS) $(CUDA_FLAGS) $(ACC_FLAGS) \
		-gpu=ccnative,fastmath,rdc \
		$(PRECISION_FLAGS)

# ------------------------------------------------------------------
# (4) 'all' => link HPC objects into a.out in RUN_DIR
all: $(OBJS_OBJ)
	@mkdir -p $(RUN_DIR)
	$(FC) $(FFLAGS) $(NVTXFLAGS) $(CUDA_FLAGS) $(ACC_FLAGS) $(PRECISION_FLAGS) $(OBJS_OBJ) -o $(PWD)/a.out
	@mv $(PWD)/a.out $(RUN_DIR)
	@echo "[ =============== Compile completed! =============== ]"

# ------------------------------------------------------------------
# (5) clean => remove HPC objects, run output, and f2py outputs
clean:
	@echo "Cleaning up..."
	@rm -rf $(OBJDIR)
	@rm -rf $(LIB_DIR)
	@rm -rf $(PY_MOD_DIR)

rm:
	@rm -rf $(RUN_DIR)/output
	@rm -rf $(PY_DIR)/output

exe:
	mpirun $(RUN_DIR)/a.out

nvtx:
	nsys profile --stats=true --trace=nvtx,cuda --cuda-memory-usage=true \
	    --force-overwrite true -o Output mpirun $(RUN_DIR)/a.out

preplot:
	$(PREPLOT_DIR) output/2_instanfield/Output_instfield_3D00000_00000_00000.dat
	$(PREPLOT_DIR) output/2_instanfield/Output_instfield_3D00000_00001_00000.dat

# ------------------------------------------------------------------
# (6) f2py => exclude submodule.o from library, but parse submodule.f90 directly
ARRAY_REPORT_FLAGS = -DF2PY_REPORT_ON_ARRAY_COPY=1

# HPC objects, minus entrypoint.o, minus submodule.o
# so we avoid multiple definition of submodule
OBJS_F2PY = $(filter-out \
   $(OBJDIR)/entrypoint.o \
   $(OBJDIR)/submodule.o, \
   $(OBJS_OBJ) )

f2py: all $(OBJS_F2PY)
	@chmod +x  $(PROJECT_ROOT)/python/src/create_dummy_msvc.py
	@$(PROJECT_ROOT)/python/src/create_dummy_msvc.py
	@CFLAGS="-O2 -Wall -fPIC -march=native" $(PYTHON) -m pip install --no-cache-dir --no-binary=mpi4py mpi4py
	@echo "[ =============== Building f2py module =============== ]"
	@rm -f libmpm_std.a

	# Create static library WITHOUT submodule.o
	ar rcs libmpm_std.a $(OBJS_F2PY)

	# f2py -> parse submodule.f90
	# This ensures submodule is compiled specifically for Python,
	# while HPC side has its own submodule.o but not included in this library => no duplication
	CC=gcc CFLAGS="-std=gnu99" \
	LDFLAGS='$(FFLAGS) $(NVTXFLAGS) $(CUFFT_FLAGS) $(CUDA_FLAGS) $(ACC_FLAGS) $(PRECISION_FLAGS)' \
	f2py3 -c --fcompiler=nv --f90exec=$(FC) \
	    --f90flags='$(FFLAGS) $(NVTXFLAGS) $(CUFFT_FLAGS) $(CUDA_FLAGS) $(ACC_FLAGS) $(PRECISION_FLAGS) -I$(PWD)/obj' \
	    $(PWD)/submodule.f90 \
	    $(ARRAY_REPORT_FLAGS) $(OBJS_F2PY) --debug -m mpm_std

	@echo "[ =============== f2py build done! =============== ]"
	@mkdir -p $(LIB_DIR)
	@mkdir -p $(PY_MOD_DIR)
	@mv libmpm_std.a $(shell pwd)/lib/
	@mv mpm_std*.so $(shell pwd)/modules/

.PHONY: all clean rm exe nvtx preplot f2py
