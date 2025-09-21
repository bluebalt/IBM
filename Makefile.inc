# Makefile.inc

# --- Compiler Selection ---
# Use the MPI Fortran wrapper (e.g., mpif90 for Intel MPI/OpenMPI, mpich)
FC = mpif90

# --- Build Type ---
# Set the build type: 'debug' or 'release' (default)
# Can be overridden from the command line, e.g., make BUILD_TYPE=debug all
BUILD_TYPE ?= release

# --- Common Compiler Flags ---
# Flags used for both debug and release builds
FFLAGS_COMMON := \
    -Mpreprocess      \
    -Kieee            \
    -fPIC             \
    -Minform=warn       # Report warning-level informational messages

# --- Debug Specific Flags ---
FFLAGS_DEBUG := \
    -O0               \
    -g                \
    -traceback        \
    -C                \
    -Mchkstk            # Check for stack overflows at runtime
#   -Mcoff            # (Intel specific?) Generate COFF symbol table info - Might be less relevant now.
#   -gpu=debug        # (NVIDIA HPC SDK specific?) Enable GPU debugging features - Keep if relevant

# --- Release (Optimized) Specific Flags ---
FFLAGS_RELEASE := \
    -O4                  \
    -tp=native           \
    -fast                \
    -Mlarge_arrays       \
    -Minfo=opt,loop,vect
#   -fortranlibs      # Link necessary Fortran runtime libraries (often handled automatically by mpif90)

# --- Set Final Compiler Flags based on BUILD_TYPE ---
ifeq ($(BUILD_TYPE), debug)
    FFLAGS := $(FFLAGS_COMMON) $(FFLAGS_DEBUG)
    BUILD_INFO_MSG = "--- Building in DEBUG mode ---"
else
    # Default to release build
    FFLAGS := $(FFLAGS_COMMON) $(FFLAGS_RELEASE)
    BUILD_TYPE := release # Ensure BUILD_TYPE is set to 'release'
    BUILD_INFO_MSG = "--- Building in RELEASE mode (Optimized) ---"
endif

# Print build mode info (only once per top-level make invocation)
# The $(if $(filter $(MAKECMDGOALS),all build_src), ...) ensures this message
# only prints during main build targets, not during 'clean' or simple executions.
$(if $(filter all build_src,$(MAKECMDGOALS)),$(info $(BUILD_INFO_MSG)))

# Export variables so they are available to sub-makes invoked via $(MAKE) -C ...
export FC FFLAGS BUILD_TYPE