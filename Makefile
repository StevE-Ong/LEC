# ==============================================================================
# LEC build — modeled on postPIC's Makefile.
#
# Requires an MPI Fortran compiler (mpif90 wrapping gfortran).
# Optionally: source etc/lec.profile first to set up the environment.
#
# Usage:
#   make            CPU build → bin/LEC
#   make DIR=/path  build with obj/ and bin/ inside /path (relocatable builds)
#   make clean      remove generated files
# ==============================================================================

# --- Variables ---
COMPILER = mpif90
DIR ?= $(shell pwd)

# Directories
BINDIR = $(DIR)/bin
OBJDIR = $(DIR)/obj
LOADM = $(BINDIR)/LEC

# Source Files — explicit, dependency-ordered list (module providers first).
# LEC.f defines the shared modules (sim_common, mpi_common, ...) used by the
# other files, so it must be compiled first. Do not reorder; do not use make -j.
SRC_FILES = \
    src/LEC.f \
    src/laser.f \
    src/linkedlist.f \
    src/random.f \

# Object Files — located in the object directory
OBJS = $(patsubst src/%.f,$(OBJDIR)/%.o,$(SRC_FILES))

# Compilation Flags
# -fconvert=big-endian is REQUIRED: TABLE/vac11.dat is big-endian unformatted.
# -fallow-argument-mismatch is required on GCC >= 10 (MPI_ALLREDUCE calls pass
#  scalars where the interface expects arrays).
# -mcmodel=medium is required by the large static tables in random_common.
FLAGS = -O3 -fopenmp -fopt-info -mcmodel=medium -fconvert=big-endian \
        -g -fbacktrace -fbounds-check -fallow-argument-mismatch

D = -D
# Preprocessor Definitions (feature flags; none yet — GPU comes later)
DEFINES := $(DEFINE)

# --- Targets ---

# Default target: builds the CPU executable
.PHONY: all cpu
all: cpu

cpu: $(LOADM)
	@echo "------------ End of Compile (SUCCESS)--------------"

# Target for the Executable (Linking)
$(LOADM): $(OBJS) | directories
	@echo "Linking executable: $@"
	$(COMPILER) $(FLAGS) $(OBJS) -o $@

# Pattern Rule for Object Files (Compilation)
# -J$(OBJDIR) puts .mod files next to the .o files.
$(OBJDIR)/%.o: src/%.f | directories
	@echo "Compiling $< to $@"
	$(COMPILER) $(FLAGS) $(DEFINES) -ffixed-form -c $< -o $@ -J$(OBJDIR)

# Target to ensure directories exist (Prerequisite)
.PHONY: directories
directories:
	@mkdir -p $(OBJDIR) $(BINDIR)

.PHONY: clean
clean:
	@echo "Removing generated files and directories..."
	rm -rf $(OBJDIR) $(BINDIR)
	rm -f *.o *.mod
	rm -f $(DIR)/fort.*
	rm -f $(DIR)/*.log $(DIR)/cmp.lst
