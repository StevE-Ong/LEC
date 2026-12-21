# ==============================================================================
# LEC build.
#
# Requires an MPI Fortran compiler (mpif90 wrapping gfortran).
# Optionally: source etc/lec.profile first to set up the environment.
#
# Usage:
#   make            CPU build → bin/LEC (double precision)
#   make PRECISION=single   single-precision build → bin/LEC-single
#                   (objects in obj/single)
#   make DIR=/path  build with obj/ and bin/ inside /path (relocatable builds)
#   make clean      remove generated files
# ==============================================================================

# --- Variables ---
COMPILER = mpif90
DIR ?= $(shell pwd)

# Floating-point precision of all REAL data: double (default) or single
PRECISION ?= double
ifeq ($(PRECISION),single)
  PSUFFIX = -single
  PSUBDIR = /single
else ifeq ($(PRECISION),double)
  PSUFFIX =
  PSUBDIR =
else
  $(error PRECISION must be single or double, not '$(PRECISION)')
endif

# Directories (a single-precision build keeps its objects apart, so the two
# builds never mix .mod files)
BINDIR = $(DIR)/bin
OBJDIR = $(DIR)/obj$(PSUBDIR)
LOADM = $(BINDIR)/LEC$(PSUFFIX)

# Source Files — explicit, dependency-ordered list (module providers first).
# modules.F90 provides the shared global-state modules and must come first;
# main.F90 is last. Do not reorder; do not use make -j.
# Each object also depends on the object before it (see below), so editing a
# module rebuilds every later file that might USE it.
SRC_FILES = \
    src/modules.F90 \
    src/IO.F90 \
    src/profile.F90 \
    src/random.F90 \
    src/laser.F90 \
    src/diagnostic.F90 \
    src/setup.F90 \
    src/radiation.F90 \
    src/push.F90 \
    src/pairs.F90 \
    src/main.F90 \

# Object Files — located in the object directory
OBJS = $(patsubst src/%.F90,$(OBJDIR)/%.o,$(SRC_FILES))

# Compilation Flags
# -mcmodel=medium is required by the large static tables in random_common.
# (No -fconvert: TABLE/qed_table.dat is opened with convert='big_endian'.
#  No -fallow-argument-mismatch: MPI is used via USE mpi.)
FLAGS = -O3 -fopenmp -fopt-info -mcmodel=medium \
        -g -fbacktrace -fbounds-check

D = -D
# Preprocessor Definitions
DEFINES := $(DEFINE)
ifeq ($(PRECISION),single)
  DEFINES += $(D)SINGLE_PRECISION
endif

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
$(OBJDIR)/%.o: src/%.F90 | directories
	@echo "Compiling $< to $@"
	$(COMPILER) $(FLAGS) $(DEFINES) -c $< -o $@ -J$(OBJDIR)

# Chain dependencies: obj(n) depends on obj(n-1). There is no automatic
# Fortran module dependency tracking, and a stale .o compiled against an old
# .mod (e.g. a changed string length) links fine but misbehaves at runtime.
define chain_dep
$(word $(1),$(OBJS)): $(word $(shell expr $(1) - 1),$(OBJS))
endef
$(foreach n,$(wordlist 2,$(words $(OBJS)),$(shell seq 1 $(words $(OBJS)))),$(eval $(call chain_dep,$(n))))

# Target to ensure directories exist (Prerequisite)
.PHONY: directories
directories:
	@mkdir -p $(OBJDIR) $(BINDIR)

.PHONY: clean
clean:
	@echo "Removing generated files and directories..."
	rm -rf $(DIR)/obj $(BINDIR)
	rm -f *.o *.mod
	rm -f $(DIR)/fort.*
	rm -f $(DIR)/*.log $(DIR)/cmp.lst
