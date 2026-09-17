# LEC environment setup — source this before building/running.
#
#   source etc/lec.profile          # CPU build (gfortran + OpenMPI)
#   source etc/lec.profile gpu      # GPU build (NVIDIA HPC SDK) -> make gpu-nvidia
#
# Module names are site-specific; adapt them on other systems.

LEC_FLAVOR=${1:-cpu}

if [ "$LEC_FLAVOR" = "gpu" ]; then
    # NVIDIA HPC SDK + matching OpenMPI (names from the local EasyBuild tree;
    # adapt on a cluster). Then: make gpu-nvidia
    module purge 2>/dev/null
    module load OpenMPI/5.0.8-nvidia-compilers-25.9-CUDA-12.9.1 2>/dev/null
    # The EasyBuild binutils ld does not search the system library dir.
    export LIBRARY_PATH="${LIBRARY_PATH:+$LIBRARY_PATH:}/usr/lib/x86_64-linux-gnu"
else
    # module purge
    # module load OpenMPI
    :
fi

# Root of the LEC checkout (directory containing this etc/)
export LEC_SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# QED tables shipped with the repository
export LEC_TABLE_DIR="$LEC_SRC/TABLE"

# Sensible OpenMP default; override per run as needed
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
