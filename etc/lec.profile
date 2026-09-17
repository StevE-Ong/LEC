# LEC environment setup — source this before building/running.
#
#   source etc/lec.profile          # CPU build (gfortran + OpenMPI)
#   source etc/lec.profile gpu      # GPU build (NVIDIA HPC SDK), once available
#
# On systems with environment modules, uncomment and adapt the module lines.

LEC_FLAVOR=${1:-cpu}

if [ "$LEC_FLAVOR" = "gpu" ]; then
    # module purge
    # module load nvidia-compilers OpenMPI
    :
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
