# LEC environment setup — source this before building/running.
#
#   source etc/lec.profile          # gfortran + OpenMPI
#
# Module names are site-specific; adapt them on other systems.

# module purge
# module load OpenMPI

# Root of the LEC checkout (directory containing this etc/)
export LEC_SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# QED tables shipped with the repository
export LEC_TABLE_DIR="$LEC_SRC/TABLE"

# Sensible OpenMP default; override per run as needed
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
