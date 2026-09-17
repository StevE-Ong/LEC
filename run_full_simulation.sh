#!/bin/bash
# ==============================================================================
# LEC full simulation driver — modeled on postPIC's run_full_simulation.sh.
#
# Builds LEC into a target run directory, copies the input template there,
# and runs the simulation. Usage:
#
#   ./run_full_simulation.sh -o /path/to/run_dir [-n nprocs]
# ==============================================================================
set -e

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m'

usage() {
    echo "Usage: $0 -o <target_dir> [-n <nprocs>]"
    echo "  -o   output/run directory (required)"
    echo "  -n   number of MPI ranks (default: 1)"
    exit 1
}

NPROCS=1
TARGET_DIR=""
while getopts "o:n:h" opt; do
    case $opt in
        o) TARGET_DIR=$OPTARG ;;
        n) NPROCS=$OPTARG ;;
        *) usage ;;
    esac
done
[ -z "$TARGET_DIR" ] && usage

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo -e "${YELLOW}=== LEC full simulation ===${NC}"
echo "Run directory : $TARGET_DIR"
echo "MPI ranks     : $NPROCS"

# 1. Prepare run directory with the input template
mkdir -p "$TARGET_DIR"
if [ ! -f "$TARGET_DIR/input.dat" ]; then
    cp "$SCRIPT_DIR/Data/input.dat" "$TARGET_DIR/"
    echo -e "${GREEN}✓${NC} Copied Data/input.dat template"
else
    echo -e "${YELLOW}✓${NC} Using existing $TARGET_DIR/input.dat"
fi

# 2. Build into the run directory (relocatable build, postPIC style)
echo -e "${YELLOW}Building...${NC}"
make clean DIR="$TARGET_DIR" > /dev/null 2>&1 || true
make DIR="$TARGET_DIR" > "$TARGET_DIR/compile.log" 2>&1
echo -e "${GREEN}✓${NC} Build complete ($TARGET_DIR/compile.log)"

# 3. Run. NOTE: must run from the repo root until the TABLE path is made
#    relocatable — the binary resolves TABLE/vac11.dat relative to the CWD.
export LEC_TABLE_DIR="${LEC_TABLE_DIR:-$SCRIPT_DIR/TABLE}"
echo -e "${YELLOW}Running...${NC}"
echo "$TARGET_DIR" | mpirun -np "$NPROCS" "$TARGET_DIR/bin/LEC" 2>&1 | tee "$TARGET_DIR/run.log"
echo -e "${GREEN}✓${NC} Simulation finished"

# 4. Clean up build objects from the run directory
rm -rf "$TARGET_DIR/obj"

echo -e "${GREEN}=== Done. Outputs in $TARGET_DIR ===${NC}"
ls "$TARGET_DIR"
