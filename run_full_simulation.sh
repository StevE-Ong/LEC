#!/bin/bash
# ==============================================================================
# LEC full simulation driver.
#
# Builds LEC into a target run directory, copies the input template there if
# none exists, runs the simulation and plots the result. Usage:
#
#   ./run_full_simulation.sh -o /path/to/run_dir [-n nprocs] [-p] [-s]
#
# Outputs in the run directory: LEC.log (run log with the 5 % progress
# lines), trajectory<i>/data.<node>, phtne###.dat, compile.log and
# lec_run.png (trajectory, energy and photon spectrum).
# ==============================================================================
set -e

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m'

usage() {
    echo "Usage: $0 -o <target_dir> [-n <nprocs>] [-p] [-s]"
    echo "  -o   output/run directory (required)"
    echo "  -n   number of MPI ranks (default: 1)"
    echo "  -p   skip the plot step"
    echo "  -s   single precision (make PRECISION=single, bin/LEC-single)"
    exit 1
}

NPROCS=1
TARGET_DIR=""
PLOT=1
PRECISION=double
EXE=LEC
while getopts "o:n:psh" opt; do
    case $opt in
        o) TARGET_DIR=$OPTARG ;;
        n) NPROCS=$OPTARG ;;
        p) PLOT=0 ;;
        s) PRECISION=single ; EXE=LEC-single ;;
        *) usage ;;
    esac
done
[ -z "$TARGET_DIR" ] && usage
if [[ ! "$NPROCS" =~ ^[1-9][0-9]*$ ]]; then
    echo -e "${RED}✗ nprocs (-n) must be a positive integer${NC}"
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
mkdir -p "$TARGET_DIR"
TARGET_DIR="$(cd "$TARGET_DIR" && pwd)"   # absolute: the binary is run from here

echo -e "${YELLOW}=== LEC full simulation ===${NC}"
echo "Run directory : $TARGET_DIR"
echo "MPI ranks     : $NPROCS"

# 1. Prepare the run directory with the input template
if [ ! -f "$TARGET_DIR/input.dat" ]; then
    cp "$SCRIPT_DIR/Data/input.dat" "$TARGET_DIR/"
    echo -e "${GREEN}✓${NC} Copied Data/input.dat template"
else
    echo -e "${YELLOW}✓${NC} Using existing $TARGET_DIR/input.dat"
fi

# 2. Build into the run directory (relocatable build).
#    make clean also removes the previous LEC.log of this run directory.
echo -e "${YELLOW}Building...${NC}"
make clean DIR="$TARGET_DIR" > /dev/null 2>&1 || true
if ! make DIR="$TARGET_DIR" PRECISION="$PRECISION" > "$TARGET_DIR/compile.log" 2>&1; then
    echo -e "${RED}✗ Build failed; last lines of $TARGET_DIR/compile.log:${NC}"
    tail -20 "$TARGET_DIR/compile.log"
    exit 1
fi
echo -e "${GREEN}✓${NC} Build complete, $PRECISION precision ($TARGET_DIR/compile.log)"

# 3. Run. The QED table is found via LEC_TABLE_DIR (set below), the run
#    dir, or ./TABLE/. Progress and the run log go to $TARGET_DIR/LEC.log.
export LEC_TABLE_DIR="${LEC_TABLE_DIR:-$SCRIPT_DIR/TABLE}"
echo -e "${YELLOW}Running...${NC}"
if ! echo "$TARGET_DIR" | mpirun -np "$NPROCS" "$TARGET_DIR/bin/$EXE"; then
    echo -e "${RED}✗ Simulation failed (see the messages above and $TARGET_DIR/LEC.log)${NC}"
    exit 1
fi
echo -e "${GREEN}✓${NC} Simulation finished"

# 4. Clean up build objects from the run directory
rm -rf "$TARGET_DIR/obj"

# 5. Plot trajectory, electron energy and photon spectrum. A missing
#    python/matplotlib only skips the plot.
if [ "$PLOT" -eq 1 ]; then
    echo -e "${YELLOW}Plotting...${NC}"
    if plot_out=$(python3 "$SCRIPT_DIR/lib/python/plot_lec_run.py" "$TARGET_DIR" \
            -o "$TARGET_DIR/lec_run.png" 2>&1); then
        echo -e "${GREEN}✓${NC} Plot written ($TARGET_DIR/lec_run.png)"
    else
        echo -e "${YELLOW}✗${NC} Plot skipped: $(echo "$plot_out" | tail -1)"
    fi
fi

echo -e "${GREEN}=== Done. Outputs in $TARGET_DIR ===${NC}"
echo "  Run log     : $TARGET_DIR/LEC.log"
echo "  Trajectories: $(ls -d "$TARGET_DIR"/trajectory* 2>/dev/null | wc -l) directories, trajectory<i>/data.<node>"
ls "$TARGET_DIR"
