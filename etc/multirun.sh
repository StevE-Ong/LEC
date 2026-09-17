#!/bin/bash
# Run LEC over a numbered series of run directories, e.g. Data1 .. Data6.
#
#   etc/multirun.sh -p /path/to/Data -s 1 -e 6 [-n nprocs]
#
# runs /path/to/Data1 ... /path/to/Data6, each containing an input.dat.
set -e

usage() {
    echo "Usage: $0 -p <dir_prefix> -s <first> -e <last> [-n <nprocs>]"
    exit 1
}

NPROCS=1
PREFIX="" ; FIRST="" ; LAST=""
while getopts "p:s:e:n:h" opt; do
    case $opt in
        p) PREFIX=$OPTARG ;;
        s) FIRST=$OPTARG ;;
        e) LAST=$OPTARG ;;
        n) NPROCS=$OPTARG ;;
        *) usage ;;
    esac
done
[ -z "$PREFIX" ] || [ -z "$FIRST" ] || [ -z "$LAST" ] && usage

LEC_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export LEC_TABLE_DIR="${LEC_TABLE_DIR:-$LEC_ROOT/TABLE}"

for i in $(seq "$FIRST" "$LAST"); do
    echo "Running simulation $i: $PREFIX$i"
    echo "$PREFIX$i" | mpirun -np "$NPROCS" "$LEC_ROOT/bin/LEC"
done
