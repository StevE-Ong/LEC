#!/bin/bash
# Compare two LEC run directories bitwise (*.dat, LEC.log, trajectory*/data.*),
# masking wall-clock timer lines.
# Usage: etc/compare_outputs.sh <reference_dir> <test_dir>
set -u

if [ $# -ne 2 ]; then
    echo "Usage: $0 <reference_dir> <test_dir>" >&2
    exit 2
fi
ref=$1
test=$2
status=0

# In the run log (LEC.log, or output###.dat), drop the parameter-echo
# header (everything before the "Check OpenMP" line), the wall-clock lines
# (initialization time, the elapsed time of the 5 % progress lines, timer
# lines) and the PERFORMANCE SUMMARY block at the tail.
mask() {
    sed -n '/Check OpenMP/,$p' "$1" \
        | sed '/PERFORMANCE SUMMARY/,$d' \
        | grep -Ev '^ (all      |initc    |pmove    |rad      |reduction\(rad\)|others   ):' \
        | grep -v 'Initialization time:' \
        | grep -v 'QED table:' \
        | sed -E 's/\| elapsed = *[0-9.]+ s$/| elapsed = (masked)/' \
        | sed '${/^ *$/d}'
}

shopt -s nullglob
for f in "$ref"/*.dat "$ref"/LEC.lo[g] "$ref"/trajectory*/data.*; do
    base=${f#"$ref"/}
    [ "$base" = "input.dat" ] && continue
    if [ ! -f "$test/$base" ]; then
        echo "MISSING: $base"
        status=1
        continue
    fi
    case "$base" in
        output*.dat|LEC.log)
            if cmp -s <(mask "$f") <(mask "$test/$base"); then
                echo "OK (masked): $base"
            else
                echo "DIFFER: $base"
                status=1
            fi
            ;;
        *)
            if cmp -s "$f" "$test/$base"; then
                echo "OK: $base"
            else
                echo "DIFFER: $base"
                status=1
            fi
            ;;
    esac
done

if [ $status -eq 0 ]; then
    echo "RESULT: identical (timers masked)"
else
    echo "RESULT: DIFFERENCES FOUND"
fi
exit $status
