#!/bin/bash
# Compare two LEC run directories bitwise, masking wall-clock timer lines.
# Usage: etc/compare_outputs.sh <reference_dir> <test_dir>
set -u

if [ $# -ne 2 ]; then
    echo "Usage: $0 <reference_dir> <test_dir>" >&2
    exit 2
fi
ref=$1
test=$2
status=0

# In output###.dat, drop the parameter-echo header (everything before the
# "Check OpenMP" line; its format changed with the key = value parser) and
# the timing output at the tail (old timer lines or the PERFORMANCE SUMMARY
# block), which varies run to run.
mask() {
    sed -n '/Check OpenMP/,$p' "$1" \
        | sed '/PERFORMANCE SUMMARY/,$d' \
        | grep -Ev '^ (all      |initc    |pmove    |rad      |reduction\(rad\)|others   ):' \
        | sed '${/^ *$/d}'
}

for f in "$ref"/*.dat; do
    base=$(basename "$f")
    [ "$base" = "input.dat" ] && continue
    if [ ! -f "$test/$base" ]; then
        echo "MISSING: $base"
        status=1
        continue
    fi
    case "$base" in
        output*.dat)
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
