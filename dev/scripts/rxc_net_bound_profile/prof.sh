#!/bin/bash
# Samples a loop of one kernel on one table group for 8 s with the
# macOS sampler, then summarizes by the function at the top of the
# stack (topstack.py) and by inclusive share (inclusive.py).
# usage: prof.sh <kernel: v4 | v4_noinl | v5> <group: mp6 | small | mid>
# The raw sample file is written to $TMPDIR, not to the repository.
here="$(cd "$(dirname "$0")" && pwd)"
tmp="${TMPDIR:-/tmp}"
log="$tmp/loop_$1_$2.log"
smp="$tmp/sample_$1_$2.txt"
Rscript "$here/loop.R" "$1" "$2" 40 > "$log" 2>&1 &
pid=$!
until grep -q ready "$log" 2>/dev/null; do sleep 0.5; done
sleep 1
sample $pid 8 -file "$smp" > /dev/null 2>&1
kill $pid 2>/dev/null
echo "sample file: $smp"
python3 "$here/topstack.py" "$smp"
python3 "$here/inclusive.py" "$smp"
