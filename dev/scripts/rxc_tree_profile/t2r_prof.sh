#!/bin/bash
# Samples t2r_loop.R for 8 s with the macOS sampler and prints the
# share of samples by the function at the top of the stack
# (t2x_topstack.py). The raw sample file goes to $TMPDIR.
# usage: t2r_prof.sh <file.cpp> <export> <group>
here="$(cd "$(dirname "$0")" && pwd)"
tmp="${TMPDIR:-/tmp}"
log="$tmp/t2r_loop_$2_$3.log"
smp="$tmp/t2r_sample_$2_$3.txt"
rm -f "$log"
Rscript "$here/t2r_loop.R" "$1" "$2" "$3" 40 > "$log" 2>&1 &
pid=$!
until grep -q ready "$log" 2>/dev/null; do sleep 0.5; done
sleep 1
sample $pid 8 -file "$smp" > /dev/null 2>&1
kill $pid 2>/dev/null
python3 "$here/t2x_topstack.py" "$smp"
