#!/bin/bash
# Sample a kernel with the macOS profiler. Run from the repository root:
#   bash analysis/scripts/rxc_tree_profile/prof.sh rxc_plain mp3
D=analysis/scripts/rxc_tree_profile
Rscript $D/prof_run.R "$1" "$2" 40 > "$D/run_$1.log" 2>&1 &
pid=$!
until grep -q ready "$D/run_$1.log" 2>/dev/null; do sleep 0.5; done
sleep 1
sample $pid 8 -file "$D/sample_$1_$2.txt" > /dev/null 2>&1
kill $pid 2>/dev/null
grep -A 30 'Sort by top of stack' "$D/sample_$1_$2.txt" | head -24
