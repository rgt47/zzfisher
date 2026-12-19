# Profiling harness for `tree-rxc`
*2026-11-22 10:58 PST*

Scratch kernels are generated from `src/rxc_tree_memo.cpp`; the package
source is not edited. Run everything from the repository root.

```bash
D=analysis/scripts/rxc_tree_profile
python3 $D/make_instrumented.py src/rxc_tree_memo.cpp  # rxc_plain, rxc_count
python3 $D/make_flags.py                               # rxc_flags
python3 $D/make_v1v2.py src/rxc_tree_memo.cpp          # rxc_v1, rxc_v2
Rscript $D/run_counts.R      # baseline_counts.csv
Rscript $D/run_flags.R       # flag_counts.rds (pure-subtree descents)
Rscript $D/run_order.R       # ordering.csv
Rscript $D/check_v.R         # prototypes against fisher.test
Rscript $D/time_versions.R   # pre_post_timing.csv
Rscript $D/mp5_pre.R         # problem 5, about 2 minutes
Rscript $D/extra_checks.R    # small-p check, depth_counts.csv, waste_split.csv
bash $D/prof.sh rxc_plain mp3
```

All kernels are built by `Rcpp::sourceCpp` with R's default flags
(`-g -O2` on the machine used). See
`docs/rxc_tree_improvement_plan_2026-11-22.md` for the results.
