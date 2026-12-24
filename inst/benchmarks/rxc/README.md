# r x c benchmark suite

Timing runs behind the r x c network results (net_tree, net_only, the
earlier network versions and FEXACT). Run them from a source checkout
of zzfisher: they compile kernels from `src/` with `Rcpp::sourceCpp`,
and some load the installed package (set `ZZFISHER_LIB` to the library
holding an optimized install; R CMD INSTALL compiles with -O2,
`pkgload::load_all` does not).

Results go to `$ZZFISHER_BENCH_OUT`, by default `results/` in this
folder. Run one script at a time on a quiet machine.

| Script | What it times |
|---|---|
| `tree_steps_time.R` | Each tree step of net_tree switched off (`nettree_switch.cpp`), net_only, net_tree, version 4 and FEXACT, on the grid, classical, wide, larger and published tables |
| `vseq_time.R` | Network versions 1 to 5 and net_only against FEXACT |
| `v5x_heavy3.R` | net_only, net_tree and FEXACT on twenty larger tables |
| `v5_hard_tables.R` | Two tables on which FEXACT is documented to fail or to be slow |

`tables.R` and `v5x_tables.R` define the table sets; `v5x_cand3.cpp`
is an earlier copy of net_tree kept for comparison.
