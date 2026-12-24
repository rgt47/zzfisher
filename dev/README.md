# dev: research code

Code from the development of the kernels in this package, moved here
from the research workspace `fisherexacttestrx2` on 2026-12-18 (from
its commit 616f6c2, where the earlier history of each file is). It is
excluded from the package build and, apart from the scripts listed next,
is not maintained.

## Maintained r x 2 scripts

These run against the current package. They take an installed build from
`ZZFISHER_LIB` and write to `ZZFISHER_BENCH_OUT` (default
`dev/scripts/results/`, which git ignores). Run them from any folder.

| Script in `scripts/` | What it does |
|---|---|
| `verify_net_sweep.R` | Compares `net_sweep` with `fisher.test()` and `tree_scan` |
| `verify_rx2_exactness.R` | Compares `net_sweep` with `fisher.test()`, table by table |
| `verify_rx2_exact_rational.R` | Exact p-values where those two differ most; run it after `verify_rx2_exactness.R` (needs Python 3) |
| `verify_rx2_exact_490.R` | Relative errors against 490 exact p-values |
| `benchmark_net_sweep.R` | Times `net_sweep`, a tree kernel and FEXACT on the main grid |
| `benchmark_sweep_extension.R` | Times `net_sweep` and FEXACT on larger tables |
| `benchmark_published_tables.R` | Times all three on published tables (needs `ZZFISHER_PUBLISHED`) |
| `benchmark_workspace_fallback.R` | Tables on which `fisher.test()` fails by default |
| `benchmark_wrapper_stripped.R` | Cost of the R wrappers |
| `check_timer_state.R`, `timing/check_fork_cause.R`, `timing/check_build_flags.R` | Effects of the timing setup |

`rx2_setup.R` and `rx2_bench_protocol.R` hold the shared paths and timing
protocol. `ZZFISHER_TREE` chooses the tree kernel (`scan` or `peak`) in
`benchmark_net_sweep.R`, `benchmark_published_tables.R` and
`benchmark_workspace_fallback.R`. On macOS,
start the timing scripts with `env -u MallocSpaceEfficient`.

## Short R programs

`R/tree_scan.R` (21 code lines) and `R/net_scan.R` (26) are Fisher's
exact test for r x 2 tables in base R. The first follows one partial
table at a time under exact bounds; the second also merges equivalent
partial tables. They are written to be read. The package uses the
faster C++ programs. `R/test_scan.R` tests both.

## Python reference

`python/net_scan.py` is Fisher's exact test for r x 2 tables in integer
arithmetic, in under 30 code lines. It is slow but exact, and shares no
code with the package. `python/net_exact.py` does the same for r x c
tables. `python/test_net_scan.py` and `python/test_net_exact.py` test
them.

## Julia version

`julia/net_scan.jl` (30 code lines) follows `python/net_scan.py`. It
uses integers by default and `Float64` on request, which is faster but
refuses tables with a total above about 1000. `julia/test_net_scan.jl` tests it.

## Contents

- `scripts/`: the workspace's `analysis/scripts`, in the same layout:
  benchmarks and checks of the r x 2 kernels (top level), the r x c
  network study (`rxc_net_bound_profile/`, including the prototypes,
  the switch and counter copies of NetTree, and the reviewers' scripts
  in `review_2026-12-18/`), the r x c tree study (`rxc_tree_profile/`),
  the G-squared prototype, timing studies and exploration.
- `standalone/`: a self-contained C++ build with no R dependency.
- `kernels_history/`: `rxc_net_bound2_92333d3.cpp`, NetTree before the
  insertion cap and orientation rule of 2026-12-18.

The other scripts were written against the workspace layout (output to
`analysis/data/derived_data/`, kernels in `../../../src`, the package
named `fisherexacttestrx2`) and most will not run here without
editing paths. Local paths were replaced by `<workspace>` (the
workspace root) and `<scratch>` (a temporary folder). Rendered tree
drawings (`v4_tree_*.pdf`) and copies of published papers were left
out; the drawings' Graphviz sources (`.gv`) are kept.

The maintained r x c benchmarks are in `inst/benchmarks/rxc/`.
