# dev: research code

Code from the development of the kernels in this package, moved here
from the research workspace `fisherexacttestrx2` on 2026-12-18 (from
its commit 616f6c2, where the earlier history of each file is). It is
excluded from the package build and is not maintained.

- `scripts/`: the workspace's `analysis/scripts`, in the same layout:
  benchmarks and checks of the r x 2 kernels (top level), the r x c
  network study (`rxc_net_bound_profile/`, including the prototypes,
  the switch and counter copies of NetTree, and the reviewers' scripts
  in `review_2026-12-18/`), the r x c tree study (`rxc_tree_profile/`),
  the G-squared prototype, timing studies and exploration.
- `standalone/`: a self-contained C++ build with no R dependency.
- `kernels_history/`: `rxc_net_bound2_92333d3.cpp`, NetTree before the
  insertion cap and orientation rule of 2026-12-18.

The scripts were written against the workspace layout (output to
`analysis/data/derived_data/`, kernels in `../../../src`, the package
named `fisherexacttestrx2`) and most will not run here without
editing paths. Local paths were replaced by `<workspace>` (the
workspace root) and `<scratch>` (a temporary folder). Rendered tree
drawings (`v4_tree_*.pdf`) and copies of published papers were left
out; the drawings' Graphviz sources (`.gv`) are kept.

The maintained r x c benchmarks are in `inst/benchmarks/rxc/`.
