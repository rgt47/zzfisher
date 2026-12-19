# Evidence for plan steps 4 to 6 of `tree-rxc-dp`
*2026-11-23 12:09 PST*

Scripts and outputs behind Section 8.5 of
`docs/rxc_tree_improvement_plan_2026-11-22.md`. The scripts were run
from a scratch directory and carry its absolute path in `S`; set `S`
to a directory holding the variant `.cpp` files (`rxc_s1.cpp` etc.,
regenerated from `src/rxc_tree_dp.cpp` at the matching step) and an
optimized install in `S/o2lib` to rerun them. Variants are compiled
by `Rcpp::sourceCpp` with R's default flags (`-O2`).

Variant labels: `s1` step 1; `s4` step 4; `s45` steps 4 and 5; `s5`
step 5 alone; `s6a` steps 4, 5 and sorted last-column rows; `s6` plus
tied pairs; `s7` plus compensated summation (the committed form); `s8`
full tie groups (rejected, `rxc_tree_dp_fullgroup_rejected.cpp`).

| Question | Script | Output |
|---|---|---|
| Time under 12 orderings | `order_time.R` (`train`, `holdout`) | `order_time_*.csv` |
| Orientation proxies | `analyze_order.R`, `proxy.R`, `orient_data.R`, `proxy2.R` | `orient_data.csv` |
| Step 4 and U2 on a fresh set | `validate.R` | `validate.csv` |
| U2 validity (brute force at every U2-only skip) | `rxc_s5dbg.cpp`, `dbg495.R` | console |
| Attribution on the fixed set | `variants.R time ...` | `attrib_45.csv`, `attrib_6.csv`, `attrib_7.csv`, `attrib_8.csv` |
| Tie prevalence and node counts | `make_pair_count.py`, `pairs.R` | `tie_share.csv`, `pair_share.csv` |
| Step 6 and full groups on the fresh set | `validate6.R` | `validate6.csv` |
| Exact rational p-values | `exact.py`, `blocks.R`, `blocks_cmp.py` | console |
| Compensated summation variants | `mkK.py` | console |
