// rx2_net_sweep_log.cpp
// Earlier version of rx2_net_sweep.cpp, which works with logarithms.
// Kept as an internal reference; no exported function uses it.
//
// State-sweep kernel for Fisher's exact test on m x 2 tables:
// Mehta-Patel-Joe-Clarkson-Requena specialized to two columns, with
// the hashing replaced by dense arrays. Implements the design of
// docs/c2_separability_whitepaper_2026-08-04.md, Sections 3B and
// 3B.1:
//
//   - States are (stage k, spent budget a); the sweep proceeds
//     stage by stage, never revisiting a state (Mehta-Patel 1983).
//   - At each state, the paths reaching it are aggregated into
//     classes by prefix log-mass q, merged within a tight epsilon
//     (the PAST device of Clarkson-Fan-Joe 1993); classes sorted
//     by q classify into three contiguous runs by the monotone
//     tests of Proposition 6D, using the exact suffix extrema
//     maxh/minh of the c = 2 separability DP.
//   - A class entirely in the significance region S contributes
//     (class weight) x (total suffix mass) in O(1), the suffix
//     mass being closed-form by Vandermonde. A class entirely in
//     the complement region U is dropped. Only straddling
//     classes propagate, per state, not per path.
//   - At the last two rows, Proposition 6I: leaf masses and their
//     prefix and suffix sums are computed once per state; each
//     class's complement completions form an interval, nested
//     across classes sorted by q, extracted by expanding two
//     pointers; each class's significance mass is the two tails
//     outside that interval, one prefix sum plus one suffix sum.
//
// The p-value is accumulated directly as the mass of S, a sum of
// non-negative terms. The earlier form p = 1 - mass(U) cancels
// catastrophically once p falls below about 1e-13 and returned 0
// or values of order 1e-14 for p-values as small as 1e-38.
//
// The class-merge epsilon is 1e-12 on the log scale: it merges
// paths whose prefix products are equal up to floating-point noise
// (the source of the measured 1.6-13x multiplicity, chiefly tied
// margins) without merging genuinely distinct masses, so exactness
// against a complete-enumeration oracle is preserved. FEXACT's own
// tolerance enters only through the significance threshold
// log_thresh = log p_obs + log1p(tol), exactly as in the tree
// kernel.
//
// No fixed workspace: storage grows with the live class count.

#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

namespace {

struct ClassEntry {
  double q;   // prefix log-mass: sum_{i < k} h_i(y_i)
  double w;   // linear multiplicity relative to q (paths merged in)
};

struct SweepState {
  int m, n;
  std::vector<int> r;          // row margins, sorted ascending
  int c1;                      // smaller column margin (budget)
  double log_const;
  double log_thresh;
  std::vector<double> lfact;   // lfact[v] = log v!
  std::vector<double> maxh;    // (m+1) x (c1+1) exact suffix maxima
  std::vector<double> minh;
  std::vector<int> suffix_r;   // suffix_r[k] = sum_{i >= k} r[i]
  std::vector<double> slf;     // slf[k] = sum_{i >= k} lfact[r[i]]
  int acap;                    // c1 + 1
  double acc;                  // accumulated mass of S (linear)
};

inline double h_term(const SweepState& s, int k, int y) {
  return -s.lfact[y] - s.lfact[s.r[k] - y];
}

inline double lchoose_lf(const SweepState& s, int nn, int kk) {
  return s.lfact[nn] - s.lfact[kk] - s.lfact[nn - kk];
}

// Exact suffix extrema of sum h_i under a budget, by backward DP
// (same construction as the redesigned tree kernel). The row term
// h_k(y) depends on (k, y) only, so it is tabulated once per row
// rather than recomputed inside the budget loop.
void build_extrema(SweepState& s) {
  int m = s.m, acap = s.acap;
  s.maxh.assign((size_t)(m + 1) * acap, -INFINITY);
  s.minh.assign((size_t)(m + 1) * acap, INFINITY);
  s.maxh[(size_t)m * acap] = 0.0;
  s.minh[(size_t)m * acap] = 0.0;
  std::vector<double> hk;
  for (int k = m - 1; k >= 0; k--) {
    const int rk = s.r[k];
    hk.resize(rk + 1);
    for (int y = 0; y <= rk; y++) hk[y] = h_term(s, k, y);
    int amax = std::min(acap - 1, s.suffix_r[k]);
    for (int a = 0; a <= amax; a++) {
      double bmax = -INFINITY, bmin = INFINITY;
      int y_lo = std::max(0, a - s.suffix_r[k + 1]);
      int y_hi = std::min(rk, a);
      for (int y = y_lo; y <= y_hi; y++) {
        const double cmx = s.maxh[(size_t)(k + 1) * acap + (a - y)];
        const double cmn = s.minh[(size_t)(k + 1) * acap + (a - y)];
        const double h = hk[y];
        if (std::isfinite(cmx) && h + cmx > bmax) bmax = h + cmx;
        if (std::isfinite(cmn) && h + cmn < bmin) bmin = h + cmn;
      }
      s.maxh[(size_t)k * acap + a] = bmax;
      s.minh[(size_t)k * acap + a] = bmin;
    }
  }
}

// Sort a state's classes by q and merge within eps;
// multiplicities combine to first order: merged entries satisfy
// |q - q_rep| <= eps, so exp(q - q_rep) is replaced by
// 1 + (q - q_rep), with relative error below eps^2 / 2 (5e-25 at
// the default eps of 1e-12, and still 6e-14 if the caller passes
// FEXACT's own 3.45e-7 grouping width). This matches the merge
// arithmetic of the general-c kernel (rxc_net_exact.cpp). The
// sort itself is the sweep's dominant cost (67 percent by stack
// sampling), but replacing it with a balanced merge of the
// per-parent sorted runs the expansion naturally produces was
// measured 13 to 20 percent slower end to end: introsort's cache
// behavior beats multi-round merge traffic at these sizes, and
// the sort should be attacked by shrinking the class lists, not
// by reordering them.
void sort_merge(std::vector<ClassEntry>& cl, double eps) {
  std::sort(cl.begin(), cl.end(),
            [](const ClassEntry& x, const ClassEntry& y) {
              return x.q < y.q;
            });
  size_t out = 0;
  for (size_t i = 0; i < cl.size(); i++) {
    if (out > 0 && cl[i].q - cl[out - 1].q <= eps) {
      cl[out - 1].w +=
        cl[i].w * (1.0 + (cl[i].q - cl[out - 1].q));
    } else {
      cl[out++] = cl[i];
    }
  }
  cl.resize(out);
}

// Children of a straddling class are classified at creation:
// dropped and bulk-subtracted children never enter the stage
// buffers, and every pushed class arrives certified straddling,
// so no stage-entry classification pass exists. The per-child
// tests use thresholds precomputed per (stage, state) as pure
// q-comparisons: a child straddles iff
//   thr_lo[b'] < q' <= thr_hi[b'],
// where thr_hi[b'] = t - log D - maxh[k+1][b'] (at or below it,
// the subtree lies in the significance region and its whole mass
// is added) and thr_lo[b'] = t - log D - minh[k+1][b'] (above it,
// the subtree lies in the complement region and is dropped).
void run_sweep(SweepState& s, double eps_merge) {
  const int c1 = s.c1;
  const int acap = s.acap;
  std::vector<std::vector<ClassEntry>> cur(c1 + 1), nxt(c1 + 1);
  std::vector<double> thr_hi(acap), thr_lo(acap), bulk_lm(acap);
  std::vector<double> hk;      // h_k(y), tabulated once per stage
  std::vector<double> flog, F, G;

  // Root classification (the only class not born from a push).
  {
    const double mx = s.maxh[c1];
    if (!std::isfinite(mx)) return;
    if (s.log_const + mx <= s.log_thresh) {
      s.acc += std::exp(s.log_const
                 + lchoose_lf(s, s.suffix_r[0], c1) - s.slf[0]);
      return;
    }
    if (s.log_const + s.minh[c1] > s.log_thresh) return;
    cur[0].push_back({0.0, 1.0});
  }

  for (int k = 0; k + 2 <= s.m; k++) {
    const bool leaf = (k + 2 == s.m);
    bool any_next = false;

    if (!leaf) {
      // Per-child-state thresholds and bulk log-masses for stage
      // k + 1, and the row term h_k(y), computed once per stage.
      const double* nxt_max = &s.maxh[(size_t)(k + 1) * acap];
      const double* nxt_min = &s.minh[(size_t)(k + 1) * acap];
      const double off = s.log_thresh - s.log_const;
      for (int b = 0; b <= std::min(c1, s.suffix_r[k + 1]); b++) {
        thr_hi[b] = std::isfinite(nxt_max[b])
                    ? off - nxt_max[b] : INFINITY;
        thr_lo[b] = std::isfinite(nxt_min[b])
                    ? off - nxt_min[b] : INFINITY;
        bulk_lm[b] = s.log_const
                   + lchoose_lf(s, s.suffix_r[k + 1], b)
                   - s.slf[k + 1];
      }
      hk.resize(s.r[k] + 1);
      for (int y = 0; y <= s.r[k]; y++) hk[y] = h_term(s, k, y);
    }

    for (int a = 0; a <= c1; a++) {
      std::vector<ClassEntry>& cl = cur[a];
      if (cl.empty()) continue;
      const int b = c1 - a;

      sort_merge(cl, eps_merge);

      if (!leaf) {
        // Expand each straddling class; classify children at
        // creation time.
        const int y_lo = std::max(0, b - s.suffix_r[k + 1]);
        const int y_hi = std::min(s.r[k], b);
        for (const ClassEntry& e : cl) {
          for (int y = y_lo; y <= y_hi; y++) {
            const double q = e.q + hk[y];
            const int bc = b - y;
            if (q <= thr_hi[bc]) {                  // all in S
              s.acc += e.w * std::exp(q + bulk_lm[bc]);
              continue;
            }
            if (q > thr_lo[bc]) continue;           // all in U
            nxt[a + y].push_back({q, e.w});
            any_next = true;
          }
        }
        cl.clear();
        continue;
      }

      // Two rows remain: Proposition 6I. Leaf masses with prefix
      // sums F and suffix sums G once per state; nested complement
      // intervals by expanding two pointers over classes sorted
      // ascending in q. The significance mass of a class is the
      // two tails F[lo] + G[hi + 1], each a sum of non-negative
      // terms, never a difference of sums.
      const int y_lo_st = std::max(0, b - s.r[k + 1]);
      const int y_hi_st = std::min(s.r[k], b);
      const int L = y_hi_st - y_lo_st + 1;   // leaf window width
      flog.resize(L);
      F.resize(L + 1);
      G.resize(L + 1);
      // Leaf masses are stored relative to the largest, fmax, and
      // fmax is folded back into the exponent of each class's
      // factor. Unscaled, exp(base) overflows and the leaf masses
      // underflow once a row margin is a few hundred, and their
      // product is inf * 0 = NaN (a 3 x 2 table with a row margin
      // of 248 did exactly this).
      for (int y = y_lo_st; y <= y_hi_st; y++)
        flog[y - y_lo_st] = h_term(s, k, y) + h_term(s, k + 1, b - y);
      const int ym = (int)(std::max_element(flog.begin(),
                           flog.end()) - flog.begin());
      const double fmax = flog[ym];
      F[0] = 0.0;
      for (int j = 0; j < L; j++) {
        const double fe = std::exp(flog[j] - fmax);
        G[j] = fe;
        F[j + 1] = F[j] + fe;
      }
      G[L] = 0.0;
      for (int j = L - 1; j >= 0; j--) G[j] += G[j + 1];
      int cur_lo = ym + 1, cur_hi = ym;   // empty
      for (const ClassEntry& e : cl) {
        const double base = s.log_const + e.q;
        const double c = s.log_thresh - base;
        const double scale = e.w * std::exp(base + fmax);
        if (cur_hi < cur_lo) {
          if (flog[ym] > c) { cur_lo = ym; cur_hi = ym; }
        }
        if (cur_hi >= cur_lo) {
          while (cur_lo > 0 && flog[cur_lo - 1] > c) cur_lo--;
          while (cur_hi < L - 1 && flog[cur_hi + 1] > c) cur_hi++;
          s.acc += scale * (F[cur_lo] + G[cur_hi + 1]);
        } else {
          s.acc += scale * F[L];
        }
      }
      cl.clear();
    }

    if (!any_next) break;
    std::swap(cur, nxt);
  }
}

}  // anonymous namespace

// eps_merge: class-merge width on the log scale. The default
// 1e-12 merges only floating-point ties and preserves exactness.
// FEXACT's own grouping width is its tolerance 3.45254e-7; passing
// that reproduces FEXACT's aggregation semantics at the cost of a
// bounded relative error of the same order in the merged masses.
// [[Rcpp::export(name = ".rx2_net_sweep_log_cpp")]]
double rx2_net_sweep_log_cpp(IntegerMatrix dat,
                         double eps_merge = 1e-12) {
  SweepState s;
  s.m = dat.nrow();
  if (dat.ncol() != 2)
    Rcpp::stop("dat must have exactly 2 columns");
  if (s.m < 2) return 1.0;

  std::vector<int> r_unsorted(s.m);
  int col_sum0 = 0, col_sum1 = 0;
  s.n = 0;
  for (int i = 0; i < s.m; i++) {
    const int y0 = dat(i, 0), y1 = dat(i, 1);
    if (y0 < 0 || y1 < 0)
      Rcpp::stop("dat entries must be non-negative");
    r_unsorted[i] = y0 + y1;
    s.n += r_unsorted[i];
    col_sum0 += y0;
    col_sum1 += y1;
  }
  const bool flipped = col_sum0 > col_sum1;
  s.c1 = flipped ? col_sum1 : col_sum0;
  const int c2 = s.n - s.c1;
  s.acap = s.c1 + 1;

  std::vector<int> order(s.m);
  for (int i = 0; i < s.m; i++) order[i] = i;
  std::sort(order.begin(), order.end(), [&](int x, int y) {
    return r_unsorted[x] < r_unsorted[y];
  });
  s.r.resize(s.m);
  std::vector<int> y_obs(s.m);
  for (int i = 0; i < s.m; i++) {
    s.r[i] = r_unsorted[order[i]];
    y_obs[i] = flipped ? dat(order[i], 1) : dat(order[i], 0);
  }

  s.suffix_r.assign(s.m + 1, 0);
  for (int i = s.m - 1; i >= 0; i--)
    s.suffix_r[i] = s.suffix_r[i + 1] + s.r[i];

  s.lfact.assign(s.n + 1, 0.0);
  for (int v = 1; v <= s.n; v++)
    s.lfact[v] = s.lfact[v - 1] + std::log((double)v);

  s.slf.assign(s.m + 1, 0.0);
  for (int i = s.m - 1; i >= 0; i--)
    s.slf[i] = s.slf[i + 1] + s.lfact[s.r[i]];

  s.log_const = s.slf[0] + s.lfact[s.c1] + s.lfact[c2]
              - s.lfact[s.n];

  double log_p_obs = s.log_const;
  for (int i = 0; i < s.m; i++)
    log_p_obs += -s.lfact[y_obs[i]] - s.lfact[s.r[i] - y_obs[i]];
  s.log_thresh = log_p_obs + std::log1p(3.45254e-7);

  build_extrema(s);

  s.acc = 0.0;
  run_sweep(s, eps_merge);

  double pval = s.acc;
  if (pval > 1.0) pval = 1.0;
  return pval;
}
