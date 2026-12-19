// Rows with equal residuals are interchangeable in the m x 2 problem:
// permuting them maps completions to completions of equal
// probability. The rows are sorted, so each group of tied rows is a
// contiguous block (same[k]: row k ties row k - 1; gstart[k]: first
// row of its block). Within a block only nonincreasing values are
// enumerated, and each canonical sequence carries the number of
// distinct orderings of its values, g! / prod(multiplicity!), built
// up one row at a time: a row at position p in its block (0-based)
// whose value extends a run of equal values to length r multiplies
// the weight by (p + 1) / r. Bounds stay valid, since the canonical
// set is a subset. A skip into S that splits a block sums the rest
// of the block canonically (group_mass); a skip at a block boundary
// adds the closed-form Vandermonde mass, because blocks entirely
// below it contribute whole orbits.
double group_mass(const RxcState& s, int k, int b, double q, int prev,
                  int run, double wgt) {
  if (!s.same[k]) return wgt * std::exp(s.base2 + q + lch(s, s.rsuf[k], b));
  const int lo = std::max(0, b - s.rsuf[k + 1]);
  const int hi = std::min(std::min(s.rho[k], b), prev);
  const int pos = k - s.gstart[k];
  double acc = 0.0;
  for (int y = lo; y <= hi; ++y) {
    const int run2 = (y == prev) ? run + 1 : 1;
    acc += group_mass(s, k + 1, b - y, q + hrow(s, k, y), y, run2,
                      wgt * (double)(pos + 1) / run2);
  }
  return acc;
}

void last_dfs(RxcState& s, int k, int b, double q, int prev, int run,
              double wgt) {
  const int w = s.a_last + 1;
  const int lo = std::max(0, b - s.rsuf[k + 1]);
  int hi = std::min(s.rho[k], b);
  const bool in_block = s.same[k];
  if (in_block && prev < hi) hi = prev;
  const int pos = k - s.gstart[k];
  for (int y = lo; y <= hi; ++y) {
    const int run2 = (in_block && y == prev) ? run + 1 : 1;
    const double wy = in_block ? wgt * (double)(pos + 1) / run2 : wgt;
    const double v = q + hrow(s, k, y);
    const int b2 = b - y;
    if (v + s.vmax[(k + 1) * w + b2] <= s.thr2) {
      if (s.same[k + 1])
        s.pval += group_mass(s, k + 1, b2, v, y, run2, wy);
      else
        s.pval += wy * std::exp(s.base2 + v + lch(s, s.rsuf[k + 1], b2));
    } else if (v + s.vmin[(k + 1) * w + b2] > s.thr2) {
      // whole subtree in U
    } else {
      last_dfs(s, k + 1, b2, v, y, run2, wy);
    }
  }
}

