// Enumeration of the G^2 tail with Neumaier-compensated summation of
// the probabilities, to separate rounding in the plain enumerator from
// error in the network.
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

struct E {
  std::vector<int> r, c, res;
  std::vector<double> lf, sf;
  int m, k;
  double room, log_k, s = 0.0, comp = 0.0;
  void add(double v) {
    const double t = s + v;
    if (std::fabs(s) >= std::fabs(v)) comp += (s - t) + v;
    else comp += (v - t) + s;
    s = t;
  }
  void col(int j, double st, double lp) {
    if (j == k - 1) {
      for (int i = 0; i < m; ++i) { st += sf[res[i]]; lp -= lf[res[i]]; }
      if (-st <= room) add(std::exp(lp + log_k));
      return;
    }
    cell(j, 0, c[j], st, lp);
  }
  void cell(int j, int i, int left, double st, double lp) {
    if (i == m - 1) {
      if (left > res[i]) return;
      res[i] -= left;
      col(j + 1, st + sf[left], lp - lf[left]);
      res[i] += left;
      return;
    }
    const int hi = std::min(res[i], left);
    for (int v = 0; v <= hi; ++v) {
      res[i] -= v;
      cell(j, i + 1, left - v, st + sf[v], lp - lf[v]);
      res[i] += v;
    }
  }
};

// [[Rcpp::export]]
double enum_kahan(IntegerMatrix dat) {
  E e;
  e.m = dat.nrow();
  e.k = dat.ncol();
  int n = 0;
  for (int i = 0; i < e.m; ++i) {
    int s = 0;
    for (int j = 0; j < e.k; ++j) s += dat(i, j);
    e.r.push_back(s);
    n += s;
  }
  for (int j = 0; j < e.k; ++j) {
    int s = 0;
    for (int i = 0; i < e.m; ++i) s += dat(i, j);
    e.c.push_back(s);
  }
  e.lf.assign(n + 2, 0.0);
  e.sf.assign(n + 2, 0.0);
  for (int v = 1; v <= n + 1; ++v) e.lf[v] = std::lgamma(v + 1.0);
  for (int v = 0; v <= n + 1; ++v)
    e.sf[v] = v > 1 ? v * std::log((double)v) : 0.0;
  e.log_k = -e.lf[n];
  for (int v : e.r) e.log_k += e.lf[v];
  for (int v : e.c) e.log_k += e.lf[v];
  e.room = 1e-7;
  for (int v : dat) e.room -= e.sf[v];
  e.res = e.r;
  e.col(0, 0.0, 0.0);
  return e.s + e.comp;
}
