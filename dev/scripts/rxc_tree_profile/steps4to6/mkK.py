import sys
for v in ['s1', 's6']:
    s = open(f'rxc_{v}.cpp').read()
    ks = '''struct KSum {
  double sum = 0.0, comp = 0.0;
  KSum& operator=(double x) { sum = x; comp = 0.0; return *this; }
  KSum& operator+=(double x) {
    const double t = sum + x;
    if (std::fabs(sum) >= std::fabs(x)) comp += (sum - t) + x; else comp += (x - t) + sum;
    sum = t; return *this;
  }
  operator double() const { return sum + comp; }
};
struct RxcState {'''
    s = s.replace('struct RxcState {', ks, 1)
    s = s.replace('  double pval;  ', '  KSum pval;  ')
    s = s.replace('return s.pval;', 'return (double)s.pval;')
    s = s.replace('if (s.pval > 1.0) s.pval = 1.0;', 'if ((double)s.pval > 1.0) s.pval = 1.0;')
    assert 'KSum pval' in s
    open(f'rxc_{v}L.cpp', 'w').write(s)
