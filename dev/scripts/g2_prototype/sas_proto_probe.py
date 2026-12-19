"""Can SAS OnDemand for Academics run our own C code?

Probe 1: PROC PROTO with inline C (EXTERNC ... EXTERNCEND), wrapped by
PROC FCMP and called from a DATA step. The function sums log(v) for
v = 1..n, so the answer (log n!) can be checked against lgamma.

Probe 2: whether the session can see a shell (XCMD), which decides
whether a compiled shared library could be built or loaded there.

Prints the relevant log lines. No data are written.

usage: ~/.venvs/saspy/bin/python analysis/scripts/g2_prototype/sas_proto_probe.py
"""
import saspy

probe1 = '''
proc proto package = work.probe.c;
  double logfact(int n);
  externc logfact;
  double logfact(int n) {
    double s = 0.0;
    int v;
    for (v = 2; v <= n; v++) s += log((double)v);
    return s;
  }
  externcend;
run;
options cmplib = work.probe;
proc fcmp outlib = work.probe.f;
  function lf(n);
    return (logfact(n));
  endsub;
run;
options cmplib = (work.probe);
data _null_;
  a = lf(30);
  b = lgamma(31);
  put 'RESULT_PROTO ' a best32. ' ' b best32.;
run;
'''

probe2 = '''
%put RESULT_XCMD %sysfunc(getoption(xcmd));
%put RESULT_SYSSCP &sysscp &sysscpl;
'''

s = saspy.SASsession(cfgname = 'oda', results = 'TEXT')
try:
  for name, code in (('proto', probe1), ('xcmd', probe2)):
    log = s.submit(code, results = 'TEXT')['LOG']
    keep = [l for l in log.splitlines()
            if 'RESULT_' in l or 'ERROR' in l or 'WARNING' in l]
    print('---', name)
    print('\n'.join(keep) if keep else log[-3000:])
finally:
  s.endsas()
