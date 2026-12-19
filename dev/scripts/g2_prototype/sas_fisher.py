"""SAS PROC FREQ exact Fisher test (EXACT FISHER) on the same tables as
sas_lrchi.py, as a control: is SAS slow on G² only, or on Fisher's
test too?

Same timing as sas_lrchi.py: datetime() inside SAS, from before the
data step to after PROC FREQ, on SAS OnDemand for Academics.

usage (from the repository root):
  ~/.venvs/saspy/bin/python analysis/scripts/g2_prototype/sas_fisher.py \\
    [maxtime] [tables, comma-separated] [output tag]
Output: analysis/data/derived_data/g2_prototype/sas_fisher[_tag].csv
"""
import csv
import re
import sys
from collections import OrderedDict

import saspy

maxtime = int(sys.argv[1]) if len(sys.argv) > 1 else 120
only = set(sys.argv[2].split(',')) if len(sys.argv) > 2 else None
tag = '_' + sys.argv[3] if len(sys.argv) > 3 else ''
base = 'analysis/data/derived_data/g2_prototype/'

tables = OrderedDict()
with open(base + 'sas_tables_long.csv') as fh:
  for rec in csv.DictReader(fh):
    tables.setdefault(rec['table'], []).append(
      (int(rec['row']), int(rec['col']), int(rec['count'])))

code_tpl = '''
%let t0 = %sysfunc(datetime());
data t;
  input r c w @@;
  datalines;
{lines}
;
run;
ods select none;
ods output FishersExact = fe;
proc freq data = t;
  weight w / zeros;
  tables r * c;
  exact fisher / maxtime = {maxtime};
run;
%let t1 = %sysfunc(datetime());
%put RESULT_T %sysevalf(&t1 - &t0);
ods select all;
data _null_;
  set fe;
  if Name1 = 'XP2_FISH' then put 'RESULT_P ' nValue1 best32.;
run;
'''

num = r'([-+0-9.Ee]+|\.)'
out = []
s = saspy.SASsession(cfgname = 'oda', results = 'TEXT')
try:
  for name, cells in tables.items():
    if only is not None and name not in only:
      continue
    lines = '\n'.join('%d %d %d' % c for c in cells)
    res = s.submit(code_tpl.format(lines = lines, maxtime = maxtime),
                   results = 'TEXT')
    log = res['LOG']
    p = re.search(r'RESULT_P\s+' + num, log)
    tm = re.search(r'RESULT_T\s+([-+0-9.Ee]+)', log)
    note = 'maxtime' if 'MAXTIME' in log.upper() and (
      p is None or p.group(1) == '.') else ''
    if 'ERROR' in log:
      note = (note + ' error').strip()
    out.append({'table': name,
                'p_sas_fisher': p.group(1) if p else '',
                'real_time_s': tm.group(1) if tm else '',
                'note': note})
    print(name, out[-1]['p_sas_fisher'], out[-1]['real_time_s'], note,
          flush = True)
finally:
  s.endsas()

with open(base + 'sas_fisher' + tag + '.csv', 'w', newline = '') as fh:
  w = csv.DictWriter(fh, fieldnames = list(out[0].keys()))
  w.writeheader()
  w.writerows(out)
