"""Paper G, step 4: SAS PROC FREQ EXACT LRCHI (G^2) and EXACT FISHER on
every table of sas_tables_long.csv, repeated, on SAS OnDemand for
Academics through saspy (config 'oda').

Per table: one data step, then for each repeat the two tests, their
order alternating between repeats, each timed inside SAS by datetime()
around PROC FREQ alone. A test that hits MAXTIME is not repeated. Rows
are appended to the output as they are produced, with the wall-clock
time of each run, so that a dropped connection loses nothing and the
server's load over the run can be seen.

usage (from the repository root):
  ~/.venvs/saspy/bin/python analysis/scripts/g2_prototype/sas_repeat.py \\
    [repeats] [maxtime]
Output: analysis/data/derived_data/g2_prototype/sas_repeat.csv
"""
import csv
import datetime
import os
import re
import sys
from collections import OrderedDict

import saspy

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3
maxtime = int(sys.argv[2]) if len(sys.argv) > 2 else 600
base = 'analysis/data/derived_data/g2_prototype/'
out_file = base + 'sas_repeat.csv'

tables = OrderedDict()
with open(base + 'sas_tables_long.csv') as fh:
  for rec in csv.DictReader(fh):
    tables.setdefault(rec['table'], []).append(
      (int(rec['row']), int(rec['col']), int(rec['count'])))

data_tpl = '''
data t;
  input r c w @@;
  datalines;
{lines}
;
run;
'''

test_tpl = {
  'lrchi': ('LRChiSq', 'lrchi', 'XP_LRCHI'),
  'fisher': ('FishersExact', 'fisher', 'XP2_FISH'),
}

run_tpl = '''
proc datasets lib = work nolist;
  delete res;
quit;
ods select none;
ods output {ods} = res;
%let t0 = %sysfunc(datetime());
proc freq data = t;
  weight w / zeros;
  tables r * c;
  exact {kw} / maxtime = {maxtime};
run;
%let t1 = %sysfunc(datetime());
%put RESULT_T %sysevalf(&t1 - &t0);
ods select all;
data _null_;
  set res;
  if Name1 = '{name}' then put 'RESULT_P ' nValue1 best32.;
run;
'''

num = r'([-+0-9.Ee]+|\.)'
fields = ['table', 'test', 'rep', 'p_sas', 'time_s', 'note', 'wall']
new_file = not os.path.exists(out_file)
fh = open(out_file, 'a', newline = '')
w = csv.DictWriter(fh, fieldnames = fields)
if new_file:
  w.writeheader()

s = saspy.SASsession(cfgname = 'oda', results = 'TEXT')
try:
  for name, cells in tables.items():
    lines = '\n'.join('%d %d %d' % c for c in cells)
    s.submit(data_tpl.format(lines = lines), results = 'TEXT')
    capped = set()
    for rep in range(1, reps + 1):
      order = ['fisher', 'lrchi'] if rep % 2 else ['lrchi', 'fisher']
      for test in order:
        if test in capped:
          continue
        ods, kw, nm = test_tpl[test]
        wall = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        log = s.submit(run_tpl.format(ods = ods, kw = kw, name = nm,
                                      maxtime = maxtime),
                       results = 'TEXT')['LOG']
        p = re.search(r'RESULT_P\s+' + num, log)
        tm = re.search(r'RESULT_T\s+([-+0-9.Ee]+)', log)
        note = ''
        if 'MAXTIME' in log.upper() and (p is None or p.group(1) == '.'):
          note = 'maxtime'
          capped.add(test)
        if 'ERROR' in log:
          note = (note + ' error').strip()
        row = {'table': name, 'test': test, 'rep': rep,
               'p_sas': p.group(1) if p else '',
               'time_s': tm.group(1) if tm else '',
               'note': note, 'wall': wall}
        w.writerow(row)
        fh.flush()
        print(name, test, rep, row['p_sas'], row['time_s'], note,
              flush = True)
finally:
  s.endsas()
  fh.close()
