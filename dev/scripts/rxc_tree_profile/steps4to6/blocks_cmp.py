import subprocess
from fractions import Fraction
worst = 0
for line in open('blocks_dp.txt'):
    f, v = line.split()
    out = subprocess.run(['python3', 'exact.py', f], capture_output=True, text=True).stdout
    digits = int(out.split(':')[-1].strip())
    exact = digits / 10**25
    rel = abs(float(v) - exact) / exact
    worst = max(worst, rel)
    print(f.split('/')[-1], out.split('\n')[0], 'dp', v, 'exact', f'{exact:.17g}', 'rel', f'{rel:.2e}')
print('worst', worst)
