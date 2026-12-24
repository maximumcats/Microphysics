"""Summarize per-step controller traces alongside frozen VODE results."""
import csv
import json
from pathlib import Path
import re
import sys

refs = {(r['network'], r['case']): r['X'] for r in
        map(json.loads, Path(__file__).with_name('matrix.jsonl').read_text().splitlines())
        if r['method'] == 'VODE'}
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['variant','network','case','rhs','half_l1','Ni56','pe_steps','pe_calls',
              'wide_steps','wide_calls','sample_failures','target_cuts','status'])
for path in sorted(Path(sys.argv[1]).glob('ctl*/*/pr-*-1.log')):
    case = path.name[3:-6]
    net = path.parent.name
    tag = path.parent.parent.name[3:]
    ref = refs[net, case]
    log = path.read_text()
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {s: float(v) for s,v in re.findall(r'^(\w+) +(\S+)',final,re.M) if s in ref}
    ok = x.keys() == ref.keys() and 'integration failed' not in log
    steps = [list(map(int, line.split()[3:])) for line in log.splitlines() if line.startswith('cost ')]
    pe = [s for s in steps if s[0]]
    wide = [s for s in steps if s[4]>1]
    calls = sum(map(int,re.findall(r'number of f evaluations: +(\d+)',log)))
    out.writerow([tag,net,case,calls,sum(abs(x[j]-ref[j]) for j in ref)/2 if ok else '',
                  x.get('Ni56',''),len(pe),sum(s[1] for s in pe),len(wide),sum(s[1] for s in wide),
                  sum(s[2] for s in steps),sum(s[3] for s in steps),'ok' if ok else 'failed'])
