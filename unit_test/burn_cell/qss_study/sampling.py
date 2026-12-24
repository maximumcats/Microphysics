"""Collect ordinary QSS sampling variants and compare with the frozen matrix."""
import csv
import json
from pathlib import Path
import re
import sys

study = Path(__file__).parent
refs = {(r['network'], r['case']): r['X'] for r in
        map(json.loads, (study / 'matrix.jsonl').read_text().splitlines())
        if r['method'] == 'VODE'}
writer = csv.writer(sys.stdout, lineterminator='\n')
writer.writerow(['variant','network','case','rhs','steps','half_l1','Ni56','status'])
for path in sorted(Path(sys.argv[1]).glob('*/*/pr-*-1.log')):
    case = path.name[3:-6]
    net = path.parent.name
    tag = path.parent.parent.name
    if not re.fullmatch(r'(win|sub|depth)[0-9]+',tag):
        continue
    ref = refs[net, case]
    log = path.read_text()
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {s: float(v) for s,v in re.findall(r'^(\w+) +(\S+)',final,re.M) if s in ref}
    ok = x.keys() == ref.keys() and 'integration failed' not in log
    rhs = sum(map(int,re.findall(r'number of f evaluations: +(\d+)',log)))
    steps = max(map(int,re.findall(r'number of steps taken: +([0-9]+)',log)), default=0)
    writer.writerow([tag,net,case,rhs,steps,sum(abs(x[j]-ref[j]) for j in ref)/2 if ok else '',
                     x.get('Ni56',''),'ok' if ok else 'failed'])
