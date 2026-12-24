"""Compare traced burn_cell logs for the combined PE screen."""
import csv
import json
from pathlib import Path
import re
import sys
from matrix import compare

study = Path(__file__).parent
refs = {(r['network'], r['case']): r for r in
        map(json.loads, (study / 'matrix.jsonl').read_text().splitlines())
        if r['method'] == 'VODE'}
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['network','case','mode','rhs','half_l1','relative_energy_error','delta_ye',
              'Ni56','pair_steps','chain_steps','pair_start','chain_start','status'])
for path in sorted(Path(sys.argv[1]).glob('mix*/*/pr-*-1.log')):
    case = path.name[3:-6]
    net = path.parent.name
    mode = path.parent.parent.name[3:]
    if mode not in ('plain','pair','chain','both'):
        continue
    ref = refs[net,case]
    log = path.read_text()
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {s: float(v) for s,v in re.findall(r'^(\w+) +(\S+)',final,re.M) if s in ref['X']}
    if x.keys() != ref['X'].keys() or 'integration failed' in log:
        out.writerow([net,case,mode]+['']*9+['failed'])
        continue
    trial = dict(network=net, status='ok', X=x,
                 T=float(re.search(r'- final T = +(\S+)',log)[1]),
                 energy=float(re.search(r'- added e = +(\S+)',log)[1]))
    c = compare(ref,trial)
    steps = [line.split() for line in log.splitlines() if line.startswith('cost ')]
    pair = [s[1] for s in steps if int(s[3])<0]
    chain = [s[1] for s in steps if int(s[3])>0]
    calls = sum(map(int,re.findall(r'number of f evaluations: +(\d+)',log)))
    out.writerow([net,case,mode,calls,c['tv'],c['dE'],c['dYe'],x['Ni56'],len(pair),len(chain),
                  pair[0] if pair else '',chain[0] if chain else '','ok'])
