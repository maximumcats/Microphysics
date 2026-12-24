"""Compare work, composition and energy using the same VODE reference per case."""
import csv
import json
from pathlib import Path
import re
import sys
from matrix import compare

refs = {(r['network'],r['case']):r for r in
        map(json.loads, Path(__file__).with_name('matrix.jsonl').read_text().splitlines())
        if r['method']=='VODE'}
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['mode','network','case','status','rhs','VODE_rhs','ratio','half_l1','Ni56',
              'VODE_Ni56','relative_energy_error','delta_ye','jump_fraction'])
for path in sorted(Path(sys.argv[1]).glob('*/*/pr-*-1.log')):
    mode = path.parent.parent.name
    if not re.fullmatch('mixboth|sl(fine|small|single|clip|lean|tiny|medium)|ob(steady|quick|long)|prd(full|once|wide)', mode):
        continue
    net, case = path.parent.name, path.name[3:-6]
    ref = refs[net,case]
    log = path.read_text()
    calls = sum(map(int,re.findall(r'number of f evaluations: +(\d+)',log)))
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {s: float(v) for s,v in re.findall(r'^(\w+) +(\S+)',final,re.M) if s in ref['X']}
    if x.keys()!=ref['X'].keys() or 'integration failed' in log:
        out.writerow([mode,net,case,'failed',calls,ref['calls']]+['']*7)
        continue
    trial = dict(network=net, status='ok', X=x,
                 T=float(re.search(r'- final T = +(\S+)',log)[1]),
                 energy=float(re.search(r'- added e = +(\S+)',log)[1]))
    c = compare(ref,trial)
    jump = sum(float(s.split()[2]) for s in log.splitlines() if s.startswith('jump '))
    duration = float(re.search(r'Maximum Time \(s\): +(\S+)',log)[1])
    out.writerow([mode,net,case,'ok',calls,ref['calls'],calls/ref['calls'],c['tv'],x['Ni56'],
                  ref['X']['Ni56'],c['dE'],c['dYe'],jump/duration])
