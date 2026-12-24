"""Report shared-alpha burn_cell runs. See shared_alpha.md for build and controls."""
import csv
import json
from pathlib import Path
import re
import sys


study = Path(__file__).parent
refs = {(r['network'], r['case']): r for r in
        map(json.loads, (study / 'matrix.jsonl').read_text().splitlines())
        if r['method'] == 'VODE'}
totals = '--totals' in sys.argv[2:]
variant = r'(refresh)?(gross|net)' if totals else r'(end|stagecheck|check)?(avg|shared)'
writer = csv.writer(sys.stdout, lineterminator='\n')
writer.writerow(['variant', 'network', 'case', 'steps', 'rhs', 'pe_steps',
                 'max_pe_mass_drift', 'Ni56', 'VODE_Ni56', 'half_l1', 'status'])


def number(log, key):
    match = re.search(re.escape(key) + r'\s+(\d+)', log)
    return match[1] if match else ''


for path in sorted(Path(sys.argv[1]).glob('*/*/pr-*-1.log')):
    case = path.name[3:-6]
    net = path.parent.name
    tag = path.parent.parent.name
    if case not in ('mott', 'relax', 'cool', 'warm'):
        continue
    if totals and net not in ('aprox13', 'aprox19', 'aprox21'):
        continue
    if tag != 'diag' and not re.fullmatch(variant + r'-[0-9]+-[.0-9]+', tag):
        continue
    ref = refs[net, case]['X']
    log = path.read_text()
    peaks = [float(line.split()[3]) for line in log.splitlines() if line.startswith('acceptedPE ')]
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {s: float(v) for s, v in re.findall(r'^(\w+) +(\S+)', final, re.M) if s in ref}
    ok = x.keys() == ref.keys() and 'integration failed' not in log
    error = sum(abs(x[k]-ref[k]) for k in ref)/2 if ok else ''
    writer.writerow(['QSS' if tag == 'diag' else tag, net, case,
                     number(log, 'number of steps taken:'), number(log, 'number of f evaluations:'),
                     len(peaks), max(peaks, default=''), x.get('Ni56',''), ref['Ni56'],
                     error, 'ok' if ok else 'failed'])
