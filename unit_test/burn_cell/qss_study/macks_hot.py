"""Run hot aprox13 through a second, higher step ceiling."""
import csv
import re
import subprocess
import sys
from pathlib import Path
from matrix import CASES, species, compare
import json

net = 'aprox13'
ref = next(r for r in map(json.loads, Path(__file__).with_name('matrix.jsonl').read_text().splitlines())
           if r['network'] == net and r['case'] == 'hot' and r.get('variant', r['method']) == 'VODE')
temp, rho, end, _, comp = CASES['hot']
writer = csv.writer(sys.stdout, lineterminator='\n')
writer.writerow(['method', 'budget', 'status', 'steps', 'rhs', 'time_fraction', 'Ni56', 'half_l1'])
for method in sys.argv[2:]:
    for budget in [3000, 30000]:
        cmd = ['./main3d.llvm.ex', 'inputs_aprox13', 'unit_test.tfirst=0', 'unit_test.nsteps=1',
               'integrator.burner_verbose=1', f'integrator.ode_max_steps={budget}',
               'integrator.call_eos_in_rhs=1', 'amrex.signal_handling=0',
               f'unit_test.temperature={temp}', f'unit_test.density={rho}', f'unit_test.tmax={end}']
        cmd.extend(f'unit_test.X{i}={comp.get(s,0)}' for i,s in enumerate(species(net),1))
        proc = subprocess.run(cmd, cwd=Path(sys.argv[1])/method/net/'QSS', capture_output=True, text=True,timeout=120)
        log=proc.stdout
        def value(label):
            return re.search('^'+label+r' *([\d.eE+-]+)', log, re.M)[1]
        steps = int(value('number of steps taken:'))
        calls = int(value('number of f evaluations:'))
        if proc.returncode:
            assert 'integration failed in net' in log, log[-500:]
            writer.writerow([method,budget,'failed',steps,calls,float(value('time ='))/end,'',''])
        else:
            final=log.split('new mass fractions:')[-1].partition('species creation rates:')[0]
            x={k:float(v) for k,v in re.findall(r'^(\w+) +(\S+)',final,re.M) if k in species(net)}
            assert len(x)==len(species(net)) and min(x.values())>=0 and abs(sum(x.values())-1)<1.e-6
            tv=sum(abs(x[k]-ref['X'][k]) for k in x)/2
            writer.writerow([method,budget,'ok',steps,calls,1,x['Ni56'],tv])
        sys.stdout.flush()
        if not proc.returncode:
            break
