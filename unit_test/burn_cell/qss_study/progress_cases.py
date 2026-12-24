"""Screen reaction progress against saved VODE cases, including short and repeated burns."""
import csv
import json
from pathlib import Path
import re
import subprocess
import sys
from matrix import CASES, compare, species
from short_burns import TESTS, EXTENDED

root, net = Path(sys.argv[1]), sys.argv[2]
names = species(net)
writer = csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['network','suite','case','status','rhs','VODE_rhs','half_l1','Ni56','VODE_Ni56','dE','dYe','dT'])
for suite,cases,steps in [('matrix',CASES,1),('short_burns',TESTS,1),('repeated',EXTENDED,100)]:
    for line in Path(__file__).with_name(suite+'.jsonl').read_text().splitlines():
        ref=json.loads(line)
        if ref['network']!=net or ref.get('variant',ref['method']) not in ('VODE','reference'):
            continue
        case=ref['case']
        args=['./main3d.llvm.ex','inputs_'+net,'unit_test.tfirst=0',f'unit_test.nsteps={steps}',
              'integrator.burner_verbose=1','integrator.ode_max_steps=3000','amrex.fpe_trap_zero=1',
              'amrex.fpe_trap_invalid=1','amrex.fpe_trap_overflow=1']
        if cases[case]:
            temp,rho,end,heat,x=cases[case]
            args += [f'unit_test.temperature={temp}',f'unit_test.density={rho}',f'unit_test.tmax={end}',
                     f'integrator.call_eos_in_rhs={int(heat)}']
            args += [f'unit_test.X{i}={x.get(s,0)}' for i,s in enumerate(names,1)]
        else:
            args.append('integrator.call_eos_in_rhs=1')
        proc=subprocess.run(args,cwd=root/net/'QSS',capture_output=True,text=True,timeout=120)
        log=proc.stdout
        if proc.returncode:
            print(net,suite,case,log[-350:],file=sys.stderr)
            writer.writerow([net,suite,case,'failed','',ref['calls']]+['']*6)
            continue
        final=log.split('new mass fractions:')[-1].partition('species creation rates:')[0]
        x={k:float(v) for k,v in re.findall(r'^(\w+) +(\S+)',final,re.M) if k in names}
        calls=re.findall(r'number of f evaluations: +(\d+)',log)
        assert len(calls)==steps and min(x.values())>=0 and abs(sum(x.values())-1)<1.e-6
        trial=dict(status='ok',network=net,X=x,T=float(re.search(r'- final T = +(\S+)',log)[1]),
                   energy=float(re.search(r'- added e = +(\S+)',log)[1]))
        c=compare(ref,trial)
        writer.writerow([net,suite,case,'ok',sum(map(int,calls)),ref['calls'],c['tv'],x['Ni56'],
                         ref['X']['Ni56'],c['dE'],c['dYe'],c['dT']])
        sys.stdout.flush()
