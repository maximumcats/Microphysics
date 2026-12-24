"""Measure warmed burner CPU time with efficiency_clock.patch."""
import csv
import os
import statistics
import subprocess
import sys
from pathlib import Path
from matrix import species

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['network','seconds','method','rhs','cpu_seconds','min_cpu','max_cpu'])
for net in ('aprox13','aprox19','aprox21'):
    for t in (0.01,1.0):
        for method in ('VODE','deck_vode','plain','both','wide'):
            env = {k:v for k,v in os.environ.items() if k not in ('TRACE','NO_PAIR','NO_CHAIN','ONE','WIDE_ONLY')}
            args = ['./main3d.llvm.ex','inputs_'+net,'unit_test.nsteps=1','unit_test.tfirst=0',
                    'unit_test.density=1e7','unit_test.temperature=5e9',f'unit_test.tmax={t}',
                    'integrator.call_eos_in_rhs=0','integrator.burner_verbose=0',
                    'amrex.fpe_trap_zero=1','amrex.fpe_trap_invalid=1','amrex.fpe_trap_overflow=1']
            args += [f'unit_test.X{i}={0.5 if s in ("C12","O16") else 0}' for i,s in enumerate(species(net),1)]
            if method == 'VODE':
                args += ['integrator.ode_max_steps=100000','integrator.rtol_spec=1e-8',
                         'integrator.atol_spec=1e-12','integrator.rtol_enuc=1e-8']
            elif method == 'deck_vode':
                args.append('integrator.ode_max_steps=100000')
            else:
                args.append('integrator.ode_max_steps=3000')
                if method == 'plain':
                    env.update(NO_PAIR='1',NO_CHAIN='1')
                if method == 'wide':
                    env['WIDE_ONLY']='1'
            d = root/net/('VODE' if method in ('VODE','deck_vode') else 'pred' if method=='wide' else 'combo')
            proc = subprocess.run(args, cwd=d, env=env, text=True, capture_output=True)
            log = proc.stdout
            if proc.returncode:
                if 'integration failed' not in log+proc.stderr:
                    raise RuntimeError(proc.stderr)
                print(net,t,method,log[-1300:],file=sys.stderr)
                out.writerow([net,t,method,'failed','','',''])
                continue
            trials = [s.split() for s in log.splitlines() if s.startswith('trial ')]
            assert len(trials)==4 and len({s[2] for s in trials})==1,log[-400:]
            cpu = [float(s[3])/float(s[4]) for s in trials[1:]]
            out.writerow([net,t,method,trials[0][2],statistics.median(cpu),min(cpu),max(cpu)])
            sys.stdout.flush()
