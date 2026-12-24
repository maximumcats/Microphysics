"""Run one network with the four PE combinations and a VODE reference."""
import csv
import os
import re
import statistics
import subprocess
import sys
from matrix import species

net, vode, qss = sys.argv[1:]
names = species(net)
modes = ['plain', 'pair', 'chain', 'both']


def burn(mode, end):
    env = {k: v for k, v in os.environ.items() if k not in ('NO_PAIR','NO_CHAIN','TRACE')}
    if mode in ('plain','pair'):
        env['NO_CHAIN'] = '1'
    if mode in ('plain','chain'):
        env['NO_PAIR'] = '1'
    args = ['./main3d.llvm.ex', 'inputs_'+net, 'unit_test.nsteps=1', 'unit_test.tfirst=0',
            'unit_test.density=1e7', 'unit_test.temperature=5e9', f'unit_test.tmax={end}',
            'integrator.call_eos_in_rhs=0', 'integrator.burner_verbose=1',
            'amrex.fpe_trap_zero=1', 'amrex.fpe_trap_invalid=1', 'amrex.fpe_trap_overflow=1']
    args += [f'unit_test.X{i}={0.5 if s in ("C12", "O16") else 0}' for i, s in enumerate(names, 1)]
    if mode == 'VODE':
        args += ['integrator.ode_max_steps=100000', 'integrator.rtol_spec=1e-8',
                 'integrator.atol_spec=1e-12', 'integrator.rtol_enuc=1e-8']
    else:
        args.append('integrator.ode_max_steps=3000')
    log = subprocess.check_output(args, cwd=vode if mode=='VODE' else qss, text=True, env=env)
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {k: float(v) for k, v in re.findall(r'^(\w+) +(\S+)', final, re.M) if k in names}
    assert set(x) == set(names)
    cpu = re.search(r'integrator_cpu (\S+)', log)
    return x, int(re.search(r'number of f evaluations: +(\d+)', log)[1]), float(cpu[1]) if cpu else None


out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['network','seconds','mode','Ni56','VODE_Ni56','half_l1','rhs','runs','cpu_seconds'])
for t in [1.0, 0.01, 0.05, 0.1, 0.3]:
    ref, _, _ = burn('VODE', t)
    samples = {m: [] for m in modes}
    for i in range(3 if t == 1 else 1):
        for mode in modes[::(-1)**i]:
            samples[mode].append(burn(mode,t))
    for mode, runs in samples.items():
        x, calls, _ = runs[0]
        assert all(row[:2] == (x,calls) for row in runs)
        out.writerow([net,t,mode,x['Ni56'],ref['Ni56'],sum(abs(x[j]-ref[j]) for j in names)/2,
                      calls,len(runs),statistics.median(row[2] for row in runs)])
    sys.stdout.flush()
