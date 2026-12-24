"""Independent stop times and density/temperature perturbations for 50/50 C/O."""
import csv
import re
import subprocess
import sys
from matrix import species

net, vode, qss = sys.argv[1:]
names = species(net)


def burn(directory, reference, temp, rho, end):
    args = ['./main3d.llvm.ex', 'inputs_'+net, 'unit_test.nsteps=1', 'unit_test.tfirst=0',
            f'unit_test.density={rho}', f'unit_test.temperature={temp}', f'unit_test.tmax={end}',
            'integrator.call_eos_in_rhs=0', 'integrator.burner_verbose=1','amrex.signal_handling=0']
    if net != 'iso7' or not reference:
        args += ['amrex.fpe_trap_zero=1', 'amrex.fpe_trap_invalid=1', 'amrex.fpe_trap_overflow=1']
    args += [f'unit_test.X{i}={0.5 if s in ("C12", "O16") else 0}' for i, s in enumerate(names, 1)]
    if reference:
        args += ['integrator.ode_max_steps=100000', 'integrator.rtol_spec=1e-8',
                 'integrator.atol_spec=1e-12', 'integrator.rtol_enuc=1e-8']
    else:
        args.append('integrator.ode_max_steps=3000')
    proc = subprocess.run(args, cwd=directory, text=True, capture_output=True, timeout=120)
    log = proc.stdout
    if proc.returncode:
        print(net, reference, temp, rho, end, log[-200:], file=sys.stderr)
        return {}, ''
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {k: float(v) for k, v in re.findall(r'^(\w+) +(\S+)', final, re.M) if k in names}
    assert set(x) == set(names) and min(x.values()) >= 0 and abs(sum(x.values())-1)<1.e-6
    return x, int(re.search(r'number of f evaluations: +(\d+)', log)[1])


out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['network','T','rho','seconds','rhs','VODE_rhs','Ni56','VODE_Ni56','half_l1'])
cases = [(5.e9,1.e7,t) for t in (0.001,0.003,0.006,0.02,0.05,0.1,0.3)]
cases += [(temp,rho,0.1) for temp in (4.5e9,5.5e9) for rho in (1.e6,1.e7,1.e8)]
for config in cases:
    ref, calls = burn(vode, True, *config)
    x, n = burn(qss, False, *config)
    out.writerow([net,*config,n,calls,x.get('Ni56',''),ref.get('Ni56',''),
                  sum(abs(x[j]-ref[j]) for j in names)/2 if ref and x else ''])
    sys.stdout.flush()
