"""Compare independent fixed-temperature aprox13 burns at additional stop times."""
import csv
import os
import re
import subprocess
import sys
from matrix import species

names = species('aprox13')
env = dict(os.environ, REFRESH='1', NET_TOTALS='1', LIMIT='4', BAL='0.001')


def burn(directory, end, reference):
    args = ['./main3d.llvm.ex', 'inputs_aprox13', 'unit_test.nsteps=1', 'unit_test.tfirst=0',
            'unit_test.density=1e7', 'unit_test.temperature=5e9', f'unit_test.tmax={end}',
            'integrator.call_eos_in_rhs=0', 'integrator.burner_verbose=1',
            'amrex.fpe_trap_zero=1', 'amrex.fpe_trap_invalid=1', 'amrex.fpe_trap_overflow=1']
    args += [f'unit_test.X{i}={0.5 if s in ("C12", "O16") else 0}' for i, s in enumerate(names, 1)]
    if reference:
        args += ['integrator.ode_max_steps=100000', 'integrator.rtol_spec=1e-8',
                 'integrator.atol_spec=1e-12', 'integrator.rtol_enuc=1e-8']
    else:
        args.append('integrator.ode_max_steps=3000')
    log = subprocess.check_output(args, cwd=directory, text=True, env=env)
    final = log.partition('new mass fractions:')[2].partition('species creation rates:')[0]
    x = {k: float(v) for k, v in re.findall(r'^(\w+) +(\S+)', final, re.M) if k in names}
    assert set(x) == set(names)
    return x, int(re.search(r'number of f evaluations: +(\d+)', log)[1])


vode, qss, totals = sys.argv[1:]
writer = csv.writer(sys.stdout, lineterminator='\n')
writer.writerow(['seconds', 'VODE_Ni56', 'QSS_Ni56', 'totals_Ni56', 'QSS_error', 'totals_error',
                 'QSS_calls', 'totals_calls'])
for t in [0.001, 0.003, 0.006, 0.01, 0.02, 0.05, 0.1, 0.3, 1.0]:
    ref, _ = burn(vode, t, True)
    a, na = burn(qss, t, False)
    b, nb = burn(totals, t, False)
    writer.writerow([t, ref['Ni56'], a['Ni56'], b['Ni56'],
                     *(sum(abs(x[j]-ref[j]) for j in names)/2 for x in (a, b)), na, nb])
    sys.stdout.flush()
