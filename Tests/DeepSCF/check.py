"""Run with python3 Tests/DeepSCF/check.py /path/to/siesta (serial build)."""
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
siesta = Path(sys.argv[1]).resolve()
base = (here / 'c2.fdf').read_text()


def run(name, options, rho=None):
    work = root / name
    work.mkdir()
    shutil.copyfile(here.parent / 'Pseudos/C.w90.psf', work / 'C.psf')
    if rho:
        shutil.copyfile(rho, work / 'In.RHO')
        options += '\nMaxSCFIterations 0\nSCF.Read.Charge T\n'
    result = subprocess.run([str(siesta)], input=base + options, cwd=work,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log = result.stdout
    if result.returncode or 'Job completed' not in log:
        raise RuntimeError(log[-2000:])

    def value(label):
        return float(re.findall(r'siesta:\s+' + re.escape(label) + r'\s*=\s+([-\.\d]+)', log)[-1])

    total = value('Total')
    if rho:
        assert log.count('NSCF: Reading In.RHO') == 1
        assert not re.search(r'^\s*scf:\s+\d+', log, re.M)
        assert re.search(r'^diagon\s+1\s', log, re.M)
        assert value('Eharris') == value('Etot_harris')
        eig = [float(x) for x in (work / 'c2.EIG').read_text().split()[5:]]
        # Eight valence electrons in four doubly occupied states.
        assert abs(2 * sum(eig[:4]) - value('Ebs')) < 2e-6
        assert abs(eig[3] - value('HOMO (eV)')) < 1e-6
        assert abs(eig[4] - value('LUMO (eV)')) < 1e-6
        assert abs(eig[4] - eig[3] - value('HOMO-LUMO gap (eV)')) < 1e-6
        print(name, 'KS', total, 'Harris', value('Etot_harris'))
        return total, value('Etot_harris')
    return total, work / 'c2.RHO'


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    scf, converged = run('scf', '')
    ks, harris = run('converged', '', converged)
    assert abs(ks - scf) < 2e-5 and abs(harris - scf) < 2e-5
    # Deliberately use a non-converged density to detect a second read or
    # premature replacement of the input grid terms by output grid terms.
    _, early = run('early', 'MaxSCFIterations 5\nSCF.MustConverge F\nSCF.Mix.First F\n')
    ks, harris = run('early-nscf', '', early)
    assert abs(ks - harris) > 1e-4
    assert (ks, harris) == run('energy-only', 'compute-forces F\n', early)
