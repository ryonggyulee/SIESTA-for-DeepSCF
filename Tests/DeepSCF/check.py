"""Run with python3 Tests/DeepSCF/check.py /path/to/siesta (serial build)."""
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
siesta = Path(sys.argv[1]).resolve()
base = (here / 'c2.fdf').read_text()


def integrated_energy(path):
    """Integrate a single-channel SIESTA binary grid (Ry/Bohr^3) in eV."""
    with path.open('rb') as grid:
        def record(fmt):
            size, = struct.unpack('i', grid.read(4))
            data = struct.unpack(fmt, grid.read(size))
            assert struct.unpack('i', grid.read(4)) == (size,)
            return data

        a, b, c, d, e, f, g, h, i = record('9d')
        volume = abs(a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g))
        nx, ny, nz, channels = record('4i')
        assert channels == 1
        total = math.fsum(math.fsum(record(f'{nx}f')) for _ in range(ny*nz))
        assert not grid.read(1)
    return total * volume / (nx*ny*nz) * 13.605693122994


def run(name, options, rho=None, grid_tolerance=None):
    work = root / name
    work.mkdir()
    shutil.copyfile(here.parent / 'Pseudos/C.w90.psf', work / 'C.psf')
    if grid_tolerance is not None:
        options += '\nSaveTotalEnergyDensity T\n'
    if rho:
        shutil.copyfile(rho, work / 'In.RHO')
        options += '\nMaxSCFIterations 0\nSCF.Read.Charge T\n'
    # FDF takes the first definition of a key.
    result = subprocess.run([str(siesta)], input=options + '\n' + base, cwd=work,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log = result.stdout
    if result.returncode or 'Job completed' not in log:
        raise RuntimeError(log[-2000:])

    def value(label):
        return float(re.findall(r'siesta:\s+' + re.escape(label) + r'\s*=\s+([-\.\d]+)', log)[-1])

    total = value('Total')
    grid = work / 'c2.ETOT'
    if grid_tolerance is None:
        assert not grid.exists()
    else:
        electronic = total - value('Ion-ion')
        integral = integrated_energy(grid)
        print(name, 'ETOT integral', integral, 'Total - Ion-ion', electronic)
        assert abs(integral - value('ETOT integral (eV)')) < 2e-6
        assert abs(integral - electronic) < grid_tolerance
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
    # C.w90.psf includes a partial core. The EDM projection integrates
    # using mesh quadrature, whereas the band sum uses orbital overlaps.
    scf, converged = run('scf', '', grid_tolerance=2e-4)
    run('fine', 'MeshCutoff 150 Ry\nSaveRho F\n', grid_tolerance=3e-5)
    ks, harris = run('converged', '', converged)
    assert abs(ks - scf) < 2e-5 and abs(harris - scf) < 2e-5
    # Deliberately use a non-converged density to detect a second read or
    # premature replacement of the input grid terms by output grid terms.
    _, early = run('early', 'MaxSCFIterations 5\nSCF.MustConverge F\nSCF.Mix.First F\n')
    ks, harris = run('early-nscf', '', early)
    assert abs(ks - harris) > 1e-4
    assert (ks, harris) == run('energy-only', 'compute-forces F\n', early)
