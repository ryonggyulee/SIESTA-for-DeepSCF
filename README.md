# SIESTA for DeepSCF

This fork of [SIESTA 5.4.2](https://gitlab.com/siesta-project/siesta/-/tree/5.4.2)
evaluates a valence density predicted by [DeepSCF](https://doi.org/10.1038/s41524-024-01433-0).
One diagonalization gives the electronic spectrum and both Kohn–Sham (KS)
and Harris–Foulkes total energies.

## Build

For a serial build and a self-contained molecular test, run the following
from the checkout root. See [INSTALL.md](INSTALL.md) for other builds.

~~~sh
git submodule update --init --depth 1 External/libfdf External/libgridxc External/libpsml External/xmlf90
cmake -S . -B _build -DSIESTA_WITH_MPI=OFF -DSIESTA_WITH_DFTD3=OFF -DSIESTA_WITH_FLOOK=OFF
cmake --build _build --target siesta -j 4
python3 Tests/DeepSCF/check.py _build/Src/siesta
~~~

## Single-point molecular evaluation

Place the binary SIESTA valence density `In.RHO` beside the calculation input.
Use the same geometry, pseudopotentials, basis, mesh, spin channels, k points
and occupations as the prediction. Set these options in the FDF file.

~~~text
MD.NumCGsteps      0
SolutionMethod     Diagon
MaxSCFIterations   0
SCF.Read.Charge    T
SCF.Mix            DM
WriteEigenvalues   T
SaveRho            T
~~~

Run `siesta < RUN.fdf > run.log` from the calculation directory.
The code reads `In.RHO` once and skips SCF mixing. Leave
`SCF.Read.Charge.Fix` and `Harris_functional` off.

| Output | Meaning |
|---|---|
| `Total` | KS energy evaluated with the output density matrix (eV) |
| `Etot_harris` | Occupied band sum with input-density double-counting and partial-core corrections (eV) |
| `<SystemLabel>.EIG` | Eigenvalues and Fermi level of the input Hamiltonian (eV) |
| `<SystemLabel>.RHO` | Valence density from the output orbitals |

The log reports HOMO, LUMO and the gap for closed-shell, nonmagnetic
Gamma-point calculations with full and empty frontier levels.
Use this mode for neutral systems without external fields, DFT+U, D3 or
spin–orbit coupling.

## Converged electronic energy density

For training targets, add `SaveTotalEnergyDensity T` to a self-consistent
single-point calculation. Leave `SCF.Read.Charge` off and allow enough
SCF iterations to converge. The option defaults to false.

`<SystemLabel>.ETOT` uses the SIESTA `.RHO` grid format with one spin-summed
channel in Ry/Bohr³. It can be saved independently of `SaveRho`. Use
collinear or unpolarized `Diagon`, a single GridXC functional and one mesh,
without external fields, DFT+U, D3 or mixing after convergence.

For a static calculation, multiply the grid sum by the cell volume in
Bohr³ divided by the number of grid points. Convert Ry to eV and compare
with `Total - Ion-ion`. The log reports this integral and the signed
residual before file rounding. Mesh quadrature and SCF tolerances affect
the residual. The grid is saved without rescaling.

## Development

Keep the fork minimal. Reuse SIESTA routines and preserve the standard SCF
path. Follow the [coding guidelines](Docs/developer/ford-pages/contributions.md#code-development).
