# SIESTA for DeepSCF

This SIESTA 4.1.5 fork supports [DeepSCF](https://doi.org/10.1038/s41524-024-01433-0),
which predicts self-consistent valence densities from an initial density and
grid-projected atomic features. The fork writes the input features and
evaluates a predicted density at a supplied geometry.

## Build

From the checkout root, build in a fresh object directory.

~~~sh
mkdir Obj
cd Obj
sh ../Src/obj_setup.sh
# Install or configure arch.make for your compiler, MPI, and libraries.
make -j2 siesta
~~~

Check that the generated Makefile's `VPATH` points to this checkout's
`Src/` tree. See the [SIESTA documentation](https://docs.siesta-project.org/projects/siesta/en/stable/)
for compiler and library setup.

## Fixed-density molecular evaluation

Place the predicted valence density in `In.RHO` in the calculation's working
directory. Use the matching geometry, basis, pseudopotentials, real-space
mesh, k points, and occupations. For the non-self-consistent total-energy
comparison, use the following single-point input.

~~~text
MD.NumCGsteps        0
SolutionMethod       Diagon
MaxSCFIterations     0
SCF.MustConverge     .false.
SCF.Mix.First        .false.
SCF.Read.Charge      .true.
SCF.Read.Charge.Fix  .true.
Harris-Foulkes.Etot   .true.
~~~

With zero SCF iterations, this fork diagonalizes the input Hamiltonian once
outside the SCF loop. The final energy block gives `Total` in eV.
`Harris-Foulkes.Etot T` adds `Etot_harris` (formerly `Etot_bs`). To evaluate
the KS energy of the output orbitals, run a second calculation with the
same `In.RHO` and zero SCF iterations. Set `SCF.Read.Charge.Fix .false.`,
`SCF.Mix DM`, and `SCF.Want.Variational.EKS .true.`, then read `Total`.

The [NSCF energy comparison](Docs/deepscf_nscf_energy_comparison.md) gives the term-by-term definitions and compares both runs with converged SCF for two archived DeepSCF predictions.

### Molecular forces

Set `Harris-Foulkes.Force T` to write `<SystemLabel>.FA_harris` in eV/Å.
This evaluates the band-sum force after diagonalization, including the
response of the supplied density to atomic displacements. The molecular
protocol uses one MPI rank and the XC and model response for this input.
Both Harris–Foulkes options default to false and can be set independently.
The ordinary force is written to `*.FA`.
The [fixed-density guide](Docs/deepscf_fixed_density.md) explains the
band-sum reconstruction, the nonlinear core correction `Dxc_pcc`, force
terms, and checks for completed outputs.

## Generate grid-projected input features

Enable these options in the input preparation calculation to write the
grid features DeepSCF uses.

| FDF option | Files written |
|---|---|
| `SaveIonicCharge .true.` | `Chlocal` |
| `SaveNewFeature .true.` | `rhoatom`, `rhoover`, `grd`, `tau`, `tau_tf`, `tau_vw`, `alpha`, `elf` |

## Silicon band example

[Tests/read_rho](Tests/read_rho) contains a silicon example comparing bands
from an externally supplied density and a self-consistent SIESTA run.

<p align="center">
  <img height="240" src="./Figs/Figure%201.png" alt="Silicon band structure comparison"/>
</p>
