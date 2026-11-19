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
mesh, k points, and occupations. For single-point molecular energy and
force evaluation, include these options in the run input.

~~~text
MD.NumCGsteps        0
SolutionMethod       Diagon
MaxSCFIterations     1
SCF.MustConverge     .false.
SCF.Mix.First        .false.
SCF.Read.Charge      .true.
SCF.Read.Charge.Fix  .true.
~~~

SIESTA reads the supplied density when building the mesh potential and
uses the occupied states from diagonalization in the final energy and force
evaluation. In `stdout.txt`, look for `Using DM_out to compute the final
energy and forces`, `Etot_bs` in eV, and `End of run`. The calculation also
writes Cartesian forces in `*.FA` (eV/Å) and eigenvalues in `*.EIG` (eV).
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
