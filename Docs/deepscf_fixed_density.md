# Fixed-density molecular energies and forces

SIESTA builds a Kohn–Sham Hamiltonian using the valence density predicted by
DeepSCF. It diagonalizes that Hamiltonian and evaluates a band-sum total
energy and atomic forces at the supplied geometry. This guide covers the
SIESTA 4.1.5 fork with pseudopotentials, numerical atomic orbitals, and the
basic Kohn–Sham terms. Equations suppress spin and k-point indices unless
required for the nonlinear core correction.

## Input density and electronic states

Let $\rho_0=\rho_{\mathrm{ML}}$ be the predicted valence density in `In.RHO`,
$\rho_c$ the partial-core density, and $\rho_{\rm at}$ the sum of neutral-atom
reference densities. Here $\rho_0$ denotes the output of DeepSCF. The
initial-guess density is a separate input to the model.

With `SCF.Read.Charge` and `SCF.Read.Charge.Fix` enabled, the binary density
path in `dhscf` reads `In.RHO` into the mesh array `DRho` and retains the
read flag for subsequent calls. The neutral-atom decomposition of the grid
potential is

$$
\begin{aligned}
V_{\rm NA}&=V_{\rm ion}^{\rm loc}+V_H[\rho_{\rm at}],\\
V_{\rm aux}[\rho_0]&=V_{\rm NA}+V_H[\rho_0-\rho_{\rm at}],\\
V_{\rm scf}[\rho_0]&=V_{\rm aux}[\rho_0]+v_{\rm xc}[\rho_0+\rho_c].
\end{aligned}
$$

`vmat` projects the grid potential onto the orbital basis.
[Density input](../Src/dhscf.F#L1109-L1159) ·
[Electrostatic potential](../Src/dhscf.F#L1489-L1553) ·
[Grid projection](../Src/vmat.F90)

SIESTA assembles and solves

$$
\begin{aligned}
H_{\mu\nu}[\rho_0]&=T_{\mu\nu}+(V_{\rm KB}^{\rm nl})_{\mu\nu}
 +\langle\phi_\mu|V_{\rm scf}[\rho_0]|\phi_\nu\rangle,\\
H[\rho_0]c_n&=\epsilon_n S c_n,\qquad c_n^\dagger S c_m=\delta_{nm}.
\end{aligned}
$$

Here $\phi_\mu$ are numerical atomic orbitals, $S$ is their overlap, and
$V_{\rm KB}^{\rm nl}$ is the nonlocal Kleinman–Bylander pseudopotential.
With occupations $f_n$, diagonalization gives the density matrix and the
energy-weighted density matrix

$$
D_1=\sum_n f_n c_n c_n^\dagger,\qquad
W_1=\sum_n f_n\epsilon_n c_n c_n^\dagger.
$$

These appear as `Dscf` and `Escf` in the force path. With
$\psi_n=\sum_\mu c_{\mu n}\phi_\mu$, the output valence density is
$\rho_1=\sum_n f_n|\psi_n|^2$ and can differ from $\rho_0$.
[Hamiltonian assembly](../Src/setup_hamiltonian.F#L90-L105) ·
[Diagonalization](../Src/compute_dm.F#L160-L173)

### Kinetic matrix elements

In Hartree atomic units, the kinetic integral between orbitals on atoms
$I$ and $J$ is

$$
\begin{aligned}
T_{\mu\nu}
&=-\tfrac12\int \phi_\mu^*(\mathbf r-\mathbf R_I)
             \nabla^2\phi_\nu(\mathbf r-\mathbf R_J)\,d^3r\\
&=\int\frac{d^3q}{(2\pi)^3}\,
  \widetilde\phi_\mu^*(\mathbf q)\,\frac{q^2}{2}\,
  \widetilde\phi_\nu(\mathbf q)\,
  e^{-i\mathbf q\cdot(\mathbf R_J-\mathbf R_I)} .
\end{aligned}
$$

The Fourier transforms use orbitals centered at the origin and the forward
convention $e^{-i\mathbf q\cdot\mathbf r}$. `setup_H0` calls `kinefsm` in
matrix-elements-only mode. For overlapping orbitals, `new_MATEL('T', ...)`
combines spherical harmonics with tabulated radial integrals. It uses `Q*Q`
as the kinetic factor in Rydberg units and spline-interpolates the radial
table to obtain the matrix element and its displacement gradient. The
Fourier integral over $\mathbf q$ also applies at the $\Gamma$ point.

During force evaluation, `kinefsm` weights the gradient by $D_1$ and adds
opposite contributions to the two atoms. At fixed geometry and basis,
$T_{\mu\nu}$ depends on the orbitals and their centers, while
$E_{\rm kin}=\operatorname{Tr}(D_1T)$ also depends on the occupied states.
[`setup_H0`](../Src/setup_H0.F#L95-L107) ·
[`kinefsm`](../Src/kinefsm.f#L138-L156) ·
[Kinetic factor](../Src/new_matel.F#L385-L394) ·
[Radial interpolation](../Src/new_matel.F#L579-L615) ·
[Soler et al., §§ V and VIII](https://arxiv.org/abs/cond-mat/0111138)

## Band-sum energy and partial-core correction

The occupied band sum is
$E_{\rm bs}=\operatorname{Tr}(D_1H[\rho_0])=\sum_n f_n\epsilon_n$.
With `Harris-Foulkes.Etot T`, SIESTA prints the following reconstruction in eV.

~~~text
Etot_harris = Ebs - Uscf + Dxc_pcc + Ena + Uatm - Enaatm - Eions
~~~

In continuum pseudopotential notation, the decomposition is

$$
\begin{aligned}
E_{\rm tot}^{\rm bs}
&=E_{\rm bs}+E_{\rm ion-ion}-U_H[\rho_0]
  +E_{\rm xc}[\rho_0+\rho_c]-\langle\rho_0,v_{\rm xc}\rangle,\\
\langle a,b\rangle&=\int a(\mathbf r)b(\mathbf r)\,d^3r.
\end{aligned}
$$

| Code quantity | Term in the reconstruction |
|---|---|
| `Ebs` | $\operatorname{Tr}(D_1H[\rho_0])$, accumulated from the sparse matrices in `compute_EBS` |
| `Uscf` | Full valence Hartree energy $U_H[\rho_0]=\tfrac12\langle\rho_0,V_H[\rho_0]\rangle$. `DUscf` uses the difference density relative to neutral atoms |
| `Dxc_pcc` | $E_{\rm xc}[\rho_0+\rho_c]-\langle\rho_0,v_{\rm xc}\rangle$ |
| `Ena + Uatm - Enaatm - Eions` | Ionic contribution `Ion-ion` in the neutral-atom decomposition |

The band sum includes the XC potential acting on valence orbitals. The raw
`Dxc` from `cellXC` subtracts the XC-potential expectation weighted by valence
plus partial-core charge. `dhscf` restores the partial-core part for the
band-sum reconstruction.

$$
D_{\mathrm{xc,pcc}}
=D_{\mathrm{xc}}+
  \sum_s\int\frac{\rho_c}{n_{\mathrm{sd}}}v_{\mathrm{xc},s}\,d^3r .
$$

The sum is over the $n_{\mathrm{sd}}$ diagonal spin components. The
correction vanishes without partial-core charge. To see the role of the
band-sum rearrangement, expand the Hartree and XC energies at $\rho_0$
with $\delta\rho=\rho_1-\rho_0$. Their first-order changes are
$\langle V_H[\rho_0],\delta\rho\rangle$ and
$\langle v_{\rm xc}[\rho_0+\rho_c],\delta\rho\rangle$. The band sum and its
double-counting corrections already contain these linear terms, so the
Harris–Foulkes form reproduces them when estimating the energy of the
output state. The remaining Hartree and XC differences start at second
order in $\delta\rho$ under the usual smoothness assumptions. The direct
`Etot` in the fixed-density path combines kinetic and nonlocal terms
from $D_1$ with grid terms from $\rho_0$. The band-sum and direct energies
agree in the self-consistent limit for the same physical terms. Use
`Dxc_pcc` in the band-sum formula only.

The [NSCF energy comparison](deepscf_nscf_energy_comparison.md) lists the
terms in all three energy estimates and their errors for two molecular predictions.

The printed expression covers the basic Kohn–Sham terms. Audit external
fields, dipole corrections, DFT+U, charged cells, spin–orbit and order-N
terms, classical force fields, metadynamics, constraints, and transport
separately. For a functional term $E_a$ whose potential $V_a$ is already
in the Hamiltonian, the correction generally has the form
$E_a-\operatorname{Tr}(D_1V_a)$. A purely ionic addition contributes
directly. `Etot_harris` is the internal energy labelled `Etot_bs` in the archived logs.
[Band sum](../Src/compute_energies.F90#L142-L184) ·
[Partial-core integral](../Src/dhscf.F#L1804-L1829) ·
[Grid sampling](../Src/grdsam.F#L307-L313) ·
[Energy output](../Src/write_subs.F#L313-L338) ·
[Soler et al., § X](https://arxiv.org/abs/cond-mat/0111138)

## Atomic force written to .FA

With `MaxSCFIterations 1` in the fixed-density molecular force protocol,
diagonalization precedes the call to
`final_H_f_stress → grdsam → dhscf`. The mesh potential comes from the
re-read `In.RHO`. The orbital contractions use $D_1$ and $W_1$ from
diagonalization. For $\partial_I=\partial/\partial\mathbf R_I$, the force
in the basic neutral-atom decomposition is

$$
\begin{aligned}
\mathbf F_I^{\rm FA}
&=\mathbf F_I^{\rm NA,ref}
-\operatorname{Tr}\!\left[D_1\,\partial_I(T+V_{\rm KB}^{\rm nl})\right]
+\operatorname{Tr}\!\left[W_1\,\partial_I S\right]
+\mathbf F_I^{\rm grid},\\
\mathbf F_I^{\rm grid}
&=-\langle V_{\rm scf}[\rho_0],\left.\partial_I\rho_1\right|_{D_1}\rangle
+\langle V_{\rm aux}[\rho_0],\partial_I\rho_{\rm at}\rangle\\
&\quad-\langle\rho_0-\rho_{\rm at},\partial_I V_{\rm NA}\rangle
-\langle v_{\rm xc}[\rho_0+\rho_c],\partial_I\rho_c\rangle .
\end{aligned}
$$

In $\left.\partial_I\rho_1\right|_{D_1}$, the orbital centers move with the
matrix elements of $D_1$ held fixed. The term with $\partial_I S$ accounts
for the changing overlap of the moving nonorthogonal basis.

| Force contribution | SIESTA routine |
|---|---|
| Neutral-atom reference contribution $\mathbf F_I^{\rm NA,ref}$ | [`naefs` and `dnaefs`](../Src/final_H_f_stress.F#L129-L134) |
| Kinetic and nonlocal matrix derivatives | [`kinefsm` and `nlefsm`](../Src/final_H_f_stress.F#L136-L159) |
| Overlap derivative | [`overfsm`](../Src/overfsm.f90#L105) |
| Orbital and neutral-atom density gradients on the grid | [`dfscf`](../Src/dfscf.f#L350-L394) |
| Neutral-atom potential gradient | [`NeutralAtomOnMesh`](../Src/meshsubs.F#L802) |
| Direct partial-core force for pseudopotentials with partial-core charge | [`PartialCoreOnMesh`](../Src/meshsubs.F#L697) |

The force writer saves atom-indexed $F_x,F_y,F_z$ in eV/Å to `*.FA`.
[Grid and overlap calls](../Src/final_H_f_stress.F#L198-L218) ·
[Grid-force calls](../Src/dhscf.F#L1978-L2068) ·
[Force file and unit conversion](../Src/iofa.f90#L39-L56)

## Force from an energy derivative

Use a fixed cell, grid, and electron number with the basic pseudopotential
terms above. A prime denotes a derivative with respect to one atomic
Cartesian coordinate $x$. Group the orbital and overlap contributions as

$$
B_x=-\operatorname{Tr}[D_1(T+V_{\rm KB}^{\rm nl})']
    +\operatorname{Tr}(W_1S')
    -\langle V_{\rm scf},\left.\rho_1'\right|_{D_1}\rangle .
$$

Combining the neutral-atom reference terms in continuum notation yields

$$
F_x^{\rm FA}
=B_x-E_{\rm ion-ion}'-\langle\rho_0,(V_{\rm ion}^{\rm loc})'\rangle
 -\langle v_{\rm xc},\rho_c'\rangle .
$$

The generalized eigenvalue equation gives

$$
E_{\rm bs}'=\operatorname{Tr}(D_1H')-\operatorname{Tr}(W_1S')
             +\sum_n\epsilon_n f_n'.
$$

The potential derivative in the first trace has weight $\rho_1$. In the
energy correction, $U_H'=\langle\rho_0,V_H'\rangle$, and

$$
\left(E_{\rm xc}-\langle\rho_0,v_{\rm xc}\rangle\right)'
=\langle v_{\rm xc},\rho_c'\rangle-\langle\rho_0,v_{\rm xc}'\rangle .
$$

For Fermi–Dirac occupations at fixed electron number and temperature,
$\sum_n\epsilon_n f_n'=T_e\mathcal S_e'$, with electronic entropy
$\mathcal S_e$. Subtracting the force in `.FA` gives

$$
\boxed{
-\frac{dE_{\rm tot}^{\rm bs}}{dx}-F_x^{\rm FA}
=-\left\langle\rho_1-\rho_0,\,
(V_{\rm ion}^{\rm loc})'+K_H\rho_0'
+K_{\rm xc}(\rho_0'+\rho_c')\right\rangle
-T_e\mathcal S_e' .
}
$$

Here $K_H$ and $K_{\rm xc}$ are the density responses of the Hartree and XC
potentials. The local ionic term and the XC response to moving partial cores
can contribute even with the same input grid density at each displacement.
Re-predicting the density adds the terms proportional to $\rho_0'$. The
force routine has no derivative of the DeepSCF prediction with respect to
geometry. The entropy term cancels when differentiating
$E_{\rm tot}^{\rm bs}-T_e\mathcal S_e$ at fixed $T_e$. The residual
$\rho_1-\rho_0$ measures the change implied by one diagonalization.
The density prediction error against the reference is $\rho_0-\rho_{\rm SCF}$.

For converged SCF, $\rho_{\rm in}=\rho_{\rm out}=\rho_*$ in the
self-consistent limit. The force decomposition uses the converged
$D_*,W_*,V_{\rm scf}[\rho_*]$ in $B_x^*$. In continuum notation,

$$
F_x^{\rm SCF}
=B_x^*-E_{\rm ion-ion}'-\langle\rho_*,(V_{\rm ion}^{\rm loc})'\rangle
-\langle v_{\rm xc}[\rho_*+\rho_c],\rho_c'\rangle
=-\frac{d\mathcal F_{\rm KS}^{\rm SCF}}{dx}.
$$

Stationarity of the electronic free energy
removes the explicit electronic response from its total geometry derivative.
The basis and overlap derivatives remain. A single-point SCF calculation
can therefore write the analytic force at its given coordinates.
[Soler et al., §§ IX–XI](https://arxiv.org/abs/cond-mat/0111138) ·
[Free energy in SIESTA](../Src/m_energies.F90#L145-L156)

The molecular evaluation compared force files from fixed-density and
converged SCF runs. A numerical test of the continuum derivative instead
uses centered energy differences for several small displacements at fixed
cell, mesh, and electronic settings. Specify whether the displaced cases
use the same input grid density or separately predicted densities, and
whether the energy includes the entropy correction.

### Harris–Foulkes force

The two independent FDF switches default to false.

| FDF option | Output |
|---|---|
| `Harris-Foulkes.Etot T` | Adds `Etot_harris` in eV to the energy report. The band sum uses the output density matrix and the double-counting correction uses the density of the Hamiltonian that was diagonalized. |
| `Harris-Foulkes.Force T` | Writes `<SystemLabel>.FA_harris` in eV/Å alongside the ordinary `.FA` file. |

For the archived nonmagnetic molecular PBE setup, use a single MPI rank,
`MaxSCFIterations 0`, `SCF.Read.Charge T` and the matching `In.RHO`.
After diagonalization SIESTA uses the output density matrix and its
energy-weighted counterpart to evaluate the explicit force. It exports
the input and output valence densities, Hartree response, XC density and
XC potential as `ForceBS.{in.RHO,out.RHO,hartree,xc.RHO,vxc}`.

The force includes the coordinate response of the model that supplied
`In.RHO`. Supply the following two files for the same density, geometry,
mesh and model, or set the environment variable `SIESTA_HARRIS_RESPONSE`
to a command that produces both in the calculation directory. SIESTA runs
that command after writing the five grids and waits for it to finish.

- `ForceBS.xckernel` contains the XC kernel applied to the difference of
  output and input valence densities, in the existing SIESTA grid format.
- `ForceBS.feature_vjp` contains the four primitive-feature adjoints
  from backpropagating the Hartree and XC density response through the
  model. The binary stream holds four sequential float64 meshes in
  atomic-density, ionic-charge, overlap, and kinetic-density order.
  The archived overlap feature is four times the unordered-pair sum in
  this fork. The reader converts that channel's derivative accordingly.

For example, a response command for the archived `sssss` model can use
the pilot's `tabs_force_bs` scripts as follows. Run it in the SIESTA working
directory with the predictor's Python environment and model import path.
Here `archive` points to the molecular subset and `case_id` identifies the
structure. The pilot scripts expect fresh output files.

```sh
set -eu
python "$tabs_force_bs/calculate_grid_response.py" .
python "$tabs_force_bs/replay_model.py" \
  --feature "$archive/features/$case_id.h5" --config "$archive/model/input.yaml" \
  --checkpoint "$archive/model/100_model.pt" --archived-rho In.RHO --out In.RHO \
  --scale "$archive/features/scale.yaml" --feature-dir "$archive/calc_test/$case_id/features" \
  --density-adjoint density_adjoint.npy --vjp-out ForceBS.feature_vjp
```

SIESTA contracts the adjoints with the atomic feature derivatives and
adds the result to the explicit force in the same run. This reproduces
the quantity labelled `.FAbs` in the archived molecular calculations.
At finite electronic temperature it corresponds to the force of the
band-sum free energy along the predicted density. The molecular
implementation supports occupied orbitals through $d$.

## Reproduce the molecular evaluation

Use the [molecular input in the README](../README.md#fixed-density-molecular-evaluation)
with `MaxSCFIterations 0` and enable each requested output.
Match geometry and atom order, basis, pseudopotentials, grid, k points, and
occupations across the prediction and reference. Record the executable,
source revision, and effective FDF settings.

- In the predicted-density run, verify the charge-reading options and one
  electronic pass in `TIMES`. SIESTA can report `SCF_NOT_CONV` when it stops
  after the fixed-density pass. Check for
  `Using DM_out to compute the final energy and forces`, `0_NORMAL_EXIT`,
  `End of run`, and the expected output files.
- In the reference run, verify electronic convergence and match the atom
  order in the two force files.
- With the input density fixed, verify `Etot_harris` from the printed `Band Struct.`, `Hartree`, `Dxc_pcc`, and
  `Ion-ion` terms. The archived `sssss` Test molecule `0001` printed
  $-521.769274 - 3806.119522 + 83.999572 + 2534.561209 = -1709.328015$ eV.
  Its reference at the same coordinates and $80^3$ grid converged in 13
  SCF iterations and printed `Etot` of $-1709.320179$ eV. The fixed-density
  calculation used the patched 4.1.5 executable, and the archived reference
  used v4.1-b4. Both wrote `Molecular.FA`.

The implementation was checked against revision
[`92dc542`](https://github.com/ryonggyulee/SIESTA-for-DeepSCF/commit/92dc542b1b77164c2457b5bc2099c6188f7effbf)
and the archived molecular inputs and outputs.
