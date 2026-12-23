# SIESTA for DeepSCF

- Make the smallest change that preserves correctness. Reuse SIESTA routines,
  data structures and naming. Follow the [coding guidelines](Docs/developer/ford-pages/contributions.md#code-development).
- Keep the extension opt-in. Preserve standard SIESTA behavior when it is off.
- Read `In.RHO` once and diagonalize its Hamiltonian once. Compute Harris–Foulkes
  from the band sum and input grid terms before evaluating KS with the output
  density matrix. Preserve the partial-core correction.
- Run `python3 Tests/DeepSCF/check.py _build/Src/siesta` after numerical changes.
- Write concise English. Keep local paths, private data, credentials and
  generated outputs out of commits. Review the staged diff before committing.
