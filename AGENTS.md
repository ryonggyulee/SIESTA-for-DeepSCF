# SIESTA for DeepSCF

- Make the smallest change that preserves correctness. Reuse SIESTA routines,
  data structures and naming. Follow the [coding guidelines](Docs/developer/ford-pages/contributions.md#code-development).
- Preserve standard SCF behavior. For NSCF, diagonalize the input Hamiltonian
  before computing the band sum. Evaluate Harris–Foulkes with input grid terms
  and the partial-core correction before updating the density for KS.
- Test numerical changes with matching SCF and NSCF inputs.
- Write concise English. Keep local paths, private data, credentials and
  generated outputs out of commits. Review the staged diff before committing.
