# Changelog

## Unreleased

### Added

- `--exp k --exp-sublat`: sublattice-resolved expansion of response tensors in the moments of all magnetic
  atoms of the input, for arbitrary (also non-collinear) magnetic structures. Python API via
  `sym_res(parse('res ... --exp k --exp-sublat'))`, which returns a `symmetr.expansion.SublatExpansion`
  (`blocks`, `to_sympy()`, `free_symbols`), and the order-parameter helper `symmetr.expansion.op_substitution`.
  See the "Sublattice-resolved expansions" section of the response-mode docs.

- `symmetrize.symmetr_nullspace`: a new symmetrization function for `NumTensor` with the same constraints
  and output form as `symmetrize.symmetr`, but working on an orthonormal basis of the solution space (SVD
  null space per constraint, Gaussian elimination only once at the end). Much faster for high-rank tensors.
  Used by `--exp-sublat`; `symmetrize.symmetr` is unchanged and still used everywhere else. Helpers:
  `symmetrize.permutation_basis`, `basis_to_rref`, and vectorised column operations in `symmetr.tensors`
  (`transform_columns`, `convert_columns`, `permute_inds_columns`, ...).

### Changed

- `sort_perm`, `permute_ham_slots` and `find_perms` moved from `symmetr.mham` to the new `symmetr.sites`
  module. They are still importable from `symmetr.mham`.
