# Changelog

## 0.12.0 (2026-12-01)

### Added

- `--exp k --exp-sublat`: sublattice-resolved expansion of response tensors in the moments of all magnetic
  atoms of the input, for arbitrary (also non-collinear) magnetic structures. Python API via
  `sym_res(parse('res ... --exp k --exp-sublat'))`, which returns a `symmetr.expansion.SublatExpansion`
  (`blocks`, `to_sympy()`, `free_symbols`), and the order-parameter helper `symmetr.expansion.op_substitution`.
  See the "Sublattice-resolved expansions" section of the response-mode docs.

- `symmetrize.symmetr_nullspace`: a new symmetrization algorithm for `NumTensor`. Same constraints and same
  output form (including the choice of free parameters) as the original one, but it works on an orthonormal
  basis of the solution space (SVD null space per constraint, Gaussian elimination only once at the end).
  Much faster for high-rank tensors. Helpers: `symmetrize.permutation_basis`, `basis_to_rref`, and vectorised
  column operations in `symmetr.tensors` (`transform_columns`, `convert_columns`, `permute_inds_columns`, ...).
- `--legacy-solver`: use the original symmetrization algorithm in the numerical mode.

### Changed

- `symmetrize.symmetr` is now a wrapper: in the numerical mode (the default) it uses
  `symmetrize.symmetr_nullspace`; with `--legacy-solver`, or for symbolic tensors (`--symbolic`, `--no-numX`),
  it uses the original algorithm, which is kept unchanged as `symmetrize.symmetr_legacy`.

- `sort_perm`, `permute_ham_slots` and `find_perms` moved from `symmetr.mham` to the new `symmetr.sites`
  module. They are still importable from `symmetr.mham`.
