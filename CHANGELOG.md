# Changelog

## Unreleased

### Added

- `-p2` with `--exp k --exp-sublat`: the expansion projected on the second atom is generated from the one on the
  first by an operation mapping the first atom to the second (block-wise, `expansion.transform_block`), so both
  share the free parameters. `sym_res` returns the pair of `SublatExpansion`s; the orbits of the second are mapped
  with `expansion.map_orbits`. Works in the default, `--legacy-solver`, `--noso` and `--transform-result` modes.
  Test `test_projection2` in `tests/test_exp_sublat.py`.

## 0.12.1 (2026-12-02)

### Added

- `--exp k --exp-sublat --noso`: sublattice-resolved expansions without spin-orbit coupling. The symmetry group is
  G_spatial x SO(3)_spin (x T); the global spin rotations are imposed exactly by two rotations by arccos(3/5)
  about z and x (`symmetr.expansion.spin_rotation_generators`, `symmetr.expansion.noso_group`).
- Tests `tests/test_exp_sublat_noso.py` (CrMnSb, scalar spin chirality in P1 cells, containment in the SOC result,
  SO(3) and spatial equivariance, spin current `s.v E`, fcc 3Q after Shindou & Nagaosa, Mn3Ir after Chen, Niu &
  MacDonald). The slow [110]-distorted fcc case is marked `slow`.
- `tests/conftest.py`: tests marked `slow` are skipped unless `pytest --runslow` is given.
- `--num-warn-prec` (default 1e-8, negative: off): in the numerical mode a warning is printed when a coefficient
  is recognised as a simple exact value (or as zero) although it differs from it by more than this
  (`tensors.recognition_near_misses`). Tests `tests/test_rounding.py`, with an imprecise hexagonal input
  `tests/rounding/hex_imprecise.in`.

### Changed

- `--noso` with `--exp` is now accepted together with `--exp-sublat`; the collinear `--exp` still rejects it.
- Numerical mode: the coefficients are no longer rounded after every symmetrization stage and transformation.
  All intermediate steps work with the unrounded numbers; the coefficients are rounded only at the end, and only
  those that are not recognised as simple exact values (`tensors.recognize_float`, used by
  `NumTensor.convert2tensor` and the sublattice expansion). `--round-prec` and `--dont-round` now refer to this
  final rounding. Rounding to 3 digits after every stage introduced errors of up to 5e-4 per stage, comparable to
  the default `--num-prec` 1e-3. `symmetrize.basis_to_rref` lost its `round_prec` argument. `--no-numX` and `mham`
  (sympy tensors) are unchanged.

### Fixed

- `test_T6_brute_force` used `np.linalg.svd(..., full_matrices=True)` on the ~23000 x 972 constraint matrix, which
  allocates the unused 23000 x 23000 U matrix (> 6 GB). With `full_matrices=False` (same null space) it needs about
  1 GB and runs in a few seconds.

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
