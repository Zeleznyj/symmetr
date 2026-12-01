# Changelog

## Unreleased

### Added

- `--exp k --exp-sublat`: sublattice-resolved expansion of response tensors in the moments of all magnetic
  atoms of the input, for arbitrary (also non-collinear) magnetic structures. Python API via
  `sym_res(parse('res ... --exp k --exp-sublat'))`, which returns a `symmetr.expansion.SublatExpansion`
  (`blocks`, `to_sympy()`, `free_symbols`), and the order-parameter helper `symmetr.expansion.op_substitution`.
  See the "Sublattice-resolved expansions" section of the response-mode docs.

### Changed

- `sort_perm`, `permute_ham_slots` and `find_perms` moved from `symmetr.mham` to the new `symmetr.sites`
  module. They are still importable from `symmetr.mham`.
