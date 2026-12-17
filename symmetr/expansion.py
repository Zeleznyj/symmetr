# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
"""
Sublattice-resolved expansions of response tensors.

A response tensor chi_I is expanded in powers of the individual sublattice
moments m_s:

    chi_I(m) = sum_k sum_{S = (s_1 <= ... <= s_k)} X^(S)_{I a_1..a_k} m_{s_1 a_1} ... m_{s_k a_k}

Each block X^(S) is an ordinary tensor of rank n + k. The first n indices
(slots) are the response indices, the remaining k "spin slots" carry the
sites in S, in sorted order.

Blocks related by an operation g of the nonmagnetic group G satisfy

    X^(sorted(pi_g S)) = canon(g . X^(S)),

so only one block per G-orbit of multisets (the orbit representative S_0,
the lexicographically smallest member) has to be symmetrized. It is
symmetrized under the stabilizer of S_0, the permutations of slots carrying
the same site and the Onsager relations; all other blocks are generated
from it.

The functions here work for both :class:`~symmetr.tensors.Tensor` and
:class:`~symmetr.tensors.NumTensor`. For NumTensor (the default numerical
mode) the transformations are done with vectorised numpy, which is what makes
higher orders (rank 7 and above) practical.
"""
from __future__ import print_function
from __future__ import absolute_import

import itertools

import numpy as np
import sympy

from .tensors import (Tensor, NumTensor, with_columns, transform_columns, convert_columns,
                      permute_index_slots)
from .symmetrize import (symmetr, symmetrize_same_op, symmetrize_sym_inds, symmetr_nullspace,
                         permutation_basis, basis_to_rref, rref_to_numtensor, same_op_perms,
                         sym_inds_constraints, trans_same_op_columns, trans_sym_inds_columns)
from .sites import sort_perm, find_perms, permute_ham_slots

__all__ = ['site_multisets', 'apply_perm', 'orbits', 'stabilizer', 'canon_slots', 'transform_block',
           'same_site_perms', 'symmetrize_block', 'generate_orbit', 'SublatExpansion', 'op_substitution',
           'moment_symbols', 'spin_rotation_generators', 'noso_group', 'map_orbits']

COMPS = ['x', 'y', 'z']


# ---------------------------------------------------------------------------
# multisets, orbits and stabilizers
# ---------------------------------------------------------------------------

def site_multisets(sites, k):
    """All sorted multisets of size k of the given sites, in lexicographic order."""
    return list(itertools.combinations_with_replacement(sorted(sites), k))


def apply_perm(S, sym):
    """Images of the sites in S under the atom permutation of sym (order kept, not sorted)."""
    return [sym.permutations[s] for s in S]


def orbits(multisets, syms):
    """Splits multisets into orbits under the operations syms.

    Args:
        multisets (list): sorted tuples, e.g. from site_multisets
        syms (list): the symmetry operations (must form a group)
    Returns:
        list of (S_0, members), where S_0 is the lexicographically smallest member of
        the orbit and members is a dict {S: g_S} with sorted(pi_{g_S} S_0) == S for
        every member S (S_0 itself included).
    """
    assigned = set()
    out = []
    for S0 in sorted(multisets):
        if S0 in assigned:
            continue
        members = {}
        for sym in syms:
            S = tuple(sorted(apply_perm(S0, sym)))
            if S not in members:
                members[S] = sym
        # S_0 is the first unassigned multiset in lexicographic order, so it is the
        # minimum of its orbit unless syms is not closed
        if min(members) != S0:
            raise Exception('The symmetry operations do not form a group: orbit of {} contains {}.'.format(
                S0, min(members)))
        assigned.update(members)
        out.append((S0, members))
    return out


def stabilizer(S0, syms):
    """Operations g with sorted(pi_g S0) == S0."""
    S0 = tuple(S0)
    return [sym for sym in syms if tuple(sorted(apply_perm(S0, sym))) == S0]


# ---------------------------------------------------------------------------
# no spin-orbit coupling (--noso)
# ---------------------------------------------------------------------------

def spin_rotation_generators():
    """Two rotations, about z and about x (Cartesian), by the angle theta with
    cos(theta) = 3/5, sin(theta) = 4/5.

    theta/pi is irrational (Niven's theorem: the only rational values of cos at
    rational multiples of pi are 0, +-1/2, +-1), so each rotation generates a dense
    subgroup of the rotations about its axis. In a finite-dimensional
    representation, a vector invariant under a dense subgroup is invariant under its
    closure, and two different axes generate all of SO(3). Invariance under these
    two rotations is therefore exactly invariance under all of SO(3), for any tensor
    rank, while the entries stay rational. (A finite discretization such as C6
    about an axis is exact only up to rank 5.)
    """
    c, s = sympy.Rational(3, 5), sympy.Rational(4, 5)
    Uz = sympy.Matrix([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    Ux = sympy.Matrix([[1, 0, 0], [0, c, -s], [0, s, c]])
    return [Uz, Ux]


def noso_group(syms, C=None):
    """Paramagnetic symmetry group without spin-orbit coupling.

    Without SOC the nonmagnetic group is G_spatial x SO(3)_spin (x T). It is
    generated by

    - every operation of syms with no action on spin: Rs = I, or -I for
      operations containing time reversal (same R and permutations), and
    - global spin rotations (R = I, Rs = U, identity permutation), see
      :func:`spin_rotation_generators`. They fix every site, so they are in every
      stabilizer and do not change the orbits.

    Indices of type 's' (the moment slots and spin-type response indices)
    transform with Rs, all real-space index types with R.

    Args:
        syms: operations of the nonmagnetic group, in the basis used for the
            symmetrization.
        C (optional[matrix]): maps Cartesian coordinates to that basis
            (x_basis = C x_cart). The spin rotations are defined in Cartesian
            coordinates and converted with C. None means the basis is Cartesian.

    Returns:
        list of Symmetry
    """
    from .symmetry import Symmetry
    out = []
    for sym in syms:
        Rs = -sympy.eye(3) if sym.has_T else sympy.eye(3)
        out.append(Symmetry(sym.R, sym.has_T, Rs=Rs, permutations=dict(sym.permutations)))
    identity = {a: a for a in syms[0].permutations}
    for U in spin_rotation_generators():
        if C is not None:
            U = C * U * C.inv()
        out.append(Symmetry(sympy.eye(3), False, Rs=U, permutations=dict(identity)))
    return out


# ---------------------------------------------------------------------------
# transformations that work for both Tensor and NumTensor
# ---------------------------------------------------------------------------

def transform_tensor(X, sym):
    """X.transform(sym); vectorised (tensors.transform_columns) for NumTensor."""
    if isinstance(X, NumTensor):
        return transform_columns(X, sym)
    return X.transform(sym)


def convert_tensor(X, T):
    """X.convert(T, in_place=False); vectorised (tensors.convert_columns) for NumTensor."""
    if isinstance(X, NumTensor):
        return convert_columns(X, T)
    return X.convert(T, in_place=False)


def permute_slots(X, perm):
    """Slot relabelling X_p[ind_p] = X[ind], ind_p[perm[i]] = ind[i] (perm over all slots)."""
    if list(perm) == list(range(len(perm))):
        return X
    if isinstance(X, NumTensor):
        return with_columns(X, permute_index_slots(X.t, perm, X.dim1))
    return permute_ham_slots(X, perm)


# ---------------------------------------------------------------------------
# block operations
# ---------------------------------------------------------------------------

def canon_slots(X, S_t, n_op):
    """Reorders the spin slots of X (which start at n_op and carry the sites S_t) so that
    they follow sorted(S_t). The response slots are untouched.

    All spin slots have the same index type, so this is a pure relabelling.
    """
    perm = list(range(n_op)) + [n_op + p for p in sort_perm(list(S_t))]
    return permute_slots(X, perm)


def transform_block(X, sym, S, n_op):
    """Transforms the block X^(S) by sym.

    Returns:
        (S_t, X_t): S_t = sorted(pi_sym S) and X_t = canon(sym . X), the block for S_t.
    """
    S_img = apply_perm(S, sym)
    X_t = transform_tensor(X, sym)
    X_t = canon_slots(X_t, S_img, n_op)
    return tuple(sorted(S_img)), X_t


def same_site_perms(S, n_op):
    """Transpositions of spin slots that carry the same site, offset by n_op."""
    return [(a + n_op, b + n_op) for (a, b) in find_perms(list(S))]


def _trans_transposition(X, perm, params):
    p = list(range(X.dim2))
    p[perm[0]] = perm[1]
    p[perm[1]] = perm[0]
    return permute_slots(X, p)


def _trans_stab(X, sym, params):
    """trans_func for symmetr / symmetr_nullspace: X -> canon(sym . X) for a stabilizer op of S0."""
    S0, n_op = params
    S_t, X_t = transform_block(X, sym, S0, n_op)
    if S_t != tuple(S0):
        raise Exception('Operation is not in the stabilizer of {}'.format(S0))
    return X_t


def _solve_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds):
    """Orthonormal basis of the solution space of the block X^(S0) (NumTensor mode).

    Uses symmetrize.symmetr_nullspace for every step. The slot symmetry is a pure index
    permutation, so it gives the starting basis directly (symmetrize.permutation_basis).
    """
    B = permutation_basis(X, [(_transposition(X.dim2, a, b), 1) for (a, b) in same_site_perms(S0, n_op)])
    if s_opt.debug_time:
        print('  slot symmetry: {} -> {} unknowns'.format(len(X.inds), B.shape[1]))
    if onsager:
        B = symmetr_nullspace(same_op_perms(X), X, trans_same_op_columns, None, s_opt, B0=B,
                              return_basis=True)
    if sym_inds is not None:
        for perms, params in sym_inds_constraints(X, *sym_inds):
            B = symmetr_nullspace(perms, X, trans_sym_inds_columns, params, s_opt, B0=B, return_basis=True)
    B = symmetr_nullspace(stab, X, _trans_stab, (tuple(S0), n_op), s_opt, B0=B, return_basis=True)
    return B


def _transposition(rank, a, b):
    p = list(range(rank))
    p[a], p[b] = b, a
    return p


def symmetrize_block(S0, stab, X, s_opt, onsager=False, n_op=None, sym_inds=None):
    """Symmetrizes the orbit-representative block X^(S0).

    The order is: slot symmetry (cheap, reduces the number of unknowns), Onsager
    relations, optional symmetric/antisymmetric response indices and finally the
    stabilizer. For NumTensor (the default numerical mode) all steps use
    symmetrize.symmetr_nullspace; the slot symmetry gives its starting basis
    (symmetrize.permutation_basis). For Tensor (symbolic mode) all steps use
    symmetrize.symmetr. Both give the result in the same form.

    Args:
        S0 (tuple): the sites of the spin slots
        stab (list): the stabilizer of S0
        X: the (unsymmetrized) block; transformation rules must be defined
        s_opt (SymmetrOpt): options for symmetrize.symmetr
        onsager (bool): whether to apply symmetrize_same_op
        n_op (int): number of response indices; defaults to X.dim2 - len(S0)
        sym_inds (tuple or None): (sym_inds, asym_inds, T_sym_inds, T_asym_inds) passed to
            symmetrize.symmetrize_sym_inds
    """
    if n_op is None:
        n_op = X.dim2 - len(S0)
    if isinstance(X, NumTensor) and not getattr(s_opt, 'legacy', False):
        C, pivs = basis_to_rref(_solve_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds),
                                s_opt.num_prec)
        return rref_to_numtensor(X, C, pivs)
    if isinstance(X, NumTensor):
        X = with_columns(X, X.t.copy())
    perms = same_site_perms(S0, n_op)
    if len(perms) > 0:
        X = symmetr(perms, X, _trans_transposition, None, s_opt)
    if onsager:
        X = symmetrize_same_op(X, s_opt)
    if sym_inds is not None:
        X = symmetrize_sym_inds(X, sym_inds[0], sym_inds[1], sym_inds[2], sym_inds[3], s_opt)
    X = symmetr(stab, X, _trans_stab, (tuple(S0), n_op), s_opt)
    return X


def generate_orbit(X0, S0, members, n_op):
    """Generates all blocks of the orbit of S0 from the symmetrized representative X0.

    Args:
        members (dict): {S: g_S} as returned by orbits
    Returns:
        dict {S: X^(S)}
    """
    blocks = {tuple(S0): X0}
    for S, g in members.items():
        if tuple(S) == tuple(S0):
            continue
        S_t, X_t = transform_block(X0, g, S0, n_op)
        assert S_t == tuple(S), (S_t, S)
        blocks[tuple(S)] = X_t
    return blocks


def map_orbits(orbits_list, sym):
    """Images of orbits [(S_0, [S, ...])] under sym, in the same form (S_0 the smallest member).

    Used for -p2: sym maps the projected atom to the second one, so it is not in the group
    used for the orbits and can map an orbit to a different one.
    """
    out = []
    for S0, members in orbits_list:
        imgs = sorted(tuple(sorted(apply_perm(S, sym))) for S in members)
        out.append((imgs[0], imgs))
    return sorted(out)


def _columns_to_tensor(X, C, pivs, name, num_prec, round_prec=None, float_vals=None):
    """Tensor with component i = sum_j C[i, j] x_{pivs[j]}, coefficients recognised as exact
    numbers like in NumTensor.convert2tensor (unrecognised ones rounded to round_prec digits)."""
    from .tensors import get_float_vals, recognize_float, var_name
    out = Tensor(0, X.dim1, X.dim2, ind_types=X.ind_types)
    if X.trans_type is not None:
        out.def_trans(ind_trans=X.ind_trans, T_comp=X.T_comp, P_trans=X.P_trans, T_trans=X.T_trans,
                      permute_inds=X.permute_inds)
    if X.G is not None:
        out.def_metric(X.G)
    xs = [sympy.Symbol(var_name(name, X.inds[p], X.dim1)) for p in pivs]
    if float_vals is None and num_prec is not None:
        float_vals = get_float_vals()
    cache = {}

    def exact(c):
        if num_prec is None:
            return c
        key = round(c, 12)
        if key not in cache:
            cache[key] = recognize_float(c, num_prec, vals=float_vals, round_prec=round_prec)
        return cache[key]

    thr = num_prec if num_prec is not None else 0.
    nz_rows, nz_cols = (np.abs(C) > thr).nonzero()
    terms = {}
    for i, j in zip(nz_rows, nz_cols):
        terms.setdefault(i, []).append(exact(C[i, j]) * xs[j])
    for i, ts in terms.items():
        out[X.inds[i]] = sympy.Add(*ts)
    return out


def sublat_blocks_num(S0, members, stab, X, s_opt, onsager=False, n_op=None, sym_inds=None, T=None,
                      name='x', sym2=None):
    """Symmetrizes the representative of one orbit and generates all its blocks (NumTensor mode).

    Equivalent to symmetrize_block + generate_orbit + NumTensor.convert2tensor, but never
    forms the N x N matrices of NumTensor (N = 3**rank), so that ranks of 9 and more fit in
    memory.

    Args:
        T (sympy matrix, optional): if given, the blocks are converted by T at the end
            (--transform-result).
        name (str): name of the free parameters
        sym2 (Symmetry, optional): if given, every block is also transformed by sym2
            (transform_block), which gives the blocks of the projection on the atom that
            sym2 maps the projected atom to (-p2).
    Returns:
        dict {S: Tensor}, or (blocks, blocks2) if sym2 is given
    """
    if n_op is None:
        n_op = X.dim2 - len(S0)
    B = _solve_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds)
    C0, pivs = basis_to_rref(B, s_opt.num_prec)
    X0 = with_columns(X, C0)
    from .tensors import get_float_vals, recognition_near_misses, print_near_miss_warning
    float_vals = get_float_vals() if s_opt.num_prec is not None else None
    warn_prec = getattr(s_opt, 'num_warn_prec', None)
    near = []  # near misses of the recognition, one warning per orbit

    def finish(Xb):
        if T is not None:
            Xb = convert_columns(Xb, T)
        if warn_prec is not None and s_opt.num_prec is not None:
            n, c, d = recognition_near_misses(Xb.t[np.abs(Xb.t) > 1e-14], s_opt.num_prec, warn_prec,
                                              vals=float_vals)
            if n:
                near.append((d, c, n))
        return _columns_to_tensor(X, Xb.t, pivs, name, s_opt.num_prec,
                                  round_prec=s_opt.round_prec, float_vals=float_vals)

    blocks = {}
    blocks2 = {}
    for S, g in members.items():
        if tuple(S) == tuple(S0):
            Xb = X0
        else:
            S_t, Xb = transform_block(X0, g, S0, n_op)
            assert S_t == tuple(S), (S_t, S)
        blocks[tuple(S)] = finish(Xb)
        if sym2 is not None:
            S2, Xb2 = transform_block(Xb, sym2, S, n_op)
            blocks2[S2] = finish(Xb2)
    if near:
        d, c, _ = max(near)
        print_near_miss_warning(sum(x[2] for x in near), c, d, s_opt.num_prec, warn_prec,
                                where='in the blocks of orbit {}, '.format(tuple(S0)))
    if sym2 is not None:
        return blocks, blocks2
    return blocks


# ---------------------------------------------------------------------------
# result container and order-parameter helper
# ---------------------------------------------------------------------------

def moment_symbols(sites, names=None):
    """Default sympy symbols m_1x, m_1y, ... for the given sites.

    Returns:
        dict {(site, a): symbol} with a in 0, 1, 2
    """
    if names is None:
        names = {s: str(s) for s in sites}
    out = {}
    for s in sites:
        for a in range(3):
            out[(s, a)] = sympy.Symbol('m_{}{}'.format(names[s], COMPS[a]))
    return out


class SublatExpansion(object):
    """Result of a sublattice-resolved expansion of one order.

    Attributes:
        blocks (dict): {S: Tensor}, S a sorted tuple of sites; all blocks, including the
            generated ones. Slot order of each block follows its key.
        sites (list): the magnetic sites (1-based input atom indices)
        order (int): the order k of the expansion
        n_op (int): the number of response indices
        orbits (list): [(S_0, [S, ...])], the orbit representatives and their members
    """

    def __init__(self, blocks, sites, order, n_op, orbits=None, op_types=None):
        self.blocks = blocks
        self.sites = list(sites)
        self.order = order
        self.n_op = n_op
        self.orbits = orbits
        self.op_types = op_types

    @property
    def free_symbols(self):
        """The free parameters of the expansion."""
        out = set()
        for X in self.blocks.values():
            for ind in X:
                v = X[ind]
                if isinstance(v, sympy.Basic):
                    out |= v.free_symbols
        return out

    def response_tensor(self, symbols=None):
        """The response tensor as a Tensor of rank n_op whose entries are polynomials in the moments."""
        if symbols is None:
            symbols = moment_symbols(self.sites)
        out = Tensor(0, 3, self.n_op)
        for S, X in self.blocks.items():
            for ind in X:
                c = X[ind]
                if c == 0:
                    continue
                mon = 1
                for i, s in enumerate(S):
                    mon *= symbols[(s, ind[self.n_op + i])]
                ind_r = tuple(ind[:self.n_op])
                out[ind_r] += c * mon
        return out

    def to_sympy(self, symbols=None):
        """The response tensor as a sympy object (Matrix for rank 2, Array otherwise).

        Entries are polynomials in the moments, by default in the symbols m_1x, m_1y, ...
        (see moment_symbols). symbols, if given, is a dict {(site, a): symbol}.
        """
        X = self.response_tensor(symbols)
        if self.n_op == 0:
            return X[()] if () in X.t else 0
        shape = (3,) * self.n_op
        if self.n_op == 2:
            return sympy.Matrix(3, 3, lambda i, j: sympy.expand(X[(i, j)]))
        arr = sympy.MutableDenseNDimArray.zeros(*shape)
        for ind in X:
            arr[ind] = sympy.expand(X[ind])
        return arr

    def pprint(self, latex=False):
        """Prints one polynomial per response component, like mham.print_Ham."""
        print('Sublattice-resolved expansion, order {}, magnetic sites {}.'.format(self.order, self.sites))
        if self.orbits is not None:
            print('Orbits of site multisets (representative: members):')
            for S0, members in self.orbits:
                print('  {}: {}'.format(S0, sorted(members)))
        X = self.response_tensor()
        comps = ['x', 'y', 'z']
        for ind in sorted(X):
            val = sympy.expand(X[ind])
            name = ''.join(comps[i] for i in ind)
            if latex:
                print('{}: {}'.format(name, sympy.latex(val)))
            else:
                print('{}:'.format(name))
                sympy.pprint(val)

    def __str__(self):
        return 'SublatExpansion(order={}, sites={}, blocks={})'.format(self.order, self.sites,
                                                                       sorted(self.blocks.keys()))


def op_substitution(defs, sites=None, names=None):
    """Substitution of sublattice moments by order parameters.

    Args:
        defs (dict): {name: {site: coefficient}}, e.g. {'M': {1: 1, 2: 1}, 'L': {1: 1, 2: -1}}
            defines M = m_1 + m_2, L = m_1 - m_2.
        sites (list, optional): the sites to substitute. Defaults to all sites in defs.
        names (dict, optional): passed to moment_symbols.
    Returns:
        dict {m_1x: (M_x + L_x)/2, ...}
    Raises:
        ValueError if the definition matrix is not square and invertible.
    """
    op_names = list(defs)
    if sites is None:
        sites = sorted(set(s for d in defs.values() for s in d))
    A = sympy.Matrix(len(op_names), len(sites),
                     lambda i, j: sympy.nsimplify(defs[op_names[i]].get(sites[j], 0)))
    if A.rows != A.cols:
        raise ValueError('The order-parameter definition needs as many order parameters ({}) as sites ({}).'.format(
            A.rows, A.cols))
    if A.det() == 0:
        raise ValueError('The order-parameter definition matrix is not invertible.')
    Ai = A.inv()
    msym = moment_symbols(sites, names)
    sub = {}
    for j, s in enumerate(sites):
        for a in range(3):
            expr = 0
            for i, o in enumerate(op_names):
                expr += Ai[j, i] * sympy.Symbol('{}_{}'.format(o, COMPS[a]))
            sub[msym[(s, a)]] = expr
    return sub
