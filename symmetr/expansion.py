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
import time

import numpy as np
import sympy

from .tensors import Tensor, NumTensor
from .symmetrize import symmetr, symmetrize_same_op, symmetrize_sym_inds, get_rref
from .sites import sort_perm, find_perms, permute_ham_slots

__all__ = ['site_multisets', 'apply_perm', 'orbits', 'stabilizer', 'canon_slots', 'transform_block',
           'same_site_perms', 'symmetrize_block', 'generate_orbit', 'SublatExpansion', 'op_substitution',
           'moment_symbols']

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
# numerical kernels for NumTensor
# ---------------------------------------------------------------------------
# NumTensor stores its components as rows of X.t (columns are the free parameters).
# The rows follow tensors.makeinds, in which the FIRST index varies fastest. Reshaping a
# row vector of length 3**rank in C order therefore gives an array whose axis rank-1-l
# corresponds to tensor index l.

def _axis(l, rank):
    return rank - 1 - l


def _num_apply_mats(t, mats, dim1):
    """Applies mats[l] to index l of every column of t (shape (dim1**rank, n_free))."""
    rank = len(mats)
    n_free = t.shape[1]
    a = t.reshape((dim1,) * rank + (n_free,))
    for l, M in enumerate(mats):
        if M is None:
            continue
        ax = _axis(l, rank)
        a = np.tensordot(M, a, axes=([1], [ax]))
        a = np.moveaxis(a, 0, ax)
    return np.ascontiguousarray(a).reshape(dim1 ** rank, n_free)


def _num_permute_slots(t, perm, dim1):
    """Y[ind_p] = X[ind] with ind_p[perm[i]] = ind[i], for every column of t."""
    rank = len(perm)
    n_free = t.shape[1]
    a = t.reshape((dim1,) * rank + (n_free,))
    axes = [0] * (rank + 1)
    for i in range(rank):
        axes[_axis(perm[i], rank)] = _axis(i, rank)
    axes[rank] = rank
    return np.ascontiguousarray(np.transpose(a, axes)).reshape(dim1 ** rank, n_free)


def _num_copy(X):
    """A deep copy of a NumTensor (NumTensor.copy shares the underlying array)."""
    out = X.copy0()
    out.t = X.t.copy()
    return out


def _trans_mats(X, sym):
    """The per-index matrices (as numpy arrays) and the overall T factor for X.transform(sym)."""
    mats = []
    for i in range(X.dim2):
        if X.trans_type == 1:
            R = sym.get_R(X.ind_trans[i])
        else:
            R = sym.R
        if X.is_contravar(i):
            mats.append(np.array(R, dtype=float))
        else:
            mats.append(np.array(R.inv().T, dtype=float))
    factor = 1.
    if X.trans_type == 1:
        if sym.has_T and X.T_comp == -1:
            factor = -1.
    else:
        if sym.has_T and X.T_trans == -1:
            factor *= -1.
        if np.linalg.det(mats[0]) < 0 and X.P_trans == -1:
            factor *= -1.
    return mats, factor


def transform_tensor(X, sym):
    """Same as X.transform(sym), but vectorised for NumTensor."""
    if not isinstance(X, NumTensor):
        return X.transform(sym)
    if X.trans_type is None:
        raise Exception('To transform the tensor, the transformation rules must be defined')
    if X.trans_type == 1 and X.permute_inds is not None and sym.has_T:
        # rare case, keep the reference implementation
        return X.transform(sym)
    mats, factor = _trans_mats(X, sym)
    out = X.copy0()
    out.t = factor * _num_apply_mats(X.t, mats, X.dim1)
    return out


def convert_tensor(X, T):
    """Same as X.convert(T, in_place=False), but vectorised for NumTensor."""
    if not isinstance(X, NumTensor):
        return X.convert(T, in_place=False)
    mat1 = np.array(T, dtype=float)
    mat2 = np.array(T.inv().T, dtype=float)
    mats = [mat1 if X.is_contravar(l) else mat2 for l in range(X.dim2)]
    out = X.copy0()
    out.t = _num_apply_mats(X.t, mats, X.dim1)
    if X.G is not None:
        out.G = T * X.G * T.T
        out.Gi = T.T.inv() * X.Gi * T.inv()
    return out


def permute_slots(X, perm):
    """Slot relabelling X_p[ind_p] = X[ind], ind_p[perm[i]] = ind[i] (perm over all slots)."""
    if list(perm) == list(range(len(perm))):
        return X
    if isinstance(X, NumTensor):
        out = X.copy0()
        out.t = _num_permute_slots(X.t, perm, X.dim1)
        return out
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
    S0, n_op = params
    S_t, X_t = transform_block(X, sym, S0, n_op)
    if S_t != tuple(S0):
        raise Exception('Operation is not in the stabilizer of {}'.format(S0))
    return X_t


def _slot_symmetric_basis(X, S0, n_op):
    """Orthonormal basis (columns) of the components of X that are symmetric under
    permutations of spin slots carrying the same site. Returns an array (N, r)."""
    groups = {}
    for i, s in enumerate(S0):
        groups.setdefault(s, []).append(n_op + i)
    groups = [groups[s] for s in sorted(groups)]
    cols = {}
    rows = []
    col_of_row = []
    for row, ind in enumerate(X.inds):
        key = tuple(ind[:n_op]) + tuple(tuple(sorted(ind[p] for p in g)) for g in groups)
        if key not in cols:
            cols[key] = len(cols)
        rows.append(row)
        col_of_row.append(cols[key])
    B = np.zeros((len(X.inds), len(cols)))
    B[rows, col_of_row] = 1.
    B /= np.linalg.norm(B, axis=0)
    return B


def _num_onsager(X, B):
    """symmetrize.symmetrize_same_op's transformation, applied to the columns of B."""
    rank = X.dim2
    perm = list(range(rank))
    perm[0], perm[1] = 1, 0
    BT = -X.T_comp * _num_permute_slots(B, perm, X.dim1)
    ind_types_T = [X.ind_types[perm[i]] for i in range(rank)]
    mats = [None] * rank
    for i in range(rank):
        if ind_types_T[i] != X.ind_types[i]:
            Gt = X.Gi if ind_types_T[i] == 1 else X.G
            if Gt is None:
                raise Exception('Metric tensor not defined')
            mats[i] = np.array(Gt, dtype=float)
    if any(M is not None for M in mats):
        BT = _num_apply_mats(BT, mats, X.dim1)
    return BT


def _nullspace_update(B, B_t, num_prec):
    """Restricts the span of the orthonormal columns of B to vectors invariant under the
    linear map whose images of the columns of B are B_t."""
    if B.shape[1] == 0:
        return B
    M = B_t - B
    # B has at most as many columns as rows, so the reduced SVD gives the full Vh
    _, S, Vh = np.linalg.svd(M, full_matrices=False)
    null = Vh[np.abs(S) < num_prec, :]
    return B @ null.T


def _basis_to_rref(B, s_opt):
    """Free-parameter form of the solution space spanned by the columns of B.

    Returns (C, pivs): component i of the tensor is sum_j C[i, j] x_{pivs[j]}, i.e. the free
    parameters are the pivot components of the reduced row echelon form of B^T, exactly as
    in symmetrize.symmetr. C is rounded to s_opt.round_prec like the result of symmetr.
    """
    if B.shape[1] == 0:
        return np.zeros((B.shape[0], 0)), []
    num_prec = s_opt.num_prec if s_opt.num_prec is not None else 1e-10
    V2_rref, pivs = get_rref(np.ascontiguousarray(B.T), num_prec)
    if len(pivs) != B.shape[1]:
        raise Warning('Issue with rref of the solution space, results are likely to be wrong!!!')
    C = np.ascontiguousarray(V2_rref.T)
    if s_opt.round_prec is not None:
        C = np.round(C, s_opt.round_prec)
    return C, list(pivs)


def _rref_to_numtensor(X, C, pivs):
    out = X.copy0()
    out.t = np.zeros((len(X.inds), len(X.inds)))
    for j, p in enumerate(pivs):
        out.t[:, p] = C[:, j]
    return out


def _basis_to_numtensor(X, B, s_opt):
    """Converts the basis B of the solution space to the NumTensor form used by symmetrize.symmetr."""
    C, pivs = _basis_to_rref(B, s_opt)
    return _rref_to_numtensor(X, C, pivs)


def _numtensor_to_basis(X):
    """Orthonormal basis of the column space of X.t."""
    U, S, _ = np.linalg.svd(X.t, full_matrices=False)
    return U[:, S > 1e-10]


def _solve_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds):
    """Fast path of symmetrize_block for NumTensor.

    Works on an orthonormal basis of the solution space instead of the full
    N x N representation used by symmetrize.symmetr: the slot-symmetric subspace is
    built directly, and every further constraint X = A X is imposed by a nullspace
    computation on that (much smaller) basis. The result is returned in the same form
    (and with the same choice of free parameters) as symmetrize.symmetr would give.
    """
    num_prec = s_opt.num_prec if s_opt.num_prec is not None else 1e-10
    debug_time = s_opt.debug_time
    t0 = time.perf_counter()
    B = _slot_symmetric_basis(X, S0, n_op)
    if debug_time:
        print('  slot symmetry: {} -> {} unknowns'.format(len(X.inds), B.shape[1]))
    if onsager:
        B = _nullspace_update(B, _num_onsager(X, B), num_prec)
        if debug_time:
            print('  Onsager: {} unknowns'.format(B.shape[1]))
    if sym_inds is not None:
        Xt = _basis_to_numtensor(X, B, s_opt)
        Xt = symmetrize_sym_inds(Xt, sym_inds[0], sym_inds[1], sym_inds[2], sym_inds[3], s_opt)
        B = _numtensor_to_basis(Xt)
    mats_cache = []
    for sym in stab:
        S_img = apply_perm(S0, sym)
        if tuple(sorted(S_img)) != tuple(S0):
            raise Exception('Operation is not in the stabilizer of {}'.format(S0))
        mats, factor = _trans_mats(X, sym)
        B_t = factor * _num_apply_mats(B, mats, X.dim1)
        perm = list(range(n_op)) + [n_op + p for p in sort_perm(S_img)]
        B_t = _num_permute_slots(B_t, perm, X.dim1)
        B = _nullspace_update(B, B_t, num_prec)
        if B.shape[1] == 0:
            break
    if debug_time:
        print('  stabilizer ({} ops): {} free parameters, {:.2f} s'.format(
            len(stab), B.shape[1], time.perf_counter() - t0))
    return B


def _symmetrize_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds):
    return _basis_to_numtensor(X, _solve_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds), s_opt)


def symmetrize_block(S0, stab, X, s_opt, onsager=False, n_op=None, sym_inds=None):
    """Symmetrizes the orbit-representative block X^(S0).

    The order is: slot symmetry (cheap, reduces the number of unknowns), Onsager
    relations, optional symmetric/antisymmetric response indices and finally the
    stabilizer. For Tensor all steps use symmetrize.symmetr. For NumTensor (the
    default numerical mode) the same constraints are imposed on an orthonormal basis
    of the solution space (see _symmetrize_block_num), which is much faster at high
    rank; the result has the same form as from symmetrize.symmetr.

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
    if isinstance(X, NumTensor) and not getattr(s_opt, 'exp_sublat_reference', False):
        return _symmetrize_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds)
    if isinstance(X, NumTensor):
        X = _num_copy(X)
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


def _transform_columns(X, C, sym, S, n_op):
    """canon(sym . X) for the tensor whose components are the columns of C (see transform_block)."""
    S_img = apply_perm(S, sym)
    mats, factor = _trans_mats(X, sym)
    C_t = factor * _num_apply_mats(C, mats, X.dim1)
    perm = list(range(n_op)) + [n_op + p for p in sort_perm(S_img)]
    return tuple(sorted(S_img)), _num_permute_slots(C_t, perm, X.dim1)


def _columns_to_tensor(X, C, pivs, name, num_prec):
    """Tensor with component i = sum_j C[i, j] x_{pivs[j]}, coefficients recognised as exact
    numbers like in NumTensor.convert2tensor."""
    from .tensors import get_float_vals, approximate_float, var_name
    out = Tensor(0, X.dim1, X.dim2, ind_types=X.ind_types)
    if X.trans_type is not None:
        out.def_trans(ind_trans=X.ind_trans, T_comp=X.T_comp, P_trans=X.P_trans, T_trans=X.T_trans,
                      permute_inds=X.permute_inds)
    if X.G is not None:
        out.def_metric(X.G)
    xs = [sympy.Symbol(var_name(name, X.inds[p], X.dim1)) for p in pivs]
    float_vals = get_float_vals() if num_prec is not None else None
    cache = {}

    def exact(c):
        if num_prec is None:
            return c
        key = round(c, 12)
        if key not in cache:
            cache[key] = approximate_float(c, num_prec, vals=float_vals)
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
                      name='x'):
    """Symmetrizes the representative of one orbit and generates all its blocks (NumTensor mode).

    Equivalent to symmetrize_block + generate_orbit + NumTensor.convert2tensor, but never
    forms the N x N matrices of NumTensor (N = 3**rank), so that ranks of 9 and more fit in
    memory.

    Args:
        T (sympy matrix, optional): if given, the blocks are converted by T at the end
            (--transform-result).
        name (str): name of the free parameters
    Returns:
        dict {S: Tensor}
    """
    if n_op is None:
        n_op = X.dim2 - len(S0)
    B = _solve_block_num(S0, stab, X, s_opt, onsager, n_op, sym_inds)
    C0, pivs = _basis_to_rref(B, s_opt)
    blocks = {}
    for S, g in members.items():
        if tuple(S) == tuple(S0):
            C = C0
        else:
            S_t, C = _transform_columns(X, C0, g, S0, n_op)
            assert S_t == tuple(S), (S_t, S)
        if T is not None:
            mat1 = np.array(T, dtype=float)
            mat2 = np.array(T.inv().T, dtype=float)
            C = _num_apply_mats(C, [mat1 if X.is_contravar(l) else mat2 for l in range(X.dim2)], X.dim1)
        blocks[tuple(S)] = _columns_to_tensor(X, C, pivs, name, s_opt.num_prec)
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
