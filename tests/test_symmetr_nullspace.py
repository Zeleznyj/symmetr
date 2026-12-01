"""symmetrize.symmetr_nullspace must give the same result as symmetrize.symmetr_legacy.

The ordinary (non-expansion) response tensors are symmetrized with both functions and the
results are compared, including the choice of free parameters.
"""
import numpy as np
import pytest
import sympy

from symmetr import parse, symT
from symmetr import symmetrize as sz
from symmetr.symmetry import Symmetry
from symmetr.funcs_main import def_symmetr_opt, determine_onsager
from symmetr.tensors import (NumTensor, transform_columns, convert_columns, permute_index_slots,
                             permute_inds_columns, with_columns)
from symmetr.sites import permute_ham_slots


def _setup(cmd):
    opt = parse(cmd)
    syms = symT.get_syms(opt)
    T = symT.get_T(opt)
    for sym in syms:
        sym.convert(T, in_place=True)
    G = T * symT.get_metric(opt) * T.T
    n = len(opt['op_types'])
    ind_types = (1,) * opt['op_lengths'][0] + (-1,) * opt['op_lengths'][1]
    Xs = []
    for T_comp in [-1, 1]:
        X = NumTensor('s', 3, n, ind_types=ind_types)
        X.def_trans(ind_trans=opt['op_types'], T_comp=T_comp)
        X.def_metric(G)
        Xs.append(X)
    return opt, syms, Xs


def _copy(X):
    return with_columns(X, X.t.copy())


CASES = ['res j E -f CrMnSb/findsym_canted.in', 'res j E -f IrMn3/findsym.in', 'res s.j E -f IrMn3/findsym.in',
         'res j E -f MnTe/findsym.in', 'res s E -f MnTe/findsym.in', 'res j E.E -f IrMn3/findsym.in',
         'res j E -f CrMnSb/findsym_canted.in --basis abc']


@pytest.mark.parametrize('cmd', CASES)
def test_same_as_symmetr(cmd):
    opt, syms, Xs = _setup(cmd)
    s_opt = def_symmetr_opt(opt)
    s_leg = def_symmetr_opt(opt)
    s_leg.legacy = True
    for X in Xs:
        old = sz.symmetrize_res(syms, _copy(X), -1, s_leg)
        # the default symmetr (wrapper) uses symmetr_nullspace
        assert np.allclose(sz.symmetrize_res(syms, _copy(X), -1, s_opt).t, old.t, atol=1e-10)
        new = sz.symmetr_nullspace(syms, X, sz.trans_columns, None, s_opt)
        assert np.allclose(old.t, new.t, atol=1e-10)
        if determine_onsager(opt['op_types'], opt['op_lengths']):
            old2 = sz.symmetrize_same_op(_copy(old), s_leg)
            # through the wrapper (symmetrize_same_op passes the permutation as a dict)
            assert np.allclose(sz.symmetrize_same_op(_copy(old), s_opt).t, old2.t, atol=1e-10)
            new2 = sz.symmetr_nullspace(sz.same_op_perms(X), new, sz.trans_same_op_columns, None, s_opt)
            assert np.allclose(old2.t, new2.t, atol=1e-10)
        # symmetric and antisymmetric indices (as --sym-inds / --asym-inds)
        if X.dim2 == 3:
            for inds in [([(1, 2)], None, None, None), (None, [(1, 2)], None, None),
                         (None, None, [(1, 2)], None)]:
                old3 = sz.symmetrize_sym_inds(_copy(old), *inds, s_opt=s_leg)
                new3 = new
                for perms, params in sz.sym_inds_constraints(X, *inds):
                    new3 = sz.symmetr_nullspace(perms, new3, sz.trans_sym_inds_columns, params, s_opt)
                assert np.allclose(old3.t, new3.t, atol=1e-10)
                assert np.allclose(sz.symmetrize_sym_inds(_copy(old), *inds, s_opt=s_opt).t, old3.t, atol=1e-10)


def _random_sym():
    R = sympy.Matrix([[1, 2, 0], [0, 1, 3], [1, 0, 1]])
    Rs = sympy.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    return Symmetry(R=R, has_T=True, Rs=Rs)


def test_column_kernels():
    rng = np.random.default_rng(0)
    X = NumTensor('s', 3, 4, ind_types=(1, -1, -1, 1))
    X.def_trans(ind_trans=['v', 'E', 's', 's'], T_comp=-1)
    G = sympy.Matrix([[2, 1, 0], [1, 2, 0], [0, 0, 3]])
    X.def_metric(G)
    X.t = rng.random((81, 81))
    sym = _random_sym()
    assert np.allclose(X.transform(sym).t, transform_columns(X, sym).t)
    T = sympy.Matrix([[2, 1, 0], [0, 1, 0], [0, 0, 3]])
    assert np.allclose(X.convert(T, in_place=False).t, convert_columns(X, T).t)
    perm = [2, 0, 3, 1]
    assert np.allclose(permute_ham_slots(_copy(X), perm).t, permute_index_slots(X.t, perm, 3))
    # the index permutation of symmetrize_same_op, with the metric (indices 0 and 1 differ in type)
    perm = [1, 0, 2, 3]
    X_T = X.copy0()
    for ind in X:
        X_T[tuple(ind[perm[i]] for i in range(4))] = 0.5 * X[ind]
    X_T.ind_types = tuple(X.ind_types[perm[i]] for i in range(4))
    for i in range(4):
        if X_T.ind_types[i] != X.ind_types[i]:
            X_T.reverse_index(i)
    assert np.allclose(X_T.t, permute_inds_columns(X, perm, 0.5).t)


@pytest.mark.parametrize('sign', [1, -1])
def test_permutation_basis(sign):
    X = NumTensor('s', 3, 3)
    perms = [[0, 2, 1], [1, 0, 2]]
    s_opt = sz.SymmetrOpt(num_prec=1e-3, round_prec=3, numX=True)

    def trans(X, perm, params):
        out = with_columns(X, sign * permute_index_slots(X.t, perm, 3))
        return out

    old = sz.symmetr_legacy(perms, _copy(X), lambda X, p, params: with_columns(X, sign * permute_ham_slots(
        _copy(X), p).t), None, s_opt)
    B = sz.permutation_basis(X, [(p, sign) for p in perms])
    assert np.allclose(B.T @ B, np.eye(B.shape[1]))
    new = sz.symmetr_nullspace([], X, trans, None, s_opt, B0=B)
    assert np.allclose(old.t, new.t, atol=1e-10)
    # fully symmetric rank 3: 10 components, fully antisymmetric: 1
    assert B.shape[1] == (10 if sign == 1 else 1)


def test_padded_trans_func():
    # a trans_func written for the N x N form (no columns_func) goes through the padding
    opt, syms, Xs = _setup('res j E -f IrMn3/findsym.in')
    s_opt = def_symmetr_opt(opt)
    s_leg = def_symmetr_opt(opt)
    s_leg.legacy = True
    X = Xs[1]
    f = lambda X, sym, params: X.transform(sym)
    old = sz.symmetr(syms, _copy(X), f, None, s_leg)
    new = sz.symmetr(syms, _copy(X), f, None, s_opt)
    assert np.allclose(old.t, new.t, atol=1e-10)
