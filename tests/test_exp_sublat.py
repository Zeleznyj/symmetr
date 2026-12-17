"""Tests for the sublattice-resolved expansions (--exp k --exp-sublat).

The test numbering (T1-T10) follows the spec of the feature.
"""
import itertools

import numpy as np
import pytest
import sympy

from symmetr import parse, sym_res
from symmetr import symT
from symmetr.input import InputError
from symmetr.tensors import Tensor
from symmetr.expansion import op_substitution, moment_symbols, site_multisets, apply_perm
from symmetr.sites import sort_perm

from exp_sublat_helpers import (expansion, same_span, span_rank, param_polys, free_params, vec_symbols,
                                cart_syms_nonmag, moments_cart)

CRMNSB = 'CrMnSb/findsym.in'
IRMN3 = 'IrMn3/findsym.in'
MNTE = 'MnTe/findsym.in'
MNTE_FM = 'MnTe/findsym_FM.in'


def chi(inp, k):
    r = expansion(inp, k)
    return r, r.to_sympy()


def ml_substitution():
    return op_substitution({'M': {1: 1, 2: 1}, 'L': {1: 1, 2: -1}})


def ML_vars():
    return vec_symbols('M') + vec_symbols('L')


# ---------------------------------------------------------------------------
# T1. Reduction to the collinear --exp (two sublattices)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('inp,sign', [(MNTE, -1), (MNTE_FM, 1)])
@pytest.mark.parametrize('k', [1, 2, 3])
def test_T1_collinear(inp, sign, k):
    r, c = chi(inp, k)
    assert r.sites == [1, 2]
    n = sympy.symbols('m0 m1 m2')  # the symbols used by the collinear --exp output
    msym = moment_symbols(r.sites)
    sub = {}
    for a in range(3):
        sub[msym[(1, a)]] = n[a]
        sub[msym[(2, a)]] = sign * n[a]
    Xc = sym_res(parse('res j E -f {} --exp {}'.format(inp, k)))
    for i in range(3):
        for j in range(3):
            e_sub = sympy.expand(c[i, j].subs(sub))
            e_col = sympy.expand(Xc[i, j])
            assert same_span(param_polys(e_sub, free_params(e_sub)),
                             param_polys(e_col, free_params(e_col)), n), (i, j)


# ---------------------------------------------------------------------------
# T2. CrMnSb invariant counts of the polar Hall component
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('k,expected', [(1, 1), (2, 0), (3, 7), (4, 0), (5, 26)])
def test_T2_CrMnSb_counts(k, expected):
    r, c = chi(CRMNSB, k)
    hz = (c[0, 1] - c[1, 0]) / 2
    variables = list(moment_symbols(r.sites).values())
    assert span_rank(param_polys(hz, free_params(hz)), variables) == expected


# ---------------------------------------------------------------------------
# T3. CrMnSb explicit forms
# ---------------------------------------------------------------------------

def _ml(c):
    return c.subs(ml_substitution())


def test_T3_k3_hz():
    Mx, My, Mz = vec_symbols('M')
    Lx, Ly, Lz = vec_symbols('L')
    expected = [Mz * (Mx**2 + My**2), Mz * (Lx**2 + Ly**2), Mz**3, Mz * Lz**2, Lx * (Lx**2 - 3 * Ly**2),
                Lx * (Mx**2 - My**2) - 2 * Ly * Mx * My, Lz * (Lx * Mx + Ly * My)]
    _, c = chi(CRMNSB, 3)
    c = _ml(c)
    hz = sympy.expand((c[0, 1] - c[1, 0]) / 2)
    assert same_span(param_polys(hz, free_params(hz)), expected, ML_vars())


def test_T3_k1_hz():
    _, c = chi(CRMNSB, 1)
    c = _ml(c)
    hz = sympy.expand((c[0, 1] - c[1, 0]) / 2)
    assert same_span(param_polys(hz, free_params(hz)), [vec_symbols('M')[2]], ML_vars())


def test_T3_k2_symmetric():
    Mx, My, Mz = vec_symbols('M')
    Lx, Ly, Lz = vec_symbols('L')
    _, c = chi(CRMNSB, 2)
    c = _ml(c)
    sym_xy = sympy.expand((c[0, 1] + c[1, 0]) / 2)
    assert same_span(param_polys(sym_xy, free_params(sym_xy)),
                     [Mx * My, Lx * Ly, Ly * Mz, My * Lz], ML_vars())
    diag = sympy.expand(c[0, 0] - c[1, 1])
    assert same_span(param_polys(diag, free_params(diag)),
                     [Mx**2 - My**2, Lx**2 - Ly**2, Lx * Mz, Mx * Lz], ML_vars())


@pytest.mark.parametrize('k', [1, 2, 3])
def test_T3_onsager_parity_spans(k):
    _, c = chi(CRMNSB, k)
    for i, j in itertools.combinations(range(3), 2):
        asym = sympy.expand(c[i, j] - c[j, i])
        sym = sympy.expand(c[i, j] + c[j, i])
        if k % 2 == 0:
            assert asym == 0
        else:
            assert sym == 0
    if k % 2 == 1:
        for i in range(3):
            assert sympy.expand(c[i, i]) == 0


# ---------------------------------------------------------------------------
# T4. Onsager parity of every block
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('inp', [CRMNSB, IRMN3])
@pytest.mark.parametrize('k', [1, 2, 3, 4])
def test_T4_onsager_blocks(inp, k):
    r = expansion(inp, k)
    sign = (-1) ** k
    for S, X in r.blocks.items():
        for ind in X:
            ind_t = (ind[1], ind[0]) + tuple(ind[2:])
            assert sympy.simplify(X[ind_t] - sign * X[ind]) == 0, (S, ind)


# ---------------------------------------------------------------------------
# T5. Equivariance (randomized)
# ---------------------------------------------------------------------------

def _evaluate(r, params, moments):
    """chi as a numeric 3x3 array for given parameter values and moments {site: vector}."""
    msym = moment_symbols(r.sites)
    sub = dict(params)
    for s in r.sites:
        for a in range(3):
            sub[msym[(s, a)]] = moments[s][a]
    c = r.to_sympy()
    return np.array(c.subs(sub), dtype=float)


@pytest.mark.parametrize('inp,k', [(CRMNSB, 3), (IRMN3, 2)])
def test_T5_equivariance(inp, k):
    rng = np.random.default_rng(1)
    r = expansion(inp, k)
    syms, _ = cart_syms_nonmag(inp)
    params = {x: rng.normal() for x in r.free_symbols}
    assert len(params) > 0
    D = Tensor(0, 3, 2, ind_types=(1, -1))
    D.def_trans(ind_trans=['j', 'E'], T_comp=1)
    for trial in range(2):
        m = {s: rng.normal(size=3) for s in r.sites}
        chi_m = _evaluate(r, params, m)
        for g in syms:
            Rs = np.array(sympy.N(g.Rs), dtype=float)
            m_t = {g.permutations[s]: Rs @ m[s] for s in r.sites}
            lhs = _evaluate(r, params, m_t)
            X = D.copy0()
            for ind in X:
                X[ind] = chi_m[ind]
            Xg = X.transform(g)
            rhs = np.array([[float(Xg[(i, j)]) for j in range(3)] for i in range(3)])
            assert np.max(np.abs(lhs - rhs)) < 1e-10


# ---------------------------------------------------------------------------
# T6. Completeness against brute force
# ---------------------------------------------------------------------------

def _row(ind):
    return sum(ii * 3**l for l, ii in enumerate(ind))


def _apply(t, mats):
    rank = len(mats)
    a = t.reshape((3,) * rank)
    for l, M in enumerate(mats):
        ax = rank - 1 - l
        a = np.moveaxis(np.tensordot(M, a, axes=([1], [ax])), 0, ax)
    return a.reshape(-1)


def _permute(t, perm):
    """Y[ind_p] = X[ind], ind_p[perm[i]] = ind[i]."""
    rank = len(perm)
    a = t.reshape((3,) * rank)
    axes = [0] * rank
    for i in range(rank):
        axes[rank - 1 - perm[i]] = rank - 1 - i
    return np.transpose(a, axes).reshape(-1)


def test_T6_brute_force():
    k = 3
    n_op = 2
    rank = n_op + k
    N = 3**rank
    r = expansion(CRMNSB, k)
    syms, T = cart_syms_nonmag(CRMNSB)
    multisets = site_multisets(r.sites, k)
    pos = {S: i for i, S in enumerate(multisets)}
    n_unk = len(multisets) * N
    T_comp = (-1) ** (k + 1)  # j E: pure T acts trivially on the block

    rows = []

    def unit(S, t):
        v = np.zeros(n_unk)
        v[pos[S] * N:(pos[S] + 1) * N] = t
        return v

    # every block as a linear function of the unknowns: identity on its own slice
    eye = np.eye(N)
    for g in syms:
        R = np.array(sympy.N(g.R), dtype=float)
        Rs = np.array(sympy.N(g.Rs), dtype=float)
        # j contravariant, E covariant (R orthogonal in the Cartesian frame), spin covariant
        mats = [R, np.linalg.inv(R).T] + [np.linalg.inv(Rs).T] * k
        for S in multisets:
            S_img = apply_perm(S, g)
            S_t = tuple(sorted(S_img))
            perm = list(range(n_op)) + [n_op + p for p in sort_perm(S_img)]
            # canon(g . X^S) - X^{S_t} = 0
            M = np.zeros((N, n_unk))
            for c in range(N):
                M[:, pos[S] * N + c] += _permute(_apply(eye[:, c], mats), perm)
            M[:, pos[S_t] * N:(pos[S_t] + 1) * N] -= eye
            rows.append(M)
    for S in multisets:
        # slot symmetry
        for a, b in itertools.combinations(range(k), 2):
            if S[a] == S[b]:
                perm = list(range(rank))
                perm[n_op + a], perm[n_op + b] = n_op + b, n_op + a
                M = np.zeros((N, n_unk))
                for c in range(N):
                    M[:, pos[S] * N + c] = _permute(eye[:, c], perm)
                M[:, pos[S] * N:(pos[S] + 1) * N] -= eye
                rows.append(M)
        # Onsager: X_{ji..} = -T_comp X_{ij..}
        perm = list(range(rank))
        perm[0], perm[1] = 1, 0
        M = np.zeros((N, n_unk))
        for c in range(N):
            M[:, pos[S] * N + c] = -T_comp * _permute(eye[:, c], perm)
        M[:, pos[S] * N:(pos[S] + 1) * N] -= eye
        rows.append(M)
    A = np.vstack(rows)
    _, s, Vh = np.linalg.svd(A, full_matrices=False)
    s_full = np.zeros(Vh.shape[0])
    s_full[:len(s)] = s
    brute = Vh[s_full < 1e-8]

    # the orbit algorithm's solution space: derivative of all blocks w.r.t. each parameter
    algo = []
    for x in sorted(r.free_symbols, key=lambda s: s.name):
        v = np.zeros(n_unk)
        for S, X in r.blocks.items():
            for ind in X:
                v[pos[S] * N + _row(ind)] = float(sympy.diff(X[ind], x))
        algo.append(v)
    algo = np.array(algo)

    ra = np.linalg.matrix_rank(algo, tol=1e-8)
    rb = brute.shape[0]
    rab = np.linalg.matrix_rank(np.vstack([algo, brute]), tol=1e-8)
    assert ra == len(r.free_symbols)
    assert ra == rb == rab


# ---------------------------------------------------------------------------
# T7. Neumann consistency
# ---------------------------------------------------------------------------

def _check_config_invariant(inp, mags):
    """Sanity check of the moment conversion: the magnetic group maps the configuration onto itself."""
    opt = parse('res j E -f {}'.format(inp))
    T = symT.get_T(opt)
    syms = symT.get_syms(opt)
    for g in syms:
        g.convert(T, in_place=True)
        Rs = np.array(sympy.N(g.Rs), dtype=float)
        for s, m in enumerate(mags):
            assert np.allclose(Rs @ m, mags[g.permutations[s + 1] - 1], atol=1e-8)


@pytest.mark.parametrize('inp', ['CrMnSb/findsym_canted.in', IRMN3])
def test_T7_neumann(inp):
    rng = np.random.default_rng(2)
    mags = moments_cart(inp)
    _check_config_invariant(inp, mags)
    Xs = sym_res(parse('res j E -f {}'.format(inp)))
    neumann = []
    for X in Xs:
        params = free_params([X[ind] for ind in X])
        for x in params:
            neumann.append([float(sympy.diff(X[(i, j)], x)) for i in range(3) for j in range(3)])
    neumann = np.array(neumann)
    rank_n = np.linalg.matrix_rank(neumann, tol=1e-8)
    total = np.zeros(9)
    for k in [1, 2, 3]:
        r = expansion(inp, k)
        m = {s: mags[s - 1] for s in r.sites}
        params = {x: rng.normal() for x in r.free_symbols}
        val = _evaluate(r, params, m).reshape(-1)
        total += val
        # each order on its own is already contained
        assert np.linalg.matrix_rank(np.vstack([neumann, val]), tol=1e-8) == rank_n, k
    assert np.linalg.matrix_rank(np.vstack([neumann, total]), tol=1e-8) == rank_n


# ---------------------------------------------------------------------------
# T9. Supercell (P4)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('k', [1, 3])
def test_T9_supercell(k):
    r_super, c_super = chi('CrMnSb/findsym_112.in', k)
    r_prim, c_prim = chi(CRMNSB, k)
    assert r_super.sites == [1, 2, 3, 4]
    msym = moment_symbols([1, 2, 3, 4])
    sub = {}
    for a in range(3):
        sub[msym[(3, a)]] = msym[(1, a)]
        sub[msym[(4, a)]] = msym[(2, a)]
    variables = [msym[(s, a)] for s in [1, 2] for a in range(3)]
    for i in range(3):
        for j in range(3):
            e_s = sympy.expand(c_super[i, j].subs(sub))
            e_p = sympy.expand(c_prim[i, j])
            assert same_span(param_polys(e_s, free_params(e_s)), param_polys(e_p, free_params(e_p)),
                             variables), (i, j)


# ---------------------------------------------------------------------------
# T10. Input validation
# ---------------------------------------------------------------------------

def test_T10_no_magnetic_atoms():
    with pytest.raises(InputError):
        sym_res(parse('res j E -f CrMnSb/findsym_nonmag.in --exp 3 --exp-sublat'))


def test_T10_partial_orbit():
    with pytest.raises(InputError):
        sym_res(parse('res j E -f CrMnSb/findsym_partial.in --exp 1 --exp-sublat'))


@pytest.mark.parametrize('args', ['--exp 3 --exp-sublat -p2 2', '--exp-sublat',
                                  '--exp 3 --noso', '--exp 3 --exp-sublat -e',
                                  '--exp 3 --exp-sublat --T-sym-inds 1,2'])
def test_T10_rejected_options(args):
    with pytest.raises(InputError):
        parse('res j E -f {} {}'.format(CRMNSB, args))


# ---------------------------------------------------------------------------
# misc: API, projection, order-parameter helper
# ---------------------------------------------------------------------------

def test_api():
    r = expansion(CRMNSB, 2)
    assert r.order == 2
    assert r.n_op == 2
    assert r.sites == [1, 2]
    assert sorted(r.blocks) == [(1, 1), (1, 2), (2, 2)]
    for S, X in r.blocks.items():
        assert X.dim2 == 4
    assert all(x.name.startswith('x') for x in r.free_symbols)


def test_op_substitution():
    sub = op_substitution({'M': {1: 1, 2: 1}, 'L': {1: 1, 2: -1}})
    Mx = sympy.Symbol('M_x')
    Lx = sympy.Symbol('L_x')
    assert sympy.simplify(sub[sympy.Symbol('m_1x')] - (Mx + Lx) / 2) == 0
    assert sympy.simplify(sub[sympy.Symbol('m_2x')] - (Mx - Lx) / 2) == 0
    with pytest.raises(ValueError):
        op_substitution({'M': {1: 1, 2: 1}, 'L': {1: 2, 2: 2}})


def test_projection():
    # with a projection on atom 1, the operations exchanging the two Cr atoms are removed,
    # so the result is at least as general as without
    r_p = sym_res(parse('res j E -f {} --exp 1 --exp-sublat -p 1'.format(CRMNSB)))
    r = expansion(CRMNSB, 1)
    assert len(r_p.free_symbols) >= len(r.free_symbols)
    assert sorted(r_p.blocks) == [(1,), (2,)]


@pytest.mark.parametrize('inp,p,p2,k,extra', [(CRMNSB, 1, 2, 2, ''), (CRMNSB, 1, 2, 3, ''),
                                               (IRMN3, 2, 3, 2, ''), (IRMN3, 2, 4, 1, '--legacy-solver'),
                                               (IRMN3, 2, 3, 2, '--transform-result'), (CRMNSB, 1, 2, 2, '--noso'),
                                               (MNTE, 1, 2, 2, '--transform-result --dont-round')])
def test_projection2(inp, p, p2, k, extra):
    # -p2: chi_p2(g m) = g . chi_p(m) for every g mapping atom p to atom p2, with the same
    # free parameters in both results; and the same family of tensors as a direct -p p2
    rng = np.random.default_rng(2)
    base = 'res j E -f {} --exp {} --exp-sublat {}'.format(inp, k, extra)
    r1, r2 = sym_res(parse(base + ' -p {} -p2 {}'.format(p, p2)))
    assert sorted(r2.blocks) == sorted(r1.blocks)
    assert r2.free_symbols == r1.free_symbols
    params = {x: rng.normal() for x in r1.free_symbols}
    assert len(params) > 0
    syms, _ = cart_syms_nonmag(inp)
    gs = [g for g in syms if g.permutations[p] == p2]
    assert len(gs) > 0
    D = Tensor(0, 3, 2, ind_types=(1, -1))
    D.def_trans(ind_trans=['j', 'E'], T_comp=1)
    m = {s: rng.normal(size=3) for s in r1.sites}
    chi_m = _evaluate(r1, params, m)
    X = D.copy0()
    for ind in X:
        X[ind] = chi_m[ind]
    for g in gs:
        # without spin-orbit coupling the spatial operations do not act on the moments
        Rs = np.eye(3) if '--noso' in extra else np.array(sympy.N(g.Rs), dtype=float)
        m_t = {g.permutations[s]: Rs @ m[s] for s in r1.sites}
        lhs = _evaluate(r2, params, m_t)
        Xg = X.transform(g)
        rhs = np.array([[float(Xg[(i, j)]) for j in range(3)] for i in range(3)])
        assert np.max(np.abs(lhs - rhs)) < 1e-10
    if '--transform-result' in extra:
        return
    r_d = sym_res(parse(base + ' -p {}'.format(p2)))
    c2, cd = r2.to_sympy(), r_d.to_sympy()
    n = [moment_symbols(r1.sites)[(s, a)] for s in r1.sites for a in range(3)]
    for i in range(3):
        for j in range(3):
            e2, ed = sympy.expand(c2[i, j]), sympy.expand(cd[i, j])
            assert same_span(param_polys(e2, free_params(e2)), param_polys(ed, free_params(ed)), n), (i, j)


@pytest.mark.parametrize('k', [2, 3])
def test_T_partners_give_no_new_constraints(k):
    # P8: with the T_comp convention, including the time-reversed operations changes nothing
    r = expansion(CRMNSB, k)
    r_T = expansion(CRMNSB, k, '--debug exp_sublat_T')
    assert sorted(r.blocks) == sorted(r_T.blocks)
    for S in r.blocks:
        assert r.blocks[S] == r_T.blocks[S]
