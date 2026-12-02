"""Tests for sublattice-resolved expansions without spin-orbit coupling
(--exp k --exp-sublat --noso).

Without SOC the nonmagnetic group is G_spatial x SO(3)_spin (x T): spatial operations
act trivially on spin, and the result must be invariant under global spin rotations.
"""
import numpy as np
import pytest
import sympy

from symmetr import parse, sym_res
from symmetr.input import InputError
from symmetr.tensors import Tensor
from symmetr.expansion import moment_symbols, noso_group, spin_rotation_generators

from exp_sublat_helpers import expansion, same_span, span_rank, param_polys, cart_syms_nonmag

CRMNSB = 'CrMnSb/findsym.in'
IRMN3 = 'IrMn3/findsym.in'
P1_2 = 'noso_sublat/P1_2sites.in'
P1_3 = 'noso_sublat/P1_3sites.in'
FCC = 'noso_sublat/fcc_{}.in'


def noso(inp, k, resp='j E'):
    if resp == 'j E':
        return expansion(inp, k, '--noso')
    return sym_res(parse('res {} -f {} --exp {} --exp-sublat --noso'.format(resp, inp, k)))


def msyms(r):
    ms = moment_symbols(r.sites)
    return {s: sympy.Matrix([ms[(s, a)] for a in range(3)]) for s in r.sites}


def hall(X):
    return [sympy.expand((X[1, 2] - X[2, 1]) / 2), sympy.expand((X[2, 0] - X[0, 2]) / 2),
            sympy.expand((X[0, 1] - X[1, 0]) / 2)]


def all_m(r):
    ms = moment_symbols(r.sites)
    return [ms[(s, a)] for s in r.sites for a in range(3)]


# ---------------------------------------------------------------------------
# N0. the spin rotations generate a dense subgroup (angle/pi irrational)
# ---------------------------------------------------------------------------

def test_N0_spin_rotations():
    for U in spin_rotation_generators():
        assert U.T * U == sympy.eye(3) and U.det() == 1
        # no finite order up to 100 (Niven: arccos(3/5)/pi is irrational)
        P = sympy.eye(3)
        for n in range(1, 101):
            P = P * U
            assert P != sympy.eye(3)


# ---------------------------------------------------------------------------
# N1. CrMnSb: no Hall effect at any order, isotropic symmetric part
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('k', [1, 2, 3, 4])
def test_N1_CrMnSb(k):
    r = noso(CRMNSB, k)
    X = r.to_sympy()
    assert sympy.expand(X - X.T) == sympy.zeros(3)          # sigma^A = 0
    for i in range(3):
        for j in range(3):
            if i != j:
                assert sympy.expand(X[i, j]) == 0
    assert sympy.expand(X[0, 0] - X[1, 1]) == 0
    m = msyms(r)
    v = all_m(r)
    a2 = [m[1].dot(m[1]), m[2].dot(m[2]), m[1].dot(m[2])]
    if k % 2:
        assert X == sympy.zeros(3)
    if k == 2:
        expected = [a2[0] + a2[1], a2[2]]
        for comp in (X[0, 0], X[2, 2]):
            assert same_span(param_polys(comp, r.free_symbols), expected, v)
    if k == 4:
        expected = [a2[0]**2 + a2[1]**2, a2[0] * a2[1], a2[2]**2, a2[2] * (a2[0] + a2[1])]
        for comp in (X[0, 0], X[2, 2]):
            assert same_span(param_polys(comp, r.free_symbols), expected, v)
        # rank 6: a finite rotation subgroup such as C6 would leave more invariants
        assert span_rank(param_polys(X[0, 0], r.free_symbols), v) == 4


# ---------------------------------------------------------------------------
# N2. scalar spin chirality: P1 cells
# ---------------------------------------------------------------------------

def test_N2_P1_three_sites():
    for k in (1, 2):
        X = noso(P1_3, k).to_sympy()
        assert all(h == 0 for h in hall(X))
    r = noso(P1_3, 3)
    X = r.to_sympy()
    m = msyms(r)
    chi = sympy.expand(m[1].dot(m[2].cross(m[3])))
    h = hall(X)
    params = set()
    for hi in h:
        polys = param_polys(hi, r.free_symbols)
        assert len(polys) == 1 and same_span(polys, [chi], all_m(r))
        params |= {x for x in r.free_symbols if hi.has(x)}
    assert len(params) == 3


def test_N2_P1_two_sites():
    for k in (1, 2, 3):
        X = noso(P1_2, k).to_sympy()
        assert all(h == 0 for h in hall(X))


# ---------------------------------------------------------------------------
# N3. containment: the SOC group is a subgroup of the no-SOC group
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('inp,k', [(CRMNSB, 2), (CRMNSB, 3), (CRMNSB, 4), (IRMN3, 2)])
def test_N3_noso_in_soc(inp, k):
    rn = noso(inp, k)
    rs = expansion(inp, k)
    Xn, Xs = rn.to_sympy(), rs.to_sympy()
    v = all_m(rn)
    for i in range(3):
        for j in range(3):
            pn = param_polys(Xn[i, j], rn.free_symbols)
            ps = param_polys(Xs[i, j], rs.free_symbols)
            if not pn:
                continue
            assert span_rank(pn + ps, v) == span_rank(ps, v)


# ---------------------------------------------------------------------------
# N4. equivariance: random global spin rotations and the spatial operations
# ---------------------------------------------------------------------------

def _random_rotation(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def _evaluate(r, params, moments):
    msym = moment_symbols(r.sites)
    sub = dict(params)
    for s in r.sites:
        for a in range(3):
            sub[msym[(s, a)]] = moments[s][a]
    return np.array(sympy.Array(r.to_sympy()).subs(sub).tolist(), dtype=float)


@pytest.mark.parametrize('inp,k,resp', [(CRMNSB, 4, 'j E'), (P1_3, 3, 'j E'), (CRMNSB, 1, 's.v E'),
                                        (IRMN3, 2, 's.v E')])
def test_N4_equivariance(inp, k, resp):
    rng = np.random.default_rng(2)
    r = noso(inp, k, resp)
    params = {x: rng.normal() for x in r.free_symbols}
    assert len(params) > 0
    spin_first = resp.startswith('s')
    for trial in range(2):
        m = {s: rng.normal(size=3) for s in r.sites}
        chi = _evaluate(r, params, m)
        # global spin rotation: real-space indices unchanged, spin index rotated
        U = _random_rotation(rng)
        chi_U = _evaluate(r, params, {s: U @ m[s] for s in r.sites})
        expected = np.tensordot(U, chi, axes=([1], [0])) if spin_first else chi
        assert np.max(np.abs(chi_U - expected)) < 1e-9
    # spatial operations act on positions and real-space indices only
    syms, _ = cart_syms_nonmag(inp)
    types = resp.replace('.', ' ').split()
    lengths = (len(resp.split()[0].split('.')), 1)
    D = Tensor(0, 3, len(types), ind_types=(1,) * lengths[0] + (-1,) * lengths[1])
    D.def_trans(ind_trans=types, T_comp=1)
    for g in noso_group(syms)[:len(syms)]:
        m = {s: rng.normal(size=3) for s in r.sites}
        chi = _evaluate(r, params, m)
        lhs = _evaluate(r, params, {g.permutations[s]: m[s] for s in r.sites})
        X = D.copy0()
        for ind in X:
            X[ind] = chi[ind]
        Xg = X.transform(g)
        rhs = np.zeros_like(chi)
        for ind in Xg:
            rhs[ind] = float(Xg[ind])
        assert np.max(np.abs(lhs - rhs)) < 1e-9


def test_N4_spin_current_CrMnSb_no_L_linear():
    """CrSb-type NiAs order is g-wave: no T-odd spin conductivity linear in L without SOC."""
    r = noso(CRMNSB, 1, 's.v E')
    X = r.to_sympy()
    m = moment_symbols(r.sites)
    pure_L = {m[(2, a)]: -m[(1, a)] for a in range(3)}
    pure_M = {m[(2, a)]: m[(1, a)] for a in range(3)}
    assert sympy.Array(X).subs(pure_L) == sympy.MutableDenseNDimArray.zeros(3, 3, 3)
    assert sympy.Array(X).subs(pure_M) != sympy.MutableDenseNDimArray.zeros(3, 3, 3)


# ---------------------------------------------------------------------------
# N5. Shindou & Nagaosa, PRL 87, 116801 (2001): fcc 3Q, chirality-driven AHE only
#     for distortions along [111] or [110], not for cubic or [100]-type
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('name', ['cubic', 'tetra001'])
def test_N5_fcc_no_hall(name):
    X = noso(FCC.format(name), 3).to_sympy()
    assert all(h == 0 for h in hall(X))


@pytest.mark.slow
def test_N5_fcc_110():
    r = noso(FCC.format('ortho110'), 3)
    X = r.to_sympy()
    h = hall(X)
    assert h[0] == 0 and h[1] == 0 and h[2] != 0
    m = msyms(r)
    # oriented total scalar chirality of the tetrahedron
    trip = lambda a, b, c: m[a].dot(m[b].cross(m[c]))
    chi_tot = sympy.expand(trip(1, 2, 3) - trip(1, 2, 4) + trip(1, 3, 4) - trip(2, 3, 4))
    polys = param_polys(h[2], r.free_symbols)
    assert len(polys) == 1 and same_span(polys, [chi_tot], all_m(r))


# ---------------------------------------------------------------------------
# N6. Chen, Niu & MacDonald, PRL 112, 017205 (2014): no AHE in Mn3Ir without SOC
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('k', [1, 2, 3])
def test_N6_Mn3Ir(k):
    X = noso(IRMN3, k).to_sympy()
    assert sympy.expand(X - X.T) == sympy.zeros(3)


# ---------------------------------------------------------------------------
# N7. basis handling of the spin rotations
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('k', [2, 4])
def test_N7_transform_result(k):
    r1 = noso(CRMNSB, k)
    r2 = expansion(CRMNSB, k, '--noso --transform-result --num-prec 1e-12')
    X1, X2 = r1.to_sympy(), r2.to_sympy()
    v = all_m(r1)
    for i in range(3):
        for j in range(3):
            assert same_span(param_polys(X1[i, j], r1.free_symbols), param_polys(X2[i, j], r2.free_symbols), v)


# ---------------------------------------------------------------------------
# N8. validation
# ---------------------------------------------------------------------------

def test_N8_collinear_exp_noso_rejected():
    with pytest.raises(InputError):
        parse('res j E -f {} --exp 3 --noso'.format(CRMNSB))


def test_N8_sublat_noso_accepted():
    parse('res j E -f {} --exp 3 --exp-sublat --noso'.format(CRMNSB))
