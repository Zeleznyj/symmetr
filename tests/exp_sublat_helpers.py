"""Helpers for tests/test_exp_sublat.py."""
import itertools

import numpy as np
import sympy

from symmetr import parse, sym_res
from symmetr import symT
from symmetr.expansion import moment_symbols

_CACHE = {}


def expansion(inp, k, extra=''):
    """Cached sublattice expansion for 'res j E' (or another response given in extra)."""
    key = (inp, k, extra)
    if key not in _CACHE:
        _CACHE[key] = sym_res(parse('res j E -f {} --exp {} --exp-sublat {}'.format(inp, k, extra)))
    return _CACHE[key]


def monomials(variables, k):
    return [sympy.Mul(*c) for c in itertools.combinations_with_replacement(variables, k)]


def coeff_matrix(polys, variables):
    """Rows: polynomials, columns: coefficients of all monomials in variables (any degree)."""
    polys = [sympy.Poly(sympy.expand(p), *variables) for p in polys]
    monos = sorted(set(m for p in polys for m in p.monoms()))
    A = np.zeros((len(polys), max(len(monos), 1)))
    for i, p in enumerate(polys):
        d = dict(zip(p.monoms(), p.coeffs()))
        for j, m in enumerate(monos):
            A[i, j] = float(d.get(m, 0))
    return A, monos


def _rank(A, tol=1e-8):
    if A.size == 0:
        return 0
    return int(np.linalg.matrix_rank(A, tol=tol))


def span_rank(polys, variables):
    polys = [p for p in polys if sympy.expand(p) != 0]
    if not polys:
        return 0
    A, _ = coeff_matrix(polys, variables)
    return _rank(A)


def same_span(polys_a, polys_b, variables):
    pa = [p for p in polys_a if sympy.expand(p) != 0]
    pb = [p for p in polys_b if sympy.expand(p) != 0]
    if not pa or not pb:
        return len(pa) == 0 and len(pb) == 0
    A, _ = coeff_matrix(pa + pb, variables)
    ra = _rank(A[:len(pa)])
    rb = _rank(A[len(pa):])
    rab = _rank(A)
    return ra == rb == rab


def param_polys(expr, params):
    """The span of a component: its derivatives with respect to the free parameters."""
    expr = sympy.expand(expr)
    return [sympy.diff(expr, x) for x in params if expr.has(x)]


def component_span(expr, params):
    return param_polys(expr, params)


def free_params(expr_or_list):
    out = set()
    if not isinstance(expr_or_list, (list, tuple)):
        expr_or_list = [expr_or_list]
    for e in expr_or_list:
        out |= {s for s in sympy.sympify(e).free_symbols if s.name.startswith('x')}
    return sorted(out, key=lambda s: s.name)


def vec_symbols(name):
    return [sympy.Symbol('{}_{}'.format(name, c)) for c in 'xyz']


def cart_syms_nonmag(inp, unitary_only=True):
    """Nonmagnetic group operations in symmetr's default Cartesian frame."""
    opt = parse('res j E -f {} --exp 1'.format(inp))
    T = symT.get_T(opt, nonmag=True)
    syms = symT.get_syms_nonmag(opt)
    for s in syms:
        s.convert(T, in_place=True)
    if unitary_only:
        syms = [s for s in syms if not s.has_T]
    return syms, T


def moments_cart(inp):
    """Input moments converted to symmetr's Cartesian frame (list, input order)."""
    opt = parse('res j E -f {} --exp 1'.format(inp))
    T = symT.get_T(opt, nonmag=True)
    Tnm = symT.get_Tm(inp, nonmag=True)
    mags = symT.get_mags(inp)
    return [np.array(sympy.N(T * Tnm * m.T), dtype=float).ravel() for m in mags]
