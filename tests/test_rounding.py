"""Numerical mode: coefficients are recognised as exact numbers (and, if not recognised, rounded)
only at the end; a warning is printed when the recognition is not reliable.

rounding/hex_imprecise.in is a hexagonal structure with the angle given as 119.995 degrees and
findsym tolerance 0.01: findsym finds the hexagonal symmetry, but the symmetry operations in the
Cartesian basis are off by ~1e-4.
"""
import numpy as np
import sympy

from symmetr import parse, sym_res
from symmetr import symmetrize as sz
from symmetr.tensors import get_float_vals, recognize_float, recognition_near_misses

IMPRECISE = 'rounding/hex_imprecise.in'


def test_recognize_float():
    vals = get_float_vals()
    assert recognize_float(0.5 + 1e-12, 1e-3, vals) == sympy.Rational(1, 2)
    assert recognize_float(np.sqrt(3) / 2 - 2e-4, 1e-3, vals) == sympy.sqrt(3) / 2
    assert recognize_float(-2.0000001, 1e-3, vals) == -2
    # not recognised: rounded to round_prec digits, or kept
    assert recognize_float(0.123456, 1e-3, vals, round_prec=3) == 0.123
    assert recognize_float(0.123456, 1e-3, vals) == 0.123456


def test_near_misses():
    s3 = np.sqrt(3) / 2
    # floating point noise is not reported
    assert recognition_near_misses([0.5 + 1e-12, s3, 1e-13], 1e-3, 1e-8)[0] == 0
    # recognised although off by 1e-5 (from sqrt(3)/2) and 5e-5 (from 0)
    n, c, d = recognition_near_misses([0.5, s3 + 1e-5, 5e-5, 0.1234], 1e-3, 1e-8)
    assert n == 2 and abs(c - 5e-5) < 1e-12 and abs(d - 5e-5) < 1e-12
    # 0.1234 is not recognised at all, which is not a near miss
    assert recognition_near_misses([0.1234], 1e-3, 1e-8)[0] == 0
    # switched off
    assert recognition_near_misses([s3 + 1e-5], 1e-3, None)[0] == 0


def test_basis_to_rref_not_rounded():
    # the solution space spanned by (1, sqrt(3)/2): the coefficient must keep full precision
    v = np.array([1., np.sqrt(3) / 2])
    C, pivs = sz.basis_to_rref((v / np.linalg.norm(v))[:, None], 1e-3)
    assert pivs == [0]
    assert abs(C[1, 0] - np.sqrt(3) / 2) < 1e-14


def test_precise_input_no_warning(capsys):
    # accurate input: all coefficients are within ~1e-12 of the recognised values
    sym_res(parse('res j E -f CrMnSb/findsym.in --exp 3 --exp-sublat --num-warn-prec 1e-10'))
    sym_res(parse('res s E -f IrMn3/findsym.in --num-warn-prec 1e-10'))
    assert 'WARNING' not in capsys.readouterr().out


def test_imprecise_input_warning(capsys):
    X = sym_res(parse('res j E -f {}'.format(IMPRECISE)))
    out = capsys.readouterr().out
    assert 'WARNING' in out and '--num-warn-prec' in out
    # still recognised: 2/sqrt(3) is off by 3.5e-4 < --num-prec
    assert sympy.simplify(X[0][1, 1] - X[0][0, 0] - 2 * sympy.sqrt(3) / 3 * X[0][1, 0]) == 0
    sym_res(parse('res j E -f {} --num-warn-prec -1'.format(IMPRECISE)))
    assert 'WARNING' not in capsys.readouterr().out


def test_unrecognised_rounded_at_the_end():
    # with --num-prec 3e-4 the coefficient 1.15505 (2/sqrt(3) + 3.5e-4) is not recognised
    def coeff(extra):
        X = sym_res(parse('res j E -f {} --num-prec 3e-4 {}'.format(IMPRECISE, extra)))
        return float(sympy.Poly(X[0][1, 1], *sorted(X[0][1, 1].free_symbols, key=str)).coeffs()[1])
    exact = coeff('--dont-round')
    assert abs(exact - 2 / np.sqrt(3)) > 3e-4 and abs(exact - 1.15505) < 1e-5
    assert round(exact, 3) != exact
    assert coeff('') == round(exact, 3)          # default: int(log10(1/num_prec)) = 3 digits
    assert coeff('--round-prec 2') == round(exact, 2)
