import json
import numpy as np
from symmetr import parse, sym_res
from symmetr.tensors import Tensor

def test_Mn2As_p():
    opt = parse('res s E -f Mn2As/Mn2As_FM.in -p 1 -p2 3')
    X = sym_res(opt)

    assert X[0][0] == X[1][0]
    assert X[0][1] == X[1][1]

    opt = parse('res s E -f Mn2As/Mn2As_FM.in -p 1 -p2 4')
    X = sym_res(opt)

    assert X[0][0] == -X[1][0]
    assert X[0][1] == -X[1][1]

def test_Mn2As_exp():
    opt = parse('res s E -f Mn2As/Mn2As_FM.in -p 8 -p2 5 --exp 0')
    X = sym_res(opt)

    assert X[0] == -X[1]

    opt = parse('res s E -f Mn2As/Mn2As_FM.in -p 8 -p2 5 --exp 1')
    X = sym_res(opt)

    assert X[0] == -X[1]
