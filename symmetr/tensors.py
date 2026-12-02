# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
"""Defines a symbolic tensor class.

All the tensors that are symmetrized use this class.
"""
from __future__ import print_function
from __future__ import absolute_import
from __future__ import division

from builtins import str
from builtins import range
from builtins import object
from past.utils import old_div
from  six import string_types
import time
import re
import json
import random

import sympy
from sympy.core.numbers import Zero
import numpy as np
from numpy.linalg import norm
import copy
from .symmetry import create_T
import prettytable
from prettytable import PrettyTable

__all__ = ['tensor2Y', 'GenericTensor', 'Tensor', 'NumTensor', 'matrix','makeinds', 'var_name_xyz', 'var_name',
           'apply_index_mats', 'permute_index_slots', 'with_columns', 'transform_matrices', 'transform_columns',
           'convert_columns', 'permute_inds_columns']

def get_float_vals():
    vals = [sympy.sqrt(2),sympy.sqrt(3),]
    s1 = sympy.core.Integer(1)
    for j in [2,3,4,5,6]:
        vals.append(s1/j)
        vals.append(sympy.sqrt(2)/j)
        vals.append(sympy.sqrt(3)/j)
        for k in [2,3,4,5,6]:
            if k != j:
                vals.append(s1*k/j)
                vals.append(sympy.sqrt(2)*k/j)
                vals.append(sympy.sqrt(3)*k/j)

    for val in vals[1:]:
        vals.append(-val)
    return vals,np.array(vals,dtype=float)

def approximate_float(f,prec,vals=None):
    if vals is None:
        vals = get_float_vals()
    valss = vals[0].copy()
    valsn = vals[1].copy()
    valss.append(round(f))
    valsn = np.append(valsn,round(f))
    pos = (np.abs(f-valsn) < prec).nonzero()
    if len(pos[0]) == 0:
        return f
    else:
        return valss[pos[0][0]]

def recognize_float(f, num_prec, vals=None, round_prec=None):
    """The exact value of a numerical coefficient, as used for the output in the numerical mode.

    f is replaced by an integer or one of the simple values of get_float_vals when it is closer
    to it than num_prec (approximate_float). A coefficient that is not recognised is rounded to
    round_prec decimal digits (None: kept as it is). This is the only place where coefficients
    are rounded in the numerical mode; all intermediate steps work with the unrounded values.
    """
    c = approximate_float(f, num_prec, vals=vals)
    if round_prec is not None and isinstance(c, float):
        c = round(c, round_prec)
    return c


def recognition_near_misses(values, num_prec, warn_prec, vals=None, chunk=100000):
    """Checks the numerical coefficients before they are recognised as exact numbers.

    A coefficient c is replaced by an exact value v (an integer, one of the simple values of
    get_float_vals, or 0) when |c - v| < num_prec. With accurate input the floating point
    error is tiny, |c - v| ~ 1e-12. A distance between warn_prec and num_prec means that the
    recognition is not reliable: either the numerical error is large (imprecise input), or
    the true coefficient is close to, but not equal to, v.

    Args:
        values: array of the unrounded coefficients.
        num_prec: recognition window (--num-prec).
        warn_prec: distances below this are considered numerical noise (--num-warn-prec).

    Returns:
        (n, c, d): the number of distinct near misses, the worst coefficient and its distance
        to the nearest simple value. n = 0 if there are none.
    """
    if num_prec is None or warn_prec is None or warn_prec >= num_prec:
        return 0, None, None
    v = np.unique(np.round(np.asarray(values, dtype=float).ravel(), 14))
    if v.size == 0:
        return 0, None, None
    if vals is None:
        vals = get_float_vals()
    table = np.append(np.asarray(vals[1], dtype=float), 0.0)
    n, worst_c, worst_d = 0, None, -1.
    for start in range(0, v.size, chunk):
        vc = v[start:start + chunk]
        d = np.minimum(np.min(np.abs(vc[:, None] - table[None, :]), axis=1), np.abs(vc - np.round(vc)))
        mask = (d > warn_prec) & (d < num_prec)
        if mask.any():
            n += int(mask.sum())
            i = int(np.argmax(np.where(mask, d, -1.)))
            if d[i] > worst_d:
                worst_c, worst_d = float(vc[i]), float(d[i])
    if n == 0:
        return 0, None, None
    return n, worst_c, worst_d


def print_near_miss_warning(n, c, d, num_prec, warn_prec, where=''):
    """Prints the warning for n near misses of the recognition (see recognition_near_misses)."""
    print('WARNING: {}{} numerical coefficient(s) differ from a simple exact value (or from 0) by more than '
          '--num-warn-prec={:.0e} but less than --num-prec={:.0e}, e.g. {:.10g} (off by {:.1e}). They are '
          'nevertheless replaced by that value. This usually means insufficient numerical precision '
          '(imprecise positions or lattice parameters in the input, or a too loose --num-prec), or a '
          'coefficient that is close to, but not equal to, a simple value. Check with a smaller --num-prec '
          'or with --symbolic.'.format(where, n, warn_prec, num_prec, c, d))


def warn_near_misses(values, num_prec, warn_prec, vals=None):
    """Prints a warning if recognition_near_misses finds any near misses. Returns their number."""
    n, c, d = recognition_near_misses(values, num_prec, warn_prec, vals=vals)
    if n:
        print_near_miss_warning(n, c, d, num_prec, warn_prec)
    return n


def get_unique_vals(Y,dif_prec=0.1,zero_prec=1e-3):
    uvals = []
    for x in np.nditer(Y):
        if abs(x) > zero_prec:
            if len(uvals) == 0:
                uvals = np.append(uvals,x)
            else:
                dif = min(abs(uvals-x))
                if dif > dif_prec:
                    uvals = np.append(uvals,x)
    return uvals

def get_unique_vals_symbolic(X, dif_prec=0.1, zero_prec=1e-3):
    xs = list(set(re.findall(r'x[0-9]+', sympy.srepr(X))))

    random.seed(1)
    randoms = [(random.random() + i) * (5 * (i + 1)) for i in range(len(xs))]

    sub = tuple([(x, randoms[i]) for i, x in enumerate(xs)])
    Xst = X.copy()
    Xst.subs(sub)
    Xstn = Xst.convert2numpy()

    uvals_s = get_unique_vals(Xstn, dif_prec, zero_prec)

    return uvals_s


def tensor2Y(X,Y_format='sympy',algo=3,reverse=False,td=False):
    """
    Converts the tensor into a numerical matrix form. Only possible for
    linear tensors!
    """
    t21 = time.perf_counter()
    if algo not in [0,1,2,3]:
        raise Exception('Unknown algo!')
    if algo in [0,1] and Y_format != 'sympy':
        raise Exception('Algo 0,1 only possible in the sympy mode.')
    if Y_format == 'sympy':
        Y = sympy.zeros(X.dim1 ** X.dim2)
    elif Y_format == 'numpy':
        Y = np.zeros((X.dim1 ** X.dim2,X.dim1 ** X.dim2))
    else:
        raise Exception('Unknown format!')
    t22 = time.perf_counter()
    if td: print('Time for creating zeros: ', t22 - t21)

    if reverse:
        rev_inds = list(reversed(X.inds))
    else:
        rev_inds = X.inds
    # we do a loop over all rows of the matrix Y - ie over all linear equations
    n = -1
    for ind1 in X:
        n += 1
        m = -1

        # if this is zero, then we do not have to do any substituting so this saves quite a lot of time

        # this seems unnecessary
        # if X[ind1]-X_trans[ind1] == 0:
        #    is_zero = True
        # else:
        #    is_zero = False
        # if is_zero:
        #    Y[n,:] = sympy.zeros(1,X.dim1**X.dim2)
        #    continue

        """
        algo == 0: we use simple subs everywhere.
        algo == 1: we use subs, but first find out which variables are actually present
                   and sub only those
        algo == 2: Doesn't work.
        algo == 3: We use lamdify to make the subs much faster. This is much faster than
                   algo = 1, but cannot be used in the symbolic mode.
        """
        if algo == 1:
            t11 = time.perf_counter()
            inds = re.findall(r'x[0-9]+', sympy.srepr(X[ind1]))
            t12 = time.perf_counter()
            if td: print('Time for findall: ', t12 - t11)
            for ind2 in reversed(inds):
                t13 = time.perf_counter()
                m_index = (int(i) for i in re.findall(r'[0-9]', ind2))
                m = rev_inds.index(tuple(m_index))
                Y_p = X[ind1]
                # now in the equation we substite 1 to the matrix component that correponds to the column and 0 to all others
                t14 = time.perf_counter()
                if td: print('Time for 1: ', t14 - t13)
                t15 = time.perf_counter()
                subs = []
                for ind3 in inds:
                    if ind2 == ind3:
                        subs.append((X[ind3], 1))
                    else:
                        subs.append((X[ind3], 0))
                Y_p = Y_p.subs(subs)
                # for ind3 in inds:
                #    if ind2 == ind3:
                #        Y_p = Y_p.subs(X[ind3],1)
                #    else:
                #        Y_p = Y_p.subs(X[ind3],0)

                Y[n, m] = Y_p
                # print(n,m,Y[n,m])
                t16 = time.perf_counter()
                if td: print('Time for subs: ', t16 - t15)

        elif algo == 3:
            t11 = time.perf_counter()
            Xd = X[ind1]
            inds = list(set(re.findall(r'x[0-9]+', sympy.srepr(Xd))))
            Xinds = [X[ind] for ind in inds]
            Xdfunc = sympy.lambdify(Xinds, Xd, 'numpy')
            t12 = time.perf_counter()
            if td: print('Time for findall: ', t12 - t11)
            for ind2 in inds:
                t13 = time.perf_counter()
                m_index = (int(i) for i in re.findall(r'[0-9]', ind2))
                m = rev_inds.index(tuple(m_index))
                # now in the equation we substite 1 to the matrix component that correponds to the column and 0 to all others
                t14 = time.perf_counter()
                if td: print('Time for 1: ', t14 - t13)
                t15 = time.perf_counter()
                subs = []
                for ind3 in inds:
                    if ind2 == ind3:
                        subs.append(1)
                    else:
                        subs.append(0)
                Y[n, m] = sympy.sympify(Xdfunc(*subs))
                # print(n,m,Y[n,m])
                t16 = time.perf_counter()
                if td: print('Time for subs: ', t16 - t15)
            t17 = time.perf_counter()
            if td: print('Time for all ind2: ', t17 - t12)
            if td: print('Time for ind1: ', t17 - t11)

        elif algo == 2:
            Xd = X[ind1]
            if Xd.func != sympy.core.add.Add:
                raise Exception('Cannot use this algo if expression not add')
            for aa in Xd.args:
                inds = re.findall(r'x[0-9]+', sympy.srepr(aa))
                if len(inds) > 1:
                    print(Xd)
                    print(aa, sympy.srepr(aa), inds)
                    raise Exception('Shouldnt be longer than 1')
                m = rev_inds.index(tuple([int(i) for i in inds[0][1:]]))
                Y[n, m] = aa.subs(X[inds[0]], 1)

        else:
            for ind2 in rev_inds:
                m += 1
                Y_p = X[ind1]
                # now in the equation we substite 1 to the matrix component that correponds to the column and 0 to all others
                for ind3 in X.inds:
                    if ind2 == ind3:
                        Y_p = Y_p.subs(X.x[ind3], 1)
                    else:
                        Y_p = Y_p.subs(X.x[ind3], 0)

                Y[n, m] = Y_p

    if td:
        t2 = time.perf_counter()
        print('Time for constructing Y: ', t2 - t3)
        t1 = time.perf_counter()

    return Y

class GenericTensor(object):
    """
    This class cannot be directly used by itself.
    Classed that inherit from this class must define __getitem__, __setitem__
    and copy0.
    """

    def __init__(self,dim1,dim2,ind_types=None):
        """
        Creates a symbolic tensor.

        Args:
            dim1 (int): How many values can each index have.
            dim2 (int): How many indeces are there in the tensor.
            ind_types (optinal[tuple]): Specifies whether individual indeces are covariant
                or contravariant. 1 specifies contravariant and -1 covariant. If not specified
                all the indeces are assumed contravariant.
        """

        self.inds = makeinds(dim1,dim2)
        self.dim1 = dim1
        self.dim2 = dim2
        if ind_types is None:
            self.ind_types = (1,)*self.dim2
        else:
            self.ind_types = ind_types
        self.trans_type = None
        self.G = None
        self.Gi = None

    def __len__(self):
        return len(self.inds)

    def __add__(self,other):
        out = self.copy0()
        for ind in self.inds:
            out[ind] = self[ind] + other[ind]
        return out

    def __sub__(self,other):
        out = self.copy0()
        for ind in self.inds:
            out[ind] = self[ind] - other[ind]
        return out

    def __mul__(self,num):
        out = self.copy0()
        for ind in self.inds:
            out[ind] = self[ind] * num
        return out

    def __div__(self,num):
        out = self.copy0()
        for ind in self.inds:
            out[ind] = old_div(self[ind], num)
        return out

    def __radd__(self,other):
        return self + other

    def __rsub__(self,other):
        return self - other

    def __rmul__(self,num):
        return self*num

    def __neg__(self):
        return self*-1

    def __iter__(self):
        return iter(self.inds)

    def reduce(self,comp,value):
        out = Tensor(0, self.dim1, self.dim2 - 1)
        for ind in out:
            ind2 = [0]*self.dim2
            for i in range(self.dim1):
                if i < comp:
                    ind2[i] = ind[i]
                if i == comp:
                    ind2[i] = value
                if i > comp:
                    ind2[i] = ind[i-1]
            ind2 = tuple(ind2)
            out[ind] = self[ind2]
        return out

    def convert(self, T, in_place=True):
        """
        Return the tensor transormed by coordinate transformation matrix T.

        Args:
            T (matrix): Coordinate transformation matrix. T transforms from A to B, ie Tx_A = x_B.

        Returns:
            ten_T (tensor): the transformed tensor
        """

        mat1 = T
        mat2 = T.inv().T

        ten_T = self.copy0()
        for ind1 in ten_T:
            for ind2 in self:
                factor = 1
                for i in range(self.dim2):
                    if self.is_contravar(i):
                        factor *= mat1[ind1[i], ind2[i]]
                    else:
                        factor *= mat2[ind1[i], ind2[i]]
                ten_T[ind1] += factor * self[ind2]

        if in_place:
            for ind in self:
                self[ind] = ten_T[ind]

        if self.G is not None:
            G_T = T * self.G * T.T
            Gi_T = T.T.inv() * self.Gi * T.inv()
            if in_place:
                self.G = G_T
                self.Gi = Gi_T
            else:
                ten_T.G = G_T
                ten_T.Gi = Gi_T

        if not in_place:
            return ten_T

    def def_trans(self, ind_trans=None, T_comp=None, P_trans=None, T_trans=None, permute_inds=None):

        inp_type_1 = ind_trans is not None and T_comp is not None
        inp_type_2 = P_trans is not None and T_trans is not None
        if inp_type_1 and inp_type_2:
            raise Exception('You have to specify either ind_trans and T_comp or P_trans and T_trans')
        if (not inp_type_1) and (not inp_type_2):
            raise Exception('You have to specify either ind_trans and T_comp or P_trans and T_trans')
        if (permute_inds is not None) and (not inp_type_1):
            raise Exception('permute_inds is only allowed for inp_type = 1 ')
        if inp_type_1:
            self.trans_type = 1
        if inp_type_2:
            self.trans_type = 2
        self.ind_trans = ind_trans
        self.T_comp = T_comp
        self.P_trans = P_trans
        self.T_trans = T_trans
        self.permute_inds = permute_inds

    def use_numpy_mode(self):
        if isinstance(self, NumTensor):
            return True
        else:
            return False

    def transform(self, sym):

        numpy_mode = self.use_numpy_mode()

        if self.trans_type is None:
            raise Exception('To transform the tensor, the transformation rules must be defined')

        R_list = []
        for i in range(self.dim2):
            if self.trans_type == 1:
                R = sym.get_R(self.ind_trans[i])
            elif self.trans_type == 2:
                R = sym.R
            if self.is_contravar(i) == 1:
                R_list.append(R)
            else:
                R_list.append(R.inv().T)

        ten_R = self.copy0()

        factor_ini = 1
        if self.trans_type == 1:
            if sym.has_T and self.T_comp == -1:
                factor_ini *= -1
        elif self.trans_type == 2:
            if sym.has_T and self.T_trans == -1:
                factor_ini *= -1
            if R_list[0].det() == -1 and self.P_trans == -1:
                factor_ini *= -1

        for ind1 in ten_R:
            for ind2 in self:
                factor = factor_ini
                for i in range(self.dim2):
                    factor *= R_list[i][ind1[i], ind2[i]]
                if numpy_mode:
                    factor = float(factor)
                if self.permute_inds is not None and sym.has_T:
                    ind2_p = [0] * len(ind2)
                    for i in range(len(ind2)):
                        ind2_p[i] = ind2[self.permute_inds[i]]
                    ind2_p = tuple(ind2_p)
                else:
                    ind2_p = ind2
                ten_R[ind1] += factor * self[ind2_p]

        return ten_R

    def is_even(self, sym=None):

        if self.trans_type is None:
            raise Exception('To transform the tensor, the transformation rules must be defined')

        if sym is None:
            T = create_T()
        else:
            T = sym
        X_T = self.transform(T)
        if X_T == self:
            return True
        elif X_T == -self:
            return False
        else:
            self.pprint()
            X_T.pprint()
            raise Exception('Wrong transformation under time-reversal')

    def def_metric(self, G):
        """
        Defines the metric for the coordinate system in which the tensor is defined

        G should be the covariant metric.
        """

        self.G = G
        self.Gi = G.inv()

    def reverse_index(self, i, in_place=True):

        numpy_mode = self.use_numpy_mode()

        if self.ind_types[i] == 1:
            if self.Gi is None:
                raise Exception("Metric tensor not defined")
            Gt = self.Gi
        if self.ind_types[i] == -1:
            if self.G is None:
                raise Exception("Metric tensor not defined")
            Gt = self.G

        out = self.copy0()

        for ind in self:
            out[ind] = 0
            for j in range(self.dim1):
                ind2 = list(ind)
                ind2[i] = j
                ind2 = tuple(ind2)
                if numpy_mode:
                    Gtij = float(Gt[ind[i], j])
                else:
                    Gtij = Gt[ind[i], j]
                out[ind] += Gtij * self[ind2]

        if in_place:
            for ind in self:
                self[ind] = out[ind]

        ind_types = list(self.ind_types)
        ind_types[i] = -ind_types[i]
        if in_place:
            self.ind_types = tuple(ind_types)
        else:
            out.ind_types = tuple(ind_types)

        if not in_place:
            return out

    def raise_index(self, i):

        if self.ind_types[i] == 1:
            raise Exception("Index is already covariant")
        else:
            return self.reverse_index(i)

    def lower_index(self, i):

        if self.ind_types[i] == -1:
            raise Exception("Index is already contravariant")
        else:
            return self.reverse_index(i)

    def is_contravar(self,i):
        """Checkes if the index i is contravariant."""
        if self.ind_types[i] == 1:
            return True
        elif self.ind_types[i] == -1:
            return False
        else:
            raise Exception('Wrong ind type')

    def is_covar(self,i):
        """Checkes if the index i is covariant."""
        if self.ind_types[i] == 1:
            return False
        elif self.ind_types[i] == -1:
            return True
        else:
            raise Exception('Wrong ind type')


class Tensor(GenericTensor):
    """
    Creates a symbolic tensor.

    Usage:
        Use by t=tensor('s',dim1,dim2), where 's' means the tensor should be symbolic, dim2 is the number of indeces
             of the tensor, dim1 is the number of values each index can have.
        By default variables will be called x### for a different variable name, Run with tensor('s',dim1,dim2,'name').
        For nonsymbolic zero tensor, run  tensor(0,dim1,dim2).
        Print by print t
        Write out element of the tensor by t[1,2,3] or t[(1,2,3)] for example
        Assign a value to element: t[1,2,3] = 0.
        Sum or substract two tensors: t1+t2.
        Multiply by a number or symbolic variable: t*2.
        Loop over all elements, following will print all elements for example. Note that the loop is over indeces, not elements!
         for i in t:
           print t[i]
        If you need to use the symbolic variables use t.x[index], for example for x011, use t.x[0,1,1] (or t.x[(0,1,1)]).
            You can do for example t[0,0,0] = t.x[1,1,1], then t[0,0,0] will be equal to x111.
            You can also access x011 by t['x011'].
    """

    def __init__(self,kind,dim1,dim2,name='x',ind_types=None):
        """
        Creates a symbolic tensor.

        Args:
            kind : Sets what kind of tensor. 's' for symbolic, 0 for zero tensor
            dim1 (int): How many values can each index have.
            dim2 (int): How many indeces are there in the tensor.
            name (optional[str]): Name of the symbolic variables. Defaults to 'x'.
            ind_types (optinal[tuple]): Specifies whether individual indeces are covariant
                or contravariant. 1 specifies contravariant and -1 covariant. If not specified
                all the indeces are assumed contravariant.
        """

        super().__init__(dim1,dim2,ind_types)
        self.name = name
        if kind == 's':
            self.v = {}
            for ind in self.inds:
                s_tot = var_name(name,ind,self.dim1)
                self.v[s_tot] = sympy.symbols(s_tot)
        # self.t contains the tensor itself, stored as a dictionary
        self.t = {}
        #self.x contains the symbolic variables in a form that can be easily retrieved
        self.x = {}
        type_found = False
        for ind in self.inds:
            if kind == 0:
                type_found = True
                self.t[ind] = 0
            if kind == 's':
                type_found = True
                n_ind = var_name(name,ind,self.dim1)
                self.t[ind] = self.v[n_ind]
                self.x[ind] = self.v[n_ind]
        if kind == 0:
            self.v = None
            self.x = None
        if type_found == False:
            raise Exception("wrong tensor type")

    def __getitem__(self,key):
        if type(key) == tuple:
            return self.t[key]
        elif isinstance(key,int):
            return self.t[(key,)]
        elif isinstance(key,string_types):
            return self.v[key]
        raise Exception('Unexpected key type for key {} with type {}.'.format(key,type(key)))

    def __setitem__(self,key,value):
        if type(key) != tuple:
            raise TypeError
        elif len(key) != self.dim2:
            raise TypeError
        else:
            for i in key:
                if i not in list(range(self.dim1)):
                    raise TypeError
        self.t[key]=value

    def __str__(self):
        out = ''
        for ind in self:
            out = out + ind.__str__() + ' ' + self[ind].__str__() + '\n'
        return out

    def __eq__(self,other):
        out = True
        if self.dim1 != other.dim1 or self.dim2 != other.dim2:
            out = False
        else:
            for ind in self.inds:
                if sympy.simplify(self[ind]-other[ind]) != 0:
                    out = False
        return out

    def __ne__(self,other):
        if self == other:
            return False
        else:
            return True
    def __type__(self):
        return 'tensor'

    def mat(self,numpy=False):
       #outputs a matrix form of itself either in sympy format (default) or numpy format 
       if self.dim2 != 2:
           raise TypeError
       if not numpy:
           out = sympy.zeros(self.dim1,self.dim1)
       if numpy:
           out = np.zeros((self.dim1,self.dim1))
       for i in range(self.dim1):
           for j in range(self.dim1):
               out[i,j] = self[i,j]
       return out

    def subs(self,old,new='notset',inplace=True):
        if inplace:
            #the default behavior is stupid since it modifies a tensor and also returns it
            #however I'm afraid of changing it since it could break something:)
            for ind in self:
                if new != 'notset':
                    self[ind] = self[ind].subs(old,new)
                else:
                    self[ind] = self[ind].subs(old)
            return self
        else:
            out = self.copy0()
            for ind in self:
                if new != 'notset':
                    out[ind] = self[ind].subs(old, new)
                else:
                    out[ind] = self[ind].subs(old)
            return out

    def pprint(self,print_format=None,latex=False,no_newline=False,ind_types=False,remove_zeros=False,ret=False):

        if remove_zeros:
            self.remove_zeros()
        if ind_types:
            print(self.ind_types)
        if self.dim2 == 1:
            vec = [self[i] for i in range(self.dim1)]
            vec = sympy.Matrix([vec])
            if latex:
                if not ret:
                    print(sympy.latex(vec))
                else:
                    return sympy.latex(vec)
            else:
                sympy.pprint(vec)
        elif self.dim2 == 2:
            if latex:
                if not ret:
                    if no_newline:
                        print(sympy.latex(self.mat()), end=' ')
                    else:
                        print(sympy.latex(self.mat()))
                else:
                    return sympy.latex(self.mat())
            else:
                sympy.pprint(self.mat())
        else:

            if print_format is None:
                if self.dim2 == 3:
                    print_format = 1
                else:
                    print_format = 2

            if print_format == 0:

                print(self)

            elif print_format == 1:

                if self.dim2 == 3:
                    print('X_ijk' + ' =')
                elif self.dim2 == 4:
                    print('X_ijkl' + ' =')
                else:
                    print('X_ij...pq' + ' =')

                r_inds = makeinds(self.dim1,self.dim2-2)
                for r_ind in r_inds:
                    out_str = 'X_'
                    for i in range(len(r_ind)):
                        if i == 0:
                            X = self.reduce(0,r_ind[i])
                        else:
                            X = X.reduce(0,r_ind[i])
                        #if i > 0:
                        #    out_str += ','
                        out_str += '{0}'.format(r_ind[i])
                    out_str += 'pq ='
                    print(out_str) 
                    if latex:
                        print(sympy.latex(X.mat()))
                    else:
                        X.pprint()

            elif print_format == 2:

                if latex:
                    print('WARNING: latex format not supported for print_format = 2, use print_format = 1')
                    return None

                r_inds = makeinds(self.dim1,self.dim2-2)
                r_inds2 = makeinds(self.dim1,2)
                t = PrettyTable()
                if self.dim2 == 3:
                    ind_names = ['i','j','k']
                elif self.dim2 == 4:
                    ind_names = ['i','j','k','l']
                else:
                    ind_names = ['i','j','p','q']

                t.title = '({0},{1})'.format(ind_names[-2],ind_names[-1])
                t.field_names = ([""]+[" "]+r_inds2)
                n_r_inds = len(r_inds)
                for i,r_ind in enumerate(r_inds):
                    row = [r_ind]
                    for r_ind2 in r_inds2:
                        ind = r_ind + r_ind2
                        row.append(self[ind])
                    if i == int(old_div(n_r_inds,2)):
                        if self.dim2 == 3:
                            label = "({0})".format(ind_names[0])
                        elif self.dim2 == 4:
                            label = "({0},{1})".format(ind_names[0],ind_names[1])
                        else:
                            label = "({0},{1},...)".format(ind_names[0],ind_names[1])

                    else:
                        label = ""
                    t.add_row([label]+row)
                t.hrules = prettytable.ALL
                print(t)
            else:
                raise Exception('print_format not recognized')

    def simplify(self):
        for ind in self:
            self[ind] = sympy.simplify(self[ind])

    def remove_zeros(self,num_digits=14):
        for ind in self:
            symbols = self[ind].free_symbols
            for symbol in symbols:
                if abs(self[ind].coeff(symbol)) < 1e-6:
                    self[ind] = self[ind].subs(symbol,0)

    def evalf(self,acc=15):
        out = self.copy()
        for ind in self:
            out[ind] = self[ind].evalf(acc)
        return out

    def copy0(self):
        "returns a zero tensor with the same shape and transformation rules"
        out = Tensor(0, self.dim1, self.dim2, ind_types=self.ind_types)
        out.x = self.x
        out.v = self.v
        if self.trans_type is not None:
            out.def_trans(ind_trans=self.ind_trans,T_comp=self.T_comp,
                          P_trans=self.P_trans,T_trans=self.T_trans,
                          permute_inds=self.permute_inds)
        if self.G is not None:
            out.def_metric(self.G)
        return out

    def copy(self):
        "returns a copy of itself"
        out = self.copy0()
        for ind in self:
            out[ind] = self[ind]
        return out

    def rename_vars(self,name=None,xyz=False):
        if name is None:
            name = self.name
        if xyz and self.dim1 != 3:
            raise Exception('xyz allowed only if dim1 == 3')

        new_vars = {} 

        for ind in self:
            if xyz:
                new_vars[ind] = sympy.symbols(var_name_xyz(name,ind))
            else:
                new_vars[ind] = sympy.symbols(var_name(name,ind,self.dim1))
        
        for ind in self:
            for ind2 in self:
                self[ind] = self[ind].subs(self.x[ind2],new_vars[ind2])

    def round(self,prec):
        def float2int(a):
            if abs(a) > 1e-14:
                if abs(old_div(int(a),a)-1) < 1e-14:
                    res = int(a)
                else:
                    res = a
            else:
                res = 0
            return res
        def round_expr(expr, num_digits):
            return expr.xreplace({n : float2int(round(n, num_digits)) for n in expr.atoms(sympy.Number)})
        for ind in self:
            if self[ind] != 0:
                self[ind] = round_expr(self[ind],prec)

    def convert2numtensor(self,td=False):
        out = NumTensor(0,self.dim1,self.dim2,ind_types=self.ind_types)
        Y = tensor2Y(self,'numpy',algo=3)
        out.t = Y
        return out

    def save(self,fname=None):
        """
        Exports the tensor to a json-serializable dictionary and optionaly saves it to file.
        If fname is None, it returns the dictionary, otherwise it saves it to a file fname.
        """

        out = {}
        out['dim1'] = self.dim1
        out['dim2'] = self.dim2
        out['X'] = {}
        for ind in self.inds:
            ind_str = ''.join(str(x) for x in ind)
            out['X'][ind_str] = sympy.srepr(self[ind])
        out['ind_types'] = self.ind_types
        out['name'] = self.name
        if self.G is not None:
            out['G'] = sympy.srepr(self.G)
        if self.trans_type is not None:
            out['ind_trans'] = self.ind_trans
            out['T_comp'] = self.T_comp
            out['P_trans'] = self.P_trans
            out['T_trans'] = self.T_trans
            out['permute_inds'] = self.permute_inds
        if fname is not None:
            with open(fname,'w') as f:
                json.dump(out,f)
        else:
            return out

    @staticmethod
    def load(inp):
        """
        Loads the Tensor from either a dictionary or a file.
        Args:
            inp: can be either the filename or the dictionary
        """
        if isinstance(inp,str):
            with open(inp) as f:
                inp = json.load(f)
        out = Tensor('s',inp['dim1'],inp['dim2'],name=inp['name'],ind_types=inp['ind_types'])
        if 'G' in inp:
            out.G = sympy.sympify(inp['G'])
        if 'ind_trans' in inp:
            #This is added for compatibility with old tensor files where the permute_inds was not saved
            if 'permute_inds' in inp:
                permute_inds = inp['permute_inds']
            else:
                permute_inds = None
            out.def_trans(ind_trans=inp['ind_trans'],
                          T_comp=inp['T_comp'],
                          P_trans=inp['P_trans'],
                          T_trans=inp['T_trans'],
                          permute_inds=permute_inds)
        for ind in inp['X']:
            ind_tuple = tuple(int(x) for x in ind)
            out[ind_tuple] = sympy.sympify(inp['X'][ind])
        return out


    def subs_tensor(self,Y):

        def get_vars(expr,name):
            return list(set(re.findall(r'{}[0-9]+'.format(name), sympy.srepr(expr))))

        try:
            var_name = list(self.v.keys())[0][0]
        except:
            var_name = 'x'

        var_names = get_vars(self,var_name)
        out = self.copy()
        var_values = {}
        for ind in out:
            vars_ind = get_vars(out[ind],var_name)
            if len(vars_ind) == 1:
                var = vars_ind[0]
                sol = sympy.solve(out[ind]-Y[ind],var)
                if len(sol) == 1:
                    var_values[var] = sol[0]
        if len(var_values) != len(var_names):
            print("Couldn't find variable values, only works for simple tensors!")
            return None

        for ind in out:
            for x in var_names:
                out[ind] = out[ind].subs(x,var_values[x])

        return out

    def check_calc_symmetry(self, Xc, scale, verbosity=0):

        X0 = self.copy0()
        symmetry_ok = True
        if self == X0:

            if norm(Xc) > scale * 1e-6:
                symmetry_ok = False

            if verbosity > 0:
                print('OK') if symmetry_ok else print('Symmetry not OK!')

                if not symmetry_ok:
                    print('Symmetry tensor is zero')
                    print('norm: ', norm(Xc))

        else:
            Xs = self.subs_tensor(Xc)
            Xsn = Xs.convert2numpy()
            if verbosity > 1:
                print(Xsn)
            if Xsn is None:
                print('Warning couldnt convert to numpy')
                return None
            dif = norm(Xsn - Xc)

            if dif > scale * 1e-4:
                symmetry_ok = False

            uvals_s = len(get_unique_vals_symbolic(self))
            uvals_c = len(get_unique_vals(Xc, scale * 1e-3, scale * 1e-6))

            if uvals_s != uvals_c:
                symmetry_ok = False

            if verbosity > 0:
                print('OK') if symmetry_ok else print('Symmetry not OK!')

                if not symmetry_ok:
                    print('Symmetry error: ', dif)
                    print('norm: ', norm(Xc))
                    print('Unique vals symmetry: {}, calculation {}'.format(uvals_s, uvals_c))

                    self.pprint()
                    print(Xc)

        return symmetry_ok

    def convert2numpy(self,acc=None):
        out = np.zeros((self.dim1,)*self.dim2)

        try:
            for ind in self:
                out[ind] = self[ind].evalf(acc)
        except:
            out = None
            print('Conversion failed, conversion is only possible for numeric tensors.')

        return out



class NumTensor(GenericTensor):

    def __init__(self,kind,dim1,dim2,name='x',ind_types=None):
        """
        Creates a symbolic tensor represented by a matrix.

        This is only possible for linear tensors, that is tensors such that every element is a linear
        combination of symbolic variables

        Args:
            kind : Sets what kind of tensor. 's' for symbolic, 0 for zero tensor
            dim1 (int): How many values can each index have.
            dim2 (int): How many indeces are there in the tensor.
            name (optional[str]): Name of the symbolic variables. Defaults to 'x'.
            ind_types (optinal[tuple]): Specifies whether individual indeces are covariant
                or contravariant. 1 specifies contravariant and -1 covariant. If not specified
                all the indeces are assumed contravariant.
        """

        super().__init__(dim1,dim2,ind_types)
        self.name = name
        # self.t contains the tensor itself, stored as an array
        if kind == 0:
            self.t = np.zeros((len(self.inds),len(self.inds)))
        elif kind == 's':
            self.t = np.zeros((len(self.inds),len(self.inds)))
            for i in range(len(self.inds)):
                self.t[i,i] = 1
        else:
            raise Exception("wrong tensor type")

    def ind2i(self,ind):
        return self.inds.index(ind)

    def __getitem__(self,key):
        if type(key) == tuple:
            return self.t[self.ind2i(key)]
        raise Exception('Unexpected key type for key {} with type {}.'.format(key,type(key)))

    def __setitem__(self,key,value):
        if type(key) != tuple:
            raise TypeError
        elif len(key) != self.dim2:
            raise TypeError
        else:
            for i in key:
                if i not in list(range(self.dim1)):
                    raise TypeError
        self.t[self.ind2i(key)]=value

    def __mul__(self,num):
        try:
            num = float(num)
        except:
            raise Exception('Can only multiply NumTensor by float!')
        out = self.copy0()
        for ind in self.inds:
            out[ind] = self[ind] * num
        return out

    def __str__(self):
        return self.t.__str__()

    def __eq__(self,other):
        return self.t == other.t

    def __ne__(self,other):
        if self == other:
            return False
        else:
            return True

    def copy0(self):
        "returns a zero tensor with the same shape and transformation rules"
        out = NumTensor(0, self.dim1, self.dim2, ind_types=self.ind_types)
        if self.trans_type is not None:
            out.def_trans(ind_trans=self.ind_trans,T_comp=self.T_comp,
                          P_trans=self.P_trans,T_trans=self.T_trans,
                          permute_inds=self.permute_inds)
        if self.G is not None:
            out.def_metric(self.G)
        return out

    def copy(self):
        out = self.copy0()
        out.t = self.t
        return out

    def pprint(self):
        print(self.t)

    def convert2tensor(self,num_prec=None,round_prec=None,warn_prec=None):
        """Converts to a Tensor with exact coefficients.

        In the numerical mode (num_prec set) every coefficient is recognised as an exact number
        (recognize_float): |c| < num_prec gives 0, a coefficient within num_prec of a simple
        value gives that value, any other coefficient is rounded to round_prec digits. If
        warn_prec is set, a warning is printed for coefficients that are recognised although
        they differ from the exact value by more than warn_prec (recognition_near_misses).
        """

        if num_prec is not None:
            float_vals = get_float_vals()
            if warn_prec is not None:
                warn_near_misses(self.t[np.abs(self.t) > 1e-14], num_prec, warn_prec, vals=float_vals)

        out = Tensor('s',self.dim1,self.dim2,self.name,self.ind_types)

        if self.trans_type is not None:
            out.def_trans(ind_trans=self.ind_trans,T_comp=self.T_comp,
                          P_trans=self.P_trans,T_trans=self.T_trans,
                          permute_inds=self.permute_inds)
        if self.G is not None:
            out.def_metric(self.G)

        for ind in self.inds:
                out[ind] = sympy.core.Integer(0)

        if num_prec is None:
            nonzero_inds = self.t.nonzero()
        else:
            nonzero_inds = (np.abs(self.t) > num_prec).nonzero()
        n_nz = len(nonzero_inds[0])
        for l in range(n_nz):
            i = nonzero_inds[0][l]
            j = nonzero_inds[1][l]
            ind1 = self.inds[i]
            ind2 = self.inds[j]
            if num_prec is None:
                c = self.t[i,j]
            else:
                c = recognize_float(self.t[i, j], num_prec, vals=float_vals, round_prec=round_prec)
            out[ind1] += c * out.x[ind2]
        return out

    def subs(self,i,sub):
        ind_coeffs = self.t[:,i].copy()
        self.t[:,i] = 0
        for row in range(len(self.inds)):
            self.t[row,:] += sub * ind_coeffs[row]

    def round(self,decimals):
        self.t = np.round(self.t,decimals)

    def is_even(self, sym=None,num_prec=1e-14):

        if self.trans_type is None:
            raise Exception('To transform the tensor, the transformation rules must be defined')

        if sym is None:
            T = create_T()
        else:
            T = sym
        X_T = self.transform(T)
        if np.max(np.abs(X_T.t - self.t)) < num_prec:
            return True
        elif np.max(np.abs(X_T.t + self.t)) < num_prec:
            return False
        else:
            raise Exception('Wrong transformation under time-reversal')

    def transform(self, sym):

        if self.trans_type is None:
            raise Exception('To transform the tensor, the transformation rules must be defined')

        R_list = []
        for i in range(self.dim2):
            if self.trans_type == 1:
                R = sym.get_R(self.ind_trans[i])
            elif self.trans_type == 2:
                R = sym.R
            if self.is_contravar(i) == 1:
                R_list.append(np.array(R,dtype=float))
            else:
                R_list.append(np.array(R.inv().T,dtype=float))

        ten_R = self.copy0()

        trans_mat = np.ones((len(self.inds),len(self.inds)))
        for i,ind1 in enumerate(self):
            for j,ind2 in enumerate(self):
                for l in range(self.dim2):
                    trans_mat[i,j] *= R_list[l][ind1[l],ind2[l]]

        if self.trans_type == 1:
            if sym.has_T and self.T_comp == -1:
                trans_mat *= -1
        elif self.trans_type == 2:
            if sym.has_T and self.T_trans == -1:
                trans_mat *= -1
            if R_list[0].det() == -1 and self.P_trans == -1:
                trans_mat *= -1

        ten_R.t = np.matmul(trans_mat,self.t)

        return ten_R

    def convert(self, T, in_place=True):
        """
        Return the tensor transormed by coordinate transformation matrix T.

        Args:
            T (matrix): Coordinate transformation matrix. T transforms from A to B, ie Tx_A = x_B.

        Returns:
            ten_T (tensor): the transformed tensor
        """

        mat1 = np.array(T,dtype=float)
        mat2 = np.array(T.inv().T,dtype=float)

        if not in_place:
            ten_T = self.copy0()

        mats = []
        for l in range(self.dim2):
            if self.is_contravar(l):
                mats.append(mat1)
            else:
                mats.append(mat2)

        trans_mat = np.ones((len(self.inds),len(self.inds)))

        for i,ind1 in enumerate(self):
            for j,ind2 in enumerate(self):
                for l in range(self.dim2):
                    trans_mat[i,j] *= mats[l][ind1[l], ind2[l]]

        newt = np.matmul(trans_mat,self.t)
        if in_place:
            self.t = newt
        else:
            ten_T.t = newt


        if self.G is not None:
            G_T = T * self.G * T.T
            Gi_T = T.T.inv() * self.Gi * T.inv()
            if in_place:
                self.G = G_T
                self.Gi = Gi_T
            else:
                ten_T.G = G_T
                ten_T.Gi = Gi_T

        if not in_place:
            return ten_T

class matrix(Tensor):

     def __init__(self,kind,dim1,name='x'):
         Tensor.__init__(self, kind, dim1, 2, name)

     def __mul__(self,other):
         if isinstance(other, matrix):
                 out = mat2ten(self.mat()*other.mat())
         else:
             out = matrix(0,self.dim1)
             for ind in self.inds:
                 out[ind] = self[ind] * other
         return out

     def __rmul__(self,other):
         if isinstance(other, matrix):
             out = mat2ten(other.mat()*self.mat())
         else:
             out = matrix(0,self.dim1)
             for ind in self.inds:
                 out[ind] = self[ind] * other
         return out

     def __add__(self,other):
         out = matrix(0,self.dim1)
         for ind in self.inds:
             out[ind] = self[ind] + other[ind]
         return out

     def __sub__(self,other):
         out = matrix(0,self.dim1,self.dim2)
         for ind in self.inds:
             out[ind] = self[ind] - other[ind]
         return out

     def __div__(self,num):
         out = matrix(0,self.dim1,self.dim2)
         for ind in self.inds:
             out[ind] = old_div(self[ind], num)
         return out

     def __radd__(self,other):
         return self + other

     def __rsub__(self,other):
         return self - other

     def T(self):
         return mat2ten(self.mat().T)

    
            

def makeinds(dim1,dim2):

     for d in range(dim2):
         if d == 0:
             num = list(range(dim1))
         else:
             num1 = copy.deepcopy(num)
             num = []
             for n in num1:
                 for i in range(dim1):
                     if d == 1:
                         num.append([i]+[n])
                     else:
                         num.append([i]+n)
     for i in range(len(num)):
         if isinstance(num[i], (int,int)):
             num[i] = (num[i],)
         else:
             num[i] = tuple(num[i])

     return num


def var_name(name,num,dim):

     s_ind = ''
     for i in num:
         if dim < 11:
             s_ind = s_ind + str(i)
         else:
             s_ind = s_ind + '_' + str(i)

     if dim <11:
         s_tot = '%s%s' % (name,s_ind)
     else:
         s_tot = '%s%s' % (name,s_ind)

     return s_tot 

def var_name_xyz(name,num):
    xyz = ['x','y','z']
    s_ind = ''
    for i in num:
        s_ind = s_ind + xyz[i] 

    s_tot = name + '_' + s_ind

    return s_tot
def mat2ten(mat):
     try:
         ncols = mat.cols
         nrows = mat.rows
     except AttributeError:
         ncols = mat.shape[0]
         nrows = mat.shape[1]
     if ncols != nrows:
         raise TypeError
     else:
         out = matrix(0,ncols,2)
         for i in range(ncols):
             for j in range(ncols):
                 out[i,j] = mat[i,j]
         return out
     


# ---------------------------------------------------------------------------
# Vectorised operations on the columns of a NumTensor.
#
# These do not change NumTensor itself. They operate on X.t of shape (N, r), N = dim1**dim2,
# where every column is one tensor in flattened form (rows ordered as X.inds, i.e. the FIRST
# index varies fastest). r can be smaller than N: this is used by
# symmetrize.symmetr_nullspace, which works with a basis of the solution space instead of
# the full N x N representation.
# ---------------------------------------------------------------------------

def _index_axis(l, rank):
    """Axis of a C-order reshape (dim1,)*rank that corresponds to tensor index l."""
    return rank - 1 - l


def apply_index_mats(t, mats, dim1):
    """Applies mats[l] (numpy array or None for identity) to index l of every column of t."""
    rank = len(mats)
    n_col = t.shape[1]
    a = t.reshape((dim1,) * rank + (n_col,))
    for l, M in enumerate(mats):
        if M is None:
            continue
        ax = _index_axis(l, rank)
        a = np.moveaxis(np.tensordot(M, a, axes=([1], [ax])), 0, ax)
    return np.ascontiguousarray(a).reshape(dim1 ** rank, n_col)


def permute_index_slots(t, perm, dim1):
    """Index relabelling of every column of t: Y[ind_p] = X[ind] with ind_p[perm[i]] = ind[i]."""
    rank = len(perm)
    n_col = t.shape[1]
    a = t.reshape((dim1,) * rank + (n_col,))
    axes = [0] * (rank + 1)
    for i in range(rank):
        axes[_index_axis(perm[i], rank)] = _index_axis(i, rank)
    axes[rank] = rank
    return np.ascontiguousarray(np.transpose(a, axes)).reshape(dim1 ** rank, n_col)


def with_columns(X, t):
    """A shallow copy of the NumTensor X (same shape, rules and metric) whose t is replaced by t.

    Unlike X.copy0() this does not allocate an N x N matrix.
    """
    out = copy.copy(X)
    out.t = t
    return out


def transform_matrices(X, sym):
    """The per-index matrices and the overall factor used by X.transform(sym)."""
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


def transform_columns(X, sym):
    """Same as NumTensor.transform(sym), but vectorised and for any number of columns."""
    if X.trans_type is None:
        raise Exception('To transform the tensor, the transformation rules must be defined')
    if X.trans_type == 1 and X.permute_inds is not None and sym.has_T:
        raise NotImplementedError('permute_inds is not supported by transform_columns')
    mats, factor = transform_matrices(X, sym)
    return with_columns(X, factor * apply_index_mats(X.t, mats, X.dim1))


def convert_columns(X, T):
    """Same as NumTensor.convert(T, in_place=False), but vectorised and for any number of columns."""
    mat1 = np.array(T, dtype=float)
    mat2 = np.array(T.inv().T, dtype=float)
    mats = [mat1 if X.is_contravar(l) else mat2 for l in range(X.dim2)]
    out = with_columns(X, apply_index_mats(X.t, mats, X.dim1))
    if X.G is not None:
        out.G = T * X.G * T.T
        out.Gi = T.T.inv() * X.Gi * T.inv()
    return out


def permute_inds_columns(X, perm, factor):
    """The index permutation used by symmetrize_same_op and symmetrize_sym_inds, vectorised:
    X_T[ind_T] = factor * X[ind] with ind_T[i] = ind[perm[i]]; indices whose
    co/contravariance changes are converted back with the metric, as in reverse_index.
    """
    rank = X.dim2
    # perm can be a list or a dict {i: perm[i]} (symmetrize_same_op uses a dict)
    perm = [perm[i] for i in range(rank)]
    # ind_T[i] = ind[perm[i]]  <=>  ind_T[perm_inv[j]] = ind[j]
    perm_inv = [0] * rank
    for i, p in enumerate(perm):
        perm_inv[p] = i
    t = factor * permute_index_slots(X.t, perm_inv, X.dim1)
    ind_types_T = [X.ind_types[perm[i]] for i in range(rank)]
    mats = [None] * rank
    for i in range(rank):
        if ind_types_T[i] != X.ind_types[i]:
            Gt = X.Gi if ind_types_T[i] == 1 else X.G
            if Gt is None:
                raise Exception('Metric tensor not defined')
            mats[i] = np.array(Gt, dtype=float)
    if any(M is not None for M in mats):
        t = apply_index_mats(t, mats, X.dim1)
    return with_columns(X, t)
