from __future__ import print_function
from __future__ import absolute_import
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
from builtins import range
from builtins import object
import re
import copy
import sys
import math
import time

import sympy
from scipy.linalg import lu,qr
from scipy.io import savemat
import numpy as np
import numpy.linalg
from numpy.linalg import svd
import mpmath   

from .tensors import matrix, mat2ten, tensor2Y
from .tensors import NumTensor as _NumTensor
from .tensors import with_columns, transform_columns, permute_inds_columns
from .fslib import transform_position
from .conv_index import *

__all__ = ['params_trans', 'symmetr_opt', 'symmetr', 'even_odd', 'symetrize_res', 'symmetrize_same_op',
           'symmetrize_sym_inds', 'symmetr_AB', 'symmetr_legacy', 'symmetr_nullspace', 'nullspace_update', 'permutation_basis',
           'basis_to_rref', 'rref_to_numtensor', 'numtensor_basis', 'trans_columns', 'trans_same_op_columns',
           'trans_sym_inds_columns', 'same_op_perms', 'sym_inds_constraints']

def num_rref(Y,prec=15):

    Y = np.matrix(Y)

    pl,U = lu(Y,permute_l=True)
    #P,L,U = mpmath.lu(Y)

    #print('L,U decomposition')
    #print(pl)
    #print(U)

    pivots = []
    for i in range(U.shape[0]):
        for j in range(U.shape[1]):
            pivot_found = False
            if U[i,j] != 0 and not pivot_found:
                pivots.append(j)
                U[i,:] /= U[i,j]
                break
    try:
        np.linalg.inv(pl)
    except:
        print('The PL matrix is singular. The output of the code may be wrong!!!!')
    return U,pivots

def QR_rref(V,num_prec=1e-10):
    Q,R = qr(V)
    return U_to_rref(R,num_prec=num_prec)

def U_to_rref(U,num_prec=1e-10):
    U_out = U.copy()
    pivots = []
    for row in range(U_out.shape[0]):
        found_pivot = False
        for col in range(U_out.shape[1]):
            if abs(U_out[row,col]) >= num_prec:
                if col not in pivots:
                    pivots.append(col)
                    U_out[row,:] = U_out[row,:] / U_out[row,col]
                    found_pivot = True
                    break
                else:
                    U_out[row,:] -= U_out[pivots.index(col),:] * U_out[row,col]
        if not found_pivot:
            raise Exception('Did not find pivot!')
            
    pivots_i = [(p,i) for i,p in enumerate(pivots)]
    pivots_i.sort()
    sorted_pivots,permutation = zip(*pivots_i)
    if permutation != tuple(range(len(pivots))):
        U_out_perm = U_out.copy()
        for row in range(U_out.shape[0]):
            U_out_perm[row,:] = U_out[permutation[row],:]
    
        pivots = sorted_pivots
        U_out = U_out_perm

    for piv_row,col in enumerate(pivots):
        for row in range(U_out.shape[0]):
            if row < piv_row:
                if abs(U_out[row,col]) >= num_prec:
                    U_out[row,:] -= U_out[row,col] * U_out[piv_row,:]
    return U_out,pivots

def get_rref(U,num_prec=1e-10):
    """
    This transforms the matrix in to a reduced row echelong form. The algorithm is taken
    from octave and should be exactly the same.

    Columns that are smaller than num_prec are set to zero.
    """
    U_o = U.copy()
    pivots = []
    row = 0
    rows,columns = U.shape
    for col in range(columns):
        m,pivot = [np.max(np.abs(U_o[row:,col])),np.argmax(np.abs(U_o[row:,col]))]
        pivot = pivot + row
        
        if m < num_prec:
            U_o[row:,col] = np.zeros((rows-row))
        else:
            pivots.append(col)
            U_o[[pivot,row],:] = U_o[[row,pivot],:]
            U_o[row,:] = U_o[row,:] / U_o[row,col]
            for r in range(rows):
                if r != row:
                    U_o[r,:] -= U_o[row,:] * U_o[r,col]
            if row == rows-1:
                break
            else:
                row += 1
    
    return U_o,pivots


import numpy as np
import scipy.linalg as la


def get_rref_qrcp(V2):
    """
    Computes the RREF of a wide matrix V2 using highly stable
    QR decomposition with column pivoting.
    """
    # 1. Perform QR with column pivoting
    Q, R, P = la.qr(V2, pivoting=True)

    k = V2.shape[0]  # Number of equations/rows

    # 2. Extract the square, upper-triangular R1 block
    R1 = R[:, :k]

    # 3. We want M = R1^{-1} * Q^T * V2.
    # We set this up as a linear system: R1 * M = Q^T * V2
    B = Q.T @ V2

    # 4. Solve the triangular system safely
    V2_rref = la.solve_triangular(R1, B, lower=False)

    # 5. The pivots are the first k variables chosen by the permutation array
    pivs = P[:k].tolist()

    return V2_rref, pivs

class params_trans(object):
    def __init__(self,op1,op2,op3,l,T=None,sym_format='findsym'):
        self.op1 = op1
        self.op2 = op2
        self.op3 = op3
        self.l = l
        self.T = T
        self.sym_format = sym_format

class SymmetrOpt(object):
    def __init__(self,num_prec=None,debug=False,debug_time=False,debug_Y=False,round_prec=None,numX=False,
                 legacy=False,num_warn_prec=None):
        # legacy: use symmetr_legacy (the original algorithm) also for NumTensor
        self.legacy = legacy
        # round_prec: in the numerical mode with NumTensor, coefficients are rounded only at the
        # end, when they are recognised as exact numbers (tensors.recognize_float); then only the
        # coefficients that are not recognised are rounded to round_prec digits. Tensor (symbolic
        # classes, --no-numX, mham) is still rounded after every symmetrization step.
        # num_warn_prec: coefficients recognised as exact numbers although they differ from them
        # by more than this trigger a warning (tensors.recognition_near_misses); None: no check.
        self.num_warn_prec = num_warn_prec
        self.num_prec = num_prec
        self.debug = debug
        self.debug_time = debug_time
        self.debug_Y = debug_Y
        self.round_prec = round_prec
        self.numX = numX

def symmetr(syms,X,trans_func,params,opt=None):
    """
    Symmetrizes a tensor X given a list of symmetries and a transformation function.

    This is a wrapper that selects the algorithm:

    - symmetr_nullspace (default) for NumTensor in the numerical mode (opt.numX). It works
      on an orthonormal basis of the solution space and runs the Gaussian elimination only
      once at the end. The result has the same form (and the same free parameters).
    - symmetr_legacy, the original algorithm, for Tensor (symbolic or --no-numX), or when
      opt.legacy is set (--legacy-solver).

    Args:
        syms: list of symmetry operations
        X: tensor - must be a tensor class
        trans_func: function that transforms the tensor X using symmetry sym:
            X_trans = trans_func(X,sym,params). If trans_func returns None then the symmetry
            operation is ignored. For symmetr_nullspace, X is passed with t of shape (N, r)
            (one basis vector per column). If trans_func has an attribute columns_func, that
            function is used instead (it must handle any number of columns); otherwise the
            columns are padded to the usual N x N form before calling trans_func.
        params: parameters to be sent to function trans_func

    Returns:
        X_trans: the symmetry restricted form of tensor X
    """
    if opt is None:
        opt = SymmetrOpt()
    if getattr(opt, 'legacy', False) or not isinstance(X, _NumTensor) or not opt.numX:
        return symmetr_legacy(syms,X,trans_func,params,opt)
    func = getattr(trans_func, 'columns_func', None)
    if func is None:
        func = _padded_trans_func(trans_func)
    return symmetr_nullspace(syms,X,func,params,opt)

def _padded_trans_func(trans_func):
    """Lets a trans_func written for the N x N NumTensor form be used by symmetr_nullspace."""
    def func(X,sym,params):
        N = len(X.inds)
        r = X.t.shape[1]
        t = np.zeros((N, N))
        t[:, :r] = X.t
        X_t = trans_func(with_columns(X, t), sym, params)
        if X_t is None:
            return None
        return with_columns(X_t, X_t.t[:, :r])
    return func

def symmetr_legacy(syms,X,trans_func,params,opt=None):
    """
    The original symmetrization algorithm (unchanged). symmetr calls it for Tensor and when
    opt.legacy is set; otherwise symmetr uses symmetr_nullspace.

    This symmetrizes a tensor X given a list of symmetries and a transformation function.

    Args:
        syms: list of symmetry operations
        X: tensor - must be a tensor class
        trans_func: function that transforms the tensor X using symmetry sym
            trans_func must work in the following way:
            X_trans = trans_func(X,sym,params)
            If trans_func returns None then the symmetry operation is ignored
        params: parameters to be sent to function trans_func

    Returns:
        X_trans: the symmetry restricted form of tensor X
    """
    if opt is None:
        opt = SymmetrOpt()
    num_prec = opt.num_prec
    debug = opt.debug
    debug_time = opt.debug_time
    debug_Y = opt.debug_Y
    #if opt.numX and num_prec is None:
    #    raise Exception('In the numX mode, num_prec must be specified!')

    if debug_time:
        print('Symmetrize starting')

    if num_prec is None:
        algo = 1
        algo_solve = 0
    else:
        algo = 3
        algo_solve = 1

    if debug:
        print('')
        print('======= Starting symmetrizing =======')

    #we do a loop over all symmetry operations, for each symmetry, we find what form the response matrix can have, when the system has this symmetry
    #for next symmetry we take the symmetrized matrix from the previous symmetry as a starting point
    for sym in syms:
        
        if debug:
            print('Symmetry:') 
            print(sym)
            print('')

        if debug_time:
            t0 = time.perf_counter()

        X_trans = trans_func(X,sym,params)
        if X_trans is None:
            continue

        if debug:
            print('')
            print('Current form of the tensor:')
            print('')
            X.pprint()
            print('')
            print('Transformed tensor:')
            print('')
            X_trans.pprint()
        #X.pprint()
        #X_trans.pprint()
        #The tensor must be equal to the transformed tensor, this give us a system of linear equations.
        #matrix Y is a matrix that represents this system, ie the system X-X_trans = 0
        #we reverse the order of the rows
        # it doesn't really matter but the results are more natural this way

        if debug_time:
            t1 = time.perf_counter()
            print('Time for transforming the tensor: ',t1-t0) 
            t0 = time.perf_counter()

        #equal = (X_trans == X)
        if debug_time:
            t3= time.perf_counter()
            print('Time for checking equality: ',t3-t0)
        #if equal:
        #    continue

        if not opt.numX:
            Y = tensor2Y(X-X_trans,Y_format='sympy',algo=algo,reverse=True,td=False)
        else:
            Y = X.t - X_trans.t

        """
        algo_solve == 0: We use the sympy rref function. This seems to have issues though even if num_prec is set.
        algo_solve == 1: We svd decomposition to find the nullspace and the convert to rref using get_rref.
        """
        if algo_solve == 0:

            #this transforms the matrix into the Reduced row echelon form
            #piv are the indeces o the pivot columns
            if num_prec is None:
                [rref,piv] = Y.rref()
            else:
                def zerofunc(x):
                    try:
                        a = abs(x) < num_prec
                        if a:
                            result = True
                        else:
                            result = False
                    except:
                        result = None
                    #print(result)
                    return result
                #sympy.pprint(Y)
                [rref,piv] = Y.rref(iszerofunc=lambda x:abs(x)<num_prec)        
                #[rref,piv ] = num_rref(Y)
                #[rref,piv] = Y.rref(iszerofunc=zerofunc)        

            if debug_time:
                t2 = time.perf_counter()
                print('Time for reducing Y to reduced row echelon form: ', t2-t1)

            if debug_Y:
                print('')
                print('Matrix representing the linear equation system that has to be satisfied: (right hand side is zero)')
                sympy.pprint(Y)
                print('')
                print('Reduced row echelon form and indeces of the pivot columns:')
                sympy.pprint(rref)
                print(piv)
                print('')

            #a loop over all the pivots: it's the pivots that give interesting information
            for j in list(reversed(piv)):

                
                #find the row of pivot j
                found = False
                i = X.dim1**X.dim2-1
                while found == False:
                    if rref[i,j] == 1:
                        found = True
                    else:
                        i = i-1
                
                if debug:
                    print('')
                    print('considering pivot ', i,j)

                tmp = 0
                #now we just make use of the linear equation that holds for this pivot
                #keep in mind that the rows are in reversed order
                rev_inds = list(reversed(X.inds))
                for ll in range(j+1,X.dim1**X.dim2):
                    tmp = tmp - rref[i,ll]*X.x[rev_inds[ll]]
                X = X.subs(X.x[rev_inds[j]],tmp)

                if debug:
                    print('substituting ', end=' ')
                    sympy.pprint(X.x[rev_inds[j]])
                    print(' for ', end=' ')
                    sympy.pprint(tmp)
                    print('')

        elif algo_solve == 1:
            """
            We use the svd decomposition to find the nullspace, this is given by V2:
            rows of V2 are vectors which form the basis of the Y nullspace. This means that 
            any combination of these vectors is a solution of Yx = 0.

            Therefore any solution of Yx =0, must be written as:
            x = a_i * v_i,
            where v_i are the rows of V2. 
            By transforming V2 into the reduced row echelon form, we can then
            eliminate some variables from X. The information is extracted from columns of the V2_rref matrix
            (nor rows like in the case of Y_rref). The pivot rows simply tell us that a_i = x_i, the non-pivot
            columns then give the relation of the other x_i's in terms of the pivot x_i's.
            """

            if debug_time:
                ts0 = time.perf_counter()

            if opt.numX:
                U,S,V = svd(Y)
            else:
                U, S, V = svd(np.array(np.flip(Y, axis=1), dtype=float))
            if debug_time:
                ts1 = time.perf_counter()
                print('Time for svd: {}'.format(ts1-ts0))
            zero_singulars = [i for i,s in enumerate(S) if abs(s) < num_prec]

            #if there are no singular values, then the tesor has to be zero:
            #thus we don't have to do any substituting
            if len(zero_singulars) == 0:
                X = X.copy0()
            else:
                #V2 = sympy.zeros(len(zero_singulars),Y.shape[1])
                V2 = np.zeros((len(zero_singulars),Y.shape[1]))
                for i in range(len(zero_singulars)):
                    V2[i,:] = V[zero_singulars[i],:]
                if debug_Y:
                    print('Singular values: ',S)
                    print(V2)
                V2_rref,pivs = get_rref(V2,num_prec)
                if debug_Y:
                    print(V2_rref)
                if debug_time:
                    ts0 = time.perf_counter()
                    print('Time for rref: {}'.format(ts0-ts1))

                #This is a consistency check: the rows of V2 should be linearly indpenedent and so
                #there should be no zero rows in V2_rref
                if len(pivs) != len(zero_singulars):
                    Vn = np.array(V2.evalf(),dtype=float)
                    np.save('debug_V.npy',Vn)
                    print(pivs)
                    print(zero_singulars)
                    print([S[i] for i in zero_singulars])
                    for i in range(len(zero_singulars)):
                        for j in range(Y.shape[1]):
                            V2[i,j] = round(V2[i,j],3)
                            V2_rref[i,j] = round(V2_rref[i,j],3)

                    sympy.pprint(V2)
                    sympy.pprint(V2_rref)
                    raise Warning('Issue with rref of V2, results are likely to be wrong!!!')

                #This is another consistency check. Even after the rref, the rows of V2_rref must be
                #solutions of Yx = 0.
                if opt.numX:
                    residual = np.max(np.abs(Y @ V2_rref.T))
                else:
                    Yf = np.array(np.flip(Y, axis=1), dtype=float)
                    residual = np.max(np.abs(Yf @ V2_rref.T))
                if residual > num_prec:
                    raise Warning('Issue with rref of V2, results are likely to be wrong!!!')

                if not opt.numX:
                    ais = []
                    for i in range(len(zero_singulars)):
                        ais.append(X.x[X.inds[pivs[i]]])

                    for j in range(Y.shape[1]):
                        if j not in pivs:
                            tmp = 0
                            print_debug = False
                            for i in range(len(zero_singulars)):
                                coeff = round(V2_rref[i,j],opt.round_prec)
                                tmp += coeff * ais[i]
                                #tmp += V2_rref[i,j] * ais[i]
                                if abs(coeff) > 10 or (abs(coeff) < 0.1 and abs(coeff) > 1e-3):
                                    print('Warning: Large or small coefficient {}, this can signify error'.format(coeff))
                                    print_debug = True
                            if debug or print_debug:
                                print('Substituting {} -> {}'.format(X.x[X.inds[j]],tmp))
                            X = X.subs(X.x[X.inds[j]],tmp)
                else:
                    for j in range(Y.shape[1]):
                        if j not in pivs:
                            sub_vec = np.zeros(Y.shape[1])
                            for i in range(len(zero_singulars)):
                                sub_vec[pivs[i]] = V2_rref[i,j]
                            X.subs(j,sub_vec)

            if debug_time:
                ts1 = time.perf_counter()
                print('Time for subs: {}'.format(ts1-ts0))
        else:
            raise Exception('Unknown algo_solve')

        #if debug_time:
        #    t1 = time.perf_counter()
        #    print('Time for constructing tensor ', t1-t2)
        #    print('')


        if debug:
            print('Current form of the tensor:')
            X.pprint()
            print('')

    # NumTensor is not rounded here: its coefficients are recognised as exact numbers only at the
    # end (NumTensor.convert2tensor), rounding them after every step only accumulates errors.
    if opt.round_prec is not None and not isinstance(X, _NumTensor):
        X.round(opt.round_prec)
        
    if debug:
        print('Symmetrized tensor:')
        X.pprint()
        print('')
        print('======= End symmetrizing =======')

    return X

def even_odd(Xs):
    """Finds whether the first part of the response tensor is even or odd
    
    Args:
        op1,op2,op3: the operator types
        Returns: either ('even','odd') or ('odd','even')
    """
    if Xs[0].is_even() and not Xs[1].is_even():
        return('even','odd')
    elif not Xs[0].is_even() and Xs[1].is_even():
        return('odd','even')
    else:
        print(Xs[0].is_even(),Xs[1].is_even())
        raise Exception('Wrong transformation under time-reversal')


def symmetrize_res(symmetries,X,proj=-1,s_opt=None):

    syms_sel = []
    for sym in symmetries:
        
        if s_opt.debug:
            print('Symmetry:') 
            print(sym)
            print('')
            if proj != -1:
                print('Symmetry transforms the atom ', proj, ' into atom ', sym.permutations[proj])
                if  sym.permutations[proj] != proj:
                    print('Skipping symmetry')
                    print('')

        #if there is a projection set up we only consider symmetries that keep the atom invariant
        if proj == -1 :
            take_sym = True
        elif sym.permutations[proj] == proj:
            take_sym = True
        else:
            take_sym = False

        if take_sym:
            syms_sel.append(sym)

    def trans_func(X,sym,params):
        return X.transform(sym)
    trans_func.columns_func = trans_columns
    X = symmetr(syms_sel,X,trans_func,None,s_opt)

    return X

def symmetrize_same_op(X,s_opt=None):

    perm = {}
    for i in range(X.dim2):
        perm[i] = i
    perm[0] = 1
    perm[1] = 0
    perms=[perm] 

    def trans_func(X,perm,params):
        X_T = X.copy0()

        for ind in X:
            ind_T = [0]*len(ind)
            for i in range(len(ind)):
                ind_T[i] = ind[perm[i]]
            ind_T = tuple(ind_T)
            X_T[ind_T] = -X.T_comp * X[ind]

        ind_types = [0] * X.dim2
        for i in range(X.dim2):
            ind_types[i] = X.ind_types[perm[i]]
        X_T.ind_types = tuple(ind_types)

        for i in range(X.dim2):
            if X_T.ind_types[i] != X.ind_types[i]:
                X_T.reverse_index(i)

        return X_T

    trans_func.columns_func = trans_same_op_columns
    X = symmetr(perms,X,trans_func,None,s_opt)

    return X

def symmetrize_sym_inds(X,sym_inds,asym_inds,T_sym_inds,T_asym_inds,s_opt=None):

    def trans_func(X,perm,params):
        sign = params[0]
        T_trans = params[1]

        X_T = X.copy0()

        for ind in X:
            ind_T = [0]*len(ind)
            for i in range(len(ind)):
                ind_T[i] = ind[perm[i]]
            ind_T = tuple(ind_T)
            factor = sign
            if T_trans:
                factor *= X.T_comp
            X_T[ind_T] = factor * X[ind]

        ind_types = [0] * X.dim2
        for i in range(X.dim2):
            ind_types[i] = X.ind_types[perm[i]]
        X_T.ind_types = tuple(ind_types)

        for i in range(X.dim2):
            if X_T.ind_types[i] != X.ind_types[i]:
                X_T.reverse_index(i)

        return X_T

    trans_func.columns_func = trans_sym_inds_columns

    def get_perms(sym_inds):
        perms = []
        for si in sym_inds:
            perm = list(range(X.dim2))
            perm[si[0]] = si[1]
            perm[si[1]] = si[0]
            perms.append(perm)
        return perms

    if sym_inds is not None:
        perms_sym = get_perms(sym_inds)
        X = symmetr(perms_sym,X,trans_func,(1,False),s_opt)

    if asym_inds is not None:
        perms_asym = get_perms(asym_inds)
        X = symmetr(perms_asym,X,trans_func,(-1,False),s_opt)

    if T_sym_inds is not None:
        perms_Tsym = get_perms(T_sym_inds)
        X = symmetr(perms_Tsym,X,trans_func,(-1,True),s_opt)

    if T_asym_inds is not None:
        perms_Tasym = get_perms(T_asym_inds)
        X = symmetr(perms_Tasym,X,trans_func,(1,True),s_opt)

    return X

def symmetr_AB(syms,X,atom1,atom2,round_prec=None):
    """
    Tries to transform the tensor projected on one atom to a different atom

    Args:
        syms: The symmmetry operations. Format as outputted by read.py
        X: The input tensor.
        op1: The first operator.
        op2: The second operator.
        atom1: The atom on which X is projected.
        atom2: The atom on which X is transformed.
        T (Optional[matrix]): Coordinate transformation matrix. If it is set, the symmetry operations will be transformed by this matrix.
            Symmetry operations are given in basis A. T transforms from A to B, ie Tx_A = x_B.

    Returns:
        X_trans: The transformed tensor.
    """

    X_trans = []

    found = False
    for sym in syms:
        #there will usually be more symmetries that transform from atom1 to atom2, we need only one, as they all
        #give the same results
        if sym.permutations[atom1] == atom2 and not found:
            found = True
            for l in range(2):
                X_trans.append(X[l].transform(sym))

    if found:
        if round_prec is not None:
            for X in X_trans:
                # NumTensor is recognised (and rounded) only at the end, see NumTensor.convert2tensor
                if not isinstance(X, _NumTensor):
                    X.round(round_prec)
        return X_trans
    else:
        return None


# ===========================================================================
# Null-space solver working on an orthonormal basis of the solution space.
#
# symmetr_nullspace imposes the same constraints as symmetr, X = trans_func(X, sym, params),
# but instead of the N x N representation of NumTensor (N = dim1**dim2) it keeps a matrix
# B (N x r) whose orthonormal columns span the current solution space. For each constraint
# A it computes M = A B - B and replaces B by B V^T, where the rows of V span the null space
# of M (from an SVD, with the same criterion |s| < num_prec as symmetr). B stays orthonormal.
# Gaussian elimination (get_rref) is done only once, at the end, on the final basis. The
# free parameters are then the pivot components, as in symmetr.
#
# symmetr itself is unchanged; this is a separate function.
# ===========================================================================


def nullspace_update(B, B_t, num_prec):
    """Restricts the span of the orthonormal columns of B to the vectors invariant under the
    linear map A whose images of the columns of B are the columns of B_t (B_t = A B).

    Returns the new orthonormal basis B V^T, where the rows of V span the null space of
    A B - B. Since B has at most as many columns as rows, the reduced SVD gives the full V.
    """
    if B.shape[1] == 0:
        return B
    _, S, Vh = svd(B_t - B, full_matrices=False)
    null = Vh[np.abs(S) < num_prec, :]
    return B @ null.T


def permutation_basis(X, perms):
    """Orthonormal basis of the tensors that satisfy X[ind_p] = sign * X[ind] for pure index
    permutations, with ind_p[perm[i]] = ind[i].

    Such constraints (e.g. symmetric or antisymmetric indices of the same type, or
    permutations of slots carrying the same atomic site) need no SVD: the index tuples split
    into classes under the permutations, and every class gives one basis vector (with the
    relative signs), or none if the signs within the class are inconsistent.

    Args:
        X: NumTensor (only its shape is used)
        perms: list of (perm, sign)
    Returns:
        numpy array (N, r)
    """
    inds = X.inds
    row = {ind: i for i, ind in enumerate(inds)}
    N = len(inds)
    cls = [-1] * N
    sgn = [0.] * N
    columns = []
    for start in range(N):
        if cls[start] != -1:
            continue
        members = {start: 1.}
        queue = [start]
        consistent = True
        while queue:
            i = queue.pop()
            ind = inds[i]
            for perm, sign in perms:
                ind_p = [0] * len(ind)
                for a, b in enumerate(ind):
                    ind_p[perm[a]] = b
                j = row[tuple(ind_p)]
                s = sign * members[i]
                if j in members:
                    if abs(members[j] - s) > 1e-12:
                        consistent = False
                else:
                    members[j] = s
                    queue.append(j)
        for i in members:
            cls[i] = len(columns)
        if consistent:
            columns.append(members)
        else:
            columns.append(None)
    cols = [c for c in columns if c is not None]
    B = np.zeros((N, len(cols)))
    for c, members in enumerate(cols):
        norm = np.sqrt(len(members))
        for i, s in members.items():
            B[i, c] = s / norm
    return B


def basis_to_rref(B, num_prec):
    """Free-parameter form of the space spanned by the columns of B.

    Returns (C, pivs): component i is sum_j C[i, j] x_{pivs[j]}, where the free parameters
    are the pivot components of the reduced row echelon form of B^T (as in symmetr). C is not
    rounded; the coefficients are recognised as exact numbers only for the output.
    """
    if B.shape[1] == 0:
        return np.zeros((B.shape[0], 0)), []
    if num_prec is None:
        num_prec = 1e-10
    V2_rref, pivs = get_rref(np.ascontiguousarray(B.T), num_prec)
    if len(pivs) != B.shape[1]:
        raise Warning('Issue with rref of the solution space, results are likely to be wrong!!!')
    C = np.ascontiguousarray(V2_rref.T)
    return C, list(pivs)


def rref_to_numtensor(X, C, pivs):
    """NumTensor in the form returned by symmetr (column p = coefficients of x_p)."""
    out = X.copy0()
    out.t = np.zeros((len(X.inds), len(X.inds)))
    for j, p in enumerate(pivs):
        out.t[:, p] = C[:, j]
    return out


def numtensor_basis(X):
    """Orthonormal basis of the column space of X.t."""
    U, S, _ = svd(X.t, full_matrices=False)
    return U[:, S > 1e-10]


def symmetr_nullspace(syms, X, trans_func, params, opt=None, B0=None, return_basis=False):
    """Symmetrizes a NumTensor; same constraints and same output form as symmetr.

    Args:
        syms: list of symmetry operations (or any objects understood by trans_func)
        X (NumTensor): the tensor; gives the shape and transformation rules and, if B0 is
            not given, the starting space (the column space of X.t)
        trans_func: X_trans = trans_func(X_b, sym, params), where X_b is a NumTensor whose t
            has the basis vectors as columns (shape (N, r)). It must transform every column
            (see tensors.transform_columns, permute_inds_columns), or return None to skip sym.
        params: passed to trans_func
        opt (SymmetrOpt): num_prec and debug_time are used
        B0 (array, optional): orthonormal starting basis (N, r0), e.g. from permutation_basis
        return_basis (bool): if True, return the orthonormal basis of the solution space
            (N, r) instead of a NumTensor; this can be passed as B0 to a further call.
    Returns:
        NumTensor in the same form as returned by symmetr, or the basis.
    """
    if opt is None:
        opt = SymmetrOpt()
    if not isinstance(X, _NumTensor):
        raise TypeError('symmetr_nullspace works with NumTensor only')
    num_prec = opt.num_prec if opt.num_prec is not None else 1e-10
    if B0 is not None:
        B = B0
    elif X.t.shape[0] == X.t.shape[1] and np.array_equal(X.t, np.eye(X.t.shape[0])):
        B = np.eye(X.t.shape[0])  # unconstrained tensor, e.g. NumTensor('s', ...)
    else:
        B = numtensor_basis(X)
    t0 = time.perf_counter()
    for sym in syms:
        if B.shape[1] == 0:
            break
        X_t = trans_func(with_columns(X, B), sym, params)
        if X_t is None:
            continue
        B = nullspace_update(B, X_t.t, num_prec)
    if opt.debug_time:
        print('symmetr_nullspace: {} constraints, {} free parameters, {:.2f} s'.format(
            len(syms), B.shape[1], time.perf_counter() - t0))
    if return_basis:
        return B
    C, pivs = basis_to_rref(B, num_prec)
    return rref_to_numtensor(X, C, pivs)


def trans_columns(X, sym, params):
    """trans_func for symmetr_nullspace equivalent to the one in symmetrize_res."""
    return transform_columns(X, sym)


def trans_same_op_columns(X, perm, params):
    """trans_func for symmetr_nullspace equivalent to the one in symmetrize_same_op."""
    return permute_inds_columns(X, perm, -X.T_comp)


def trans_sym_inds_columns(X, perm, params):
    """trans_func for symmetr_nullspace equivalent to the one in symmetrize_sym_inds."""
    sign, T_trans = params
    factor = sign * (X.T_comp if T_trans else 1)
    return permute_inds_columns(X, perm, factor)


def same_op_perms(X):
    """The permutation used by symmetrize_same_op."""
    perm = list(range(X.dim2))
    perm[0], perm[1] = 1, 0
    return [perm]


def sym_inds_constraints(X, sym_inds, asym_inds, T_sym_inds, T_asym_inds):
    """The (perms, params) pairs used by symmetrize_sym_inds, for trans_sym_inds_columns."""
    def get_perms(inds):
        perms = []
        for si in inds:
            perm = list(range(X.dim2))
            perm[si[0]] = si[1]
            perm[si[1]] = si[0]
            perms.append(perm)
        return perms
    out = []
    for inds, params in [(sym_inds, (1, False)), (asym_inds, (-1, False)),
                         (T_sym_inds, (-1, True)), (T_asym_inds, (1, True))]:
        if inds is not None:
            out.append((get_perms(inds), params))
    return out
