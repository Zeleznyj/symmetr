from __future__ import print_function
from __future__ import absolute_import
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
from builtins import str
from builtins import range
import re
import sys
import os
import time
from collections import defaultdict
from itertools import combinations

from . import symmetrize
from . import symmetrize_exp as st
from . import fslib
from . import find_eq
from . import symT
from . import mham
from . import groups
from .tensors import Tensor,matrix,NumTensor,var_name
from . import symmetry
from . import expansion
from .input import InputError

import sympy
from sympy import sympify as spf

__all__ = ['def_symmetr_opt', 'sym_res_nonexp', 'sym_res_exp', 'sym_res_exp_sublat', 'sym_res', 'sym_mham']

#this finds the location of the main.py file and ads this location to the path where modules are searched
#this way the modules have to be present only in the install directory and not in the run directory
dirname, filename = os.path.split(os.path.abspath(__file__))
sys.path.append(str(dirname))

def def_symmetr_opt(opt):
    s_opt = symmetrize.SymmetrOpt(num_prec=opt['num_prec'],
                                   debug=opt['debug_sym'],
                                   debug_time=opt['debug_time'],
                                   debug_Y=opt['debug_symY'],
                                   round_prec=opt['round_prec'],
                                   numX=opt['numX'],
                                   legacy=opt.args.get('legacy_solver', False),
                                   num_warn_prec=opt.args.get('num_warn_prec', None))
    return s_opt

def _recognize(X, opt):
    """NumTensor -> Tensor with the coefficients recognised as exact numbers. This is the only
    place where the coefficients are rounded in the numerical mode (see NumTensor.convert2tensor)."""
    return X.convert2tensor(opt['num_prec'], round_prec=opt['round_prec'],
                            warn_prec=opt.args.get('num_warn_prec', None))

def get_tensor_class(opt):
    if opt['numX']:
        return NumTensor
    else:
        return Tensor

def reorder_configuration(C,C2):
    C2_new = find_eq.confs()
    for conf in C.confs:
        for conf2 in C2.confs:
            same = True
            for mi in C.confs[conf]:
                dif = C.confs[conf][mi] - C2.confs[conf2][mi]
                for i in range(3):
                    if dif[i].round(4) != 0:
                        same = False
            if same:
                C2_new.add(C.confs[conf],C2.Xs[conf2])
    return C2_new

def find_equivalent_pairs(ops,index_shift=0):

    # Group indices by string value
    groups = defaultdict(list)
    for i, s in enumerate(ops):
        groups[s].append(i)

    # Create all index pairs inside each group
    result = []
    for indices in groups.values():
        if len(indices) > 1:
            # Take all 2-combinations of indices
            for i, j in combinations(indices, 2):
                result.append((i+index_shift,j+index_shift))

    # Join with ":" for final string
    return result

def determine_sym_inds(opt):
    if any(x is not None for x in [opt['sym_inds'], opt['asym_inds'], opt['T_sym_inds'], opt['T_asym_inds']]):
        symmetrize_sym_inds = True
        sym_inds = opt['sym_inds']
        asym_inds = opt['asym_inds']
        T_sym_inds = opt['T_sym_inds']
        T_asym_inds = opt['T_asym_inds']
    else:

        asym_inds = None
        T_sym_inds = None
        T_asym_inds = None

        ops1 = opt['op_types'][:opt['op_lengths'][0]]
        ops2 = opt['op_types'][-opt['op_lengths'][1]:]
        sym_inds1 = find_equivalent_pairs(ops1)
        sym_inds2 = find_equivalent_pairs(ops2,index_shift=len(ops1))

        if len(sym_inds1) > 0 or len(sym_inds2) > 0:
            symmetrize_sym_inds = True
            sym_inds = sym_inds1 + sym_inds2
            sym_inds_out = [(x[0]+1,x[1]+1) for x in sym_inds]
            print('Symmetrizing indices: {}.'.format(sym_inds_out))
        else:
            symmetrize_sym_inds = False
            sym_inds = None
    return symmetrize_sym_inds, sym_inds, asym_inds, T_sym_inds, T_asym_inds

def sym_res_nonexp(opt,printit=False):

    #the symmetry operations given in the basis used by findsym
    if opt['noso']:
        syms = symT.get_syms_noso(opt)
    else:
        syms = symT.get_syms(opt)

    #transformation matrix from the basis used by findsym to the user defined basis
    T = symT.get_T(opt)
    if opt['num_prec'] is not None:
        T = sympy.N(T)
    #if transform_result is not set we transform the symmetries
    if not opt['transform_result']:
        for sym in syms:
            sym.convert(T,in_place=True)

    op_contravar = (1,)*opt['op_lengths'][0] + (-1,)*opt['op_lengths'][1]

    op_types = opt['op_types']
    TensorClass = get_tensor_class(opt)
    X1 = TensorClass('s', 3, len(op_types), ind_types=op_contravar)

    if opt['T_permute_inds']:
        permutation = {}
        for i in range(X1.dim2):
            permutation[i] = i
        for inds in opt['T_permute_inds']:
            permutation[inds[0]] = inds[1]
            permutation[inds[1]] = inds[0]
    else:
        permutation = None

    X1.def_trans(ind_trans=op_types, T_comp=-1, permute_inds = permutation)

    X2 = TensorClass('s', 3, len(op_types), ind_types=op_contravar)
    X2.def_trans(ind_trans=op_types, T_comp=1 ,permute_inds = permutation)

    if permutation is not None:
        permutation
    eo = symmetrize.even_odd([X1,X2])

    same_op_sym = False
    if opt['same_op_sym']:
        same_op_sym = determine_onsager(opt['op_types'], opt['op_lengths'])
        if same_op_sym:
            print('Applying Onsager relations.')
    symmetrize_sym_inds, sym_inds, asym_inds, T_sym_inds, T_asym_inds = determine_sym_inds(opt)

    if same_op_sym or symmetrize_sym_inds:
        #the metric is for the findsym basis
        G = symT.get_metric(opt,debug=False)
        if opt['num_prec'] is not None:
            G = sympy.N(G)
        if not opt['transform_result']:
            G = T * G * T.T

        X1.def_metric(G)
        X2.def_metric(G)

    s_opt = def_symmetr_opt(opt)

    Xs = []
    Xs.append(symmetrize.symmetrize_res(syms,X1,opt['atom'],s_opt))
    Xs.append(symmetrize.symmetrize_res(syms,X2,opt['atom'],s_opt))

    if same_op_sym:
        for i in range(2):
            Xs[i] = symmetrize.symmetrize_same_op(Xs[i],s_opt)
    
    if symmetrize_sym_inds:
        for i in range(2):
            Xs[i] = symmetrize.symmetrize_sym_inds(Xs[i],sym_inds,asym_inds,T_sym_inds,T_asym_inds,s_opt)

    if opt['atom2'] != -1:
        Xs_2 = symmetrize.symmetr_AB(syms,Xs,opt['atom'],opt['atom2'],round_prec=opt['round_prec'])
        if Xs_2 is None:
            raise Exception('Did not find symmetry connecting the two atoms!')

    #if transform result is set we convert the symmetrized tensor
    if opt['transform_result']:
        for i in range(2):
            Xs[i].convert(T)
        if opt['atom2'] != -1:
            for i in range(2):
                Xs_2[i].convert(T)


    if opt['numX']:
        for i in range(2):
            Xs[i] = _recognize(Xs[i], opt)
        if opt['atom2'] != -1:
            for i in range(2):
                Xs_2[i] = _recognize(Xs_2[i], opt)

    if printit:
        print('{0} part of the response tensor:'.format(eo[0]))
        Xs[0].pprint(print_format=opt['print_format'])
        if opt['latex']:
            Xs[0].pprint(print_format=opt['print_format'],latex=True)
        print('{0} part of the response tensor:'.format(eo[1]))
        Xs[1].pprint(print_format=opt['print_format'])
        if opt['latex']:
            Xs[1].pprint(print_format=opt['print_format'],latex=True)

        
        if opt['atom2'] != -1:
            if Xs_2 is None:
                print('no relation with atom %s found' % opt['atom2'])
            else:
                print('First part of the response tensor, atom %s' % (opt['atom2']))
                Xs_2[0].pprint(print_format=opt['print_format'])
                if opt['latex']:
                    Xs_2[0].pprint(print_format=opt['print_format'],latex=True)
                print('Second part of the response tensor, atom %s' % (opt['atom2']))
                Xs_2[1].pprint(print_format=opt['print_format'])
                if opt['latex']:
                    Xs_2[1].pprint(print_format=opt['print_format'],latex=True)
                print('')
    
    if opt['equiv']:

        mags = symT.get_mags(opt['inp']) #magnetic moments 
        syms_nm = symT.get_syms_nonmag(opt) #the symmetry operations for nonmagnetic system

        Tm = symT.get_Tm(opt['inp']) #transformation matrix from the input basis to the basis used by findsym
        #transformation matrix form the input basis to the basis used by findsym for nonmagnetic system 
        Tnm = symT.get_Tm(opt['inp'],nonmag=True) 

        #magnetic moments are in the input basis, we need to convert them to the user selected basis
        #First convert to the magnetic findsym basis and from that to the user selected one.
        mags = symT.convert_vecs(mags,T*Tm.inv())
        #The symmetry operations are in the findsym uses for nonmagnetic input. We first transform to the input
        #basis, then to the magnetic findsym basis and then to the user chosen one.
        T2 = T*Tm.inv()*Tnm
        for sym in syms_nm:
            sym.convert(T2,in_place=True)

        C = find_eq.find_equiv(Xs,mags,syms_nm,opt['atom'],debug=opt['debug_equiv'],round_prec=opt['round_prec'])
        if opt['atom2'] != -1:
            C2 = find_eq.find_equiv(Xs_2,mags,syms_nm,opt['atom2'],debug=opt['debug_equiv'],round_prec=opt['round_prec'])
            #The order of the magnetic configurations in C2 can be different than in C, so we reorder them
            C2 = reorder_configuration(C,C2)
        if printit:
            print('')
            print('Equivalent configurations:')
            C.pprint(print_format=opt['print_format'])
            if opt['atom2'] != -1:
                print('Equivalent configurations for atom 2')
                C2.pprint(print_format=opt['print_format'])
    
    if opt['atom2'] == -1:
        if opt['equiv']:
            return Xs,C
        else:
            return Xs
    else:
        if opt['equiv']:
            return Xs,C,Xs_2,C2
        else:
            return Xs,Xs_2

def sym_res_exp(opt,printit=False):
    """
    Finds the tensor describing expansion term of linear response in the direction of magnetization.

    Args:
        opt (class options): stores all the input arguments. Only some are used here.
        printit (optional[boolean]): if true this prints the output
    """

    if opt['group']:
        print('!!!The input group must be one of the nonmagnetic point groups, otherwise the ouput will be wrong.!!!') 
        syms_nm = symT.get_syms(opt)
        T = symT.get_T(opt)
        mags = []
    else:
        T = symT.get_T(opt,nonmag=True)
        syms_nm = symT.get_syms_nonmag(opt)
        mags = symT.get_mags(opt['inp'])

    if not opt['transform_result']:
        for sym in syms_nm:
            sym.convert(T,in_place=True)
        mags = symT.convert_vecs(mags,T)

    syms_L = st.def_syms_L(mags,syms_nm,debug=False)

    op_contravar = (1,)*opt['op_lengths'][0] + (-1,)*opt['op_lengths'][1] + (-1,) * opt['exp']
    op_types = opt['op_types'] + ['N'] * opt['exp']
    TensorClass = get_tensor_class(opt)
    X = TensorClass('s', 3, len(op_types), ind_types=op_contravar)
    X.def_trans(ind_trans=op_types,T_comp=1)
    T_inv = symmetry.create_T()
    T_inv.def_custom_R('N',T_inv.Rs)
    if not X.is_even(T_inv):
        X.def_trans(ind_trans=op_types,T_comp=-1)
    s_opt = def_symmetr_opt(opt)

    symmetrize_sym_inds, sym_inds, asym_inds, T_sym_inds, T_asym_inds = determine_sym_inds(opt)

    same_op_sym = False
    if opt['same_op_sym']:
        same_op_sym = determine_onsager(opt['op_types'], opt['op_lengths'])
        if same_op_sym:
            print('Applying Onsager relations.')

    if same_op_sym or symmetrize_sym_inds:
        #the metric is for the findsym basis
        G = symT.get_metric(opt,False,nonmag=True)
        if opt['num_prec'] is not None:
            G = sympy.N(G)
        if not opt['transform_result']:
            G = T * G * T.T

        X.def_metric(G)

    X = symmetrize.symmetrize_res(syms_L,X,opt['atom'],s_opt)

    if symmetrize_sym_inds:
        X = symmetrize.symmetrize_sym_inds(X,sym_inds,asym_inds,T_sym_inds,T_asym_inds,s_opt)

    if same_op_sym:
        X = symmetrize.symmetrize_same_op(X,s_opt)

    if opt['atom2'] != -1:
        X_2 = None
        for sym in syms_L:
            if sym.permutations[opt['atom']] == opt['atom2']:
                X_2 = X.transform(sym)
                # NumTensor is recognised (and rounded) only at the end, see _recognize
                if opt['round_prec'] is not None and not opt['numX']:
                    X_2.round(opt['round_prec'])
                break
        if X_2 is None:
            raise Exception('Did not find symmetry connecting the two atoms!')

    if opt['transform_result']:
        X.convert(T)
        if opt['atom2'] != -1:
            X_2.convert(T)

    n_op = opt['op_lengths'][0] + opt['op_lengths'][1]
    if opt['numX']:
        t1 = time.perf_counter()
        X = _recognize(X, opt)
        t2 = time.perf_counter()
        if opt['atom2'] != -1:
            X_2 = _recognize(X_2, opt)
    Xm = st.sub_m(X,n_op)
    if opt['atom2'] != -1:
        Xm_2 = st.sub_m(X_2,n_op)

    if printit:
        Xm.pprint()
        if opt['latex']:
            Xm.pprint(latex=True,no_newline=no_newline)
        if opt['atom2'] != -1:
            print('Response tensor for atom %s' % opt['atom2'])
            Xm_2.pprint()
            if opt['latex']:
                Xm_2.pprint(latex=True,no_newline=no_newline)

    if opt['atom2'] != -1:
        return Xm, Xm_2
    return Xm

def get_magnetic_sites(mags, prec=1e-5):
    """1-based indices of the atoms with a nonzero moment in the input."""
    return [i + 1 for i, mag in enumerate(mags) if mag.norm() > prec]

def check_magnetic_sites(sites, syms):
    """Checks pitfall P3: every magnetic site has an image under every operation and the
    set of magnetic sites is closed under the group."""
    site_set = set(sites)
    for sym in syms:
        if sym.permutations is None:
            raise InputError('The symmetry operations carry no atom permutations, '
                             'the sublattice-resolved expansion needs a findsym input.')
        for s in sites:
            if s not in sym.permutations:
                raise InputError('Magnetic atom {} has no image under a symmetry operation.'.format(s))
            if sym.permutations[s] not in site_set:
                raise InputError(
                    'Atom {} is magnetic but its symmetry-equivalent atom {} is not. Mark all atoms of a '
                    'Wyckoff orbit as magnetic (only the presence of a moment matters, not its direction).'.format(
                        s, sym.permutations[s]))

def _check_translations(opt, syms, sites):
    """Pitfall P4. If the input cell is larger than the cell findsym uses, the pure lattice
    translations that permute the magnetic sites have to be among the operations
    (symT._expand_perms adds them). Warn if a magnetic site is not reached from its
    translated copies, which would mean the result is more general than it should be."""
    lines = fslib.run_fs_nonmag(opt['inp'])
    n_input = fslib.r_n_atoms(lines)
    if n_input is None:
        return
    syms_fs = fslib.r_sym(lines)
    if len(syms_fs) == 0:
        return
    perms0 = symmetry.findsym2sym(syms_fs[0]).permutations
    n_conv = len(perms0) if perms0 is not None else None
    if n_conv is not None and n_input > n_conv:
        n_trans = sum(1 for sym in syms if (not sym.has_T) and sym.R == sympy.eye(3)
                      and any(sym.permutations[s] != s for s in sites))
        if n_trans == 0:
            print('WARNING: the input cell has more atoms than the findsym cell, but no pure translation '
                  'permuting the magnetic sites was found. The result may be more general than allowed '
                  'by symmetry.')
        else:
            print('Input cell is a supercell: using {} pure lattice translation(s) permuting the '
                  'magnetic sites.'.format(n_trans))

def _cart_to_sym_basis(opt, T):
    """Matrix C with x_B = C x_cart, where B is the basis of the symmetry operations used
    in sym_res_exp_sublat: the output basis (via T), or the findsym basis with
    --transform-result. Returns None when B is Cartesian (C = 1), so that the spin
    rotations stay exact."""
    if opt['basis'] == 'cart' and not opt['transform_result']:
        return None
    basis = opt['basis']
    opt['basis'] = 'cart'
    try:
        T_cart = symT.get_T(opt, nonmag=True)
    finally:
        opt['basis'] = basis
    B = sympy.eye(3) if opt['transform_result'] else T
    C = sympy.simplify(B * T_cart.inv())
    if C == sympy.eye(3):
        return None
    if opt['num_prec'] is not None:
        C = sympy.N(C)
    return C

def _rename_free_params(Xb, X_ref, name):
    """Renames the symbols X_ref.x[ind] (default name x) in Xb to name + index."""
    sub = {X_ref.x[ind]: sympy.Symbol(var_name(name, ind, X_ref.dim1)) for ind in X_ref}
    out = Xb.copy()
    for ind in out:
        if isinstance(out[ind], sympy.Basic):
            out[ind] = out[ind].xreplace(sub)
    return out

def sym_res_exp_sublat(opt, printit=False, include_T=None):
    """Sublattice-resolved expansion of a response tensor (--exp k --exp-sublat).

    Expands the response tensor in the order-k products of the moments of all magnetic
    atoms of the input. See symmetr.expansion for the method.

    Args:
        opt (class options): the input options
        printit (optional[boolean]): if true this prints the output
        include_T (optional[boolean]): if true, the time-reversed operations of the
            nonmagnetic group are used as well. With the chosen T_comp convention they give
            no new constraints, so by default they are dropped. Defaults to whether
            'exp_sublat_T' is in --debug.

    Returns:
        expansion.SublatExpansion, or a pair (result for atom -p, result for atom -p2) if -p2
        is set
    """
    if opt['inp'] is None:
        raise InputError('--exp-sublat requires a findsym input file.')
    if include_T is None:
        include_T = 'exp_sublat_T' in opt['debug']

    k = opt['exp']
    T = symT.get_T(opt, nonmag=True)

    # P1: orbits and stabilizers are computed from the full list of operations, so the
    # reduction to generators is switched off when the operations are read
    simplify_syms = opt['simplify_syms']
    opt['simplify_syms'] = False
    try:
        syms_all = symT.get_syms_nonmag(opt)
    finally:
        opt['simplify_syms'] = simplify_syms
    if opt['remove_P'] or opt['remove_T']:
        print('WARNING: --remove-P and --remove-T are ignored with --exp-sublat.')

    mags = symT.get_mags(opt['inp'])
    sites = get_magnetic_sites(mags)
    if len(sites) == 0:
        raise InputError('--exp-sublat: the input has no magnetic atoms (all moments are zero). '
                         'Give a nonzero moment to every atom that should be an expansion variable.')

    check_magnetic_sites(sites, syms_all)
    _check_translations(opt, syms_all, sites)

    if not opt['transform_result']:
        for sym in syms_all:
            sym.convert(T, in_place=True)

    # P8: with the T_comp convention below, g and gT give the same constraints
    if include_T:
        syms = syms_all
    else:
        syms = [sym for sym in syms_all if not sym.has_T]

    # no spin-orbit coupling: G_spatial x SO(3)_spin
    # (the spin rotations fix every atom, so they survive the projection below)
    if opt['noso']:
        syms = expansion.noso_group(syms, C=_cart_to_sym_basis(opt, T))
        print('No spin-orbit coupling: spatial operations act trivially on spin; '
              'invariance under global SO(3) spin rotations is imposed.')

    # -p2: an operation mapping the projected atom to the second one; the blocks for the
    # second atom are X2^(sorted(pi_g S)) = canon(g . X^(S)), as in sym_res_exp
    sym2 = None
    if opt['atom2'] != -1:
        for sym in syms:
            if sym.permutations.get(opt['atom']) == opt['atom2']:
                sym2 = sym
                break
        if sym2 is None:
            raise Exception('Did not find symmetry connecting the two atoms!')

    # projection: only operations that keep the atom in place
    if opt['atom'] != -1:
        syms = [sym for sym in syms if sym.permutations[opt['atom']] == opt['atom']]

    n_op = opt['op_lengths'][0] + opt['op_lengths'][1]
    op_contravar = (1,)*opt['op_lengths'][0] + (-1,)*opt['op_lengths'][1] + (-1,) * k
    op_types = opt['op_types'] + ['s'] * k
    TensorClass = get_tensor_class(opt)

    # T_comp such that pure T acts trivially on the block
    T_comp = 1
    T_op = symmetry.create_T()
    for i, t in enumerate(op_types):
        R = T_op.get_R(t)
        if R == -sympy.eye(3):
            T_comp *= -1
        elif R != sympy.eye(3):
            raise Exception('Unexpected time-reversal transformation for index type {}'.format(t))

    s_opt = def_symmetr_opt(opt)

    same_op_sym = False
    if opt['same_op_sym']:
        same_op_sym = determine_onsager(opt['op_types'], opt['op_lengths'])
        if same_op_sym:
            print('Applying Onsager relations.')
    symmetrize_sym_inds, sym_inds, asym_inds, T_sym_inds, T_asym_inds = determine_sym_inds(opt)

    G = None
    if same_op_sym or symmetrize_sym_inds:
        G = symT.get_metric(opt, False, nonmag=True)
        if opt['num_prec'] is not None:
            G = sympy.N(G)
        if not opt['transform_result']:
            G = T * G * T.T

    multisets = expansion.site_multisets(sites, k)
    orbs = expansion.orbits(multisets, syms)
    print('Sublattice-resolved expansion of order {} in the moments of atoms {}: '
          '{} block(s) in {} orbit(s).'.format(k, sites, len(multisets), len(orbs)))

    blocks = {}
    blocks2 = {}
    for io, (S0, members) in enumerate(orbs):
        if opt['debug_time']:
            t0 = time.perf_counter()
        stab = expansion.stabilizer(S0, syms)
        if opt['generators'] and len(stab) > 1:
            _, stab = symT.simplify_symmetry_operations(stab, generators=True)
        par_name = 'x{}_'.format(io + 1)
        # the default numerical path never uses the components of X, only its shape and
        # transformation rules, so it is created as a zero tensor (no N x N identity)
        fast_num = opt['numX'] and not s_opt.legacy
        X = TensorClass(0 if fast_num else 's', 3, len(op_types), ind_types=op_contravar)
        X.def_trans(ind_trans=op_types, T_comp=T_comp)
        if G is not None:
            X.def_metric(G)
        sym_inds_all = (sym_inds, asym_inds, T_sym_inds, T_asym_inds) if symmetrize_sym_inds else None
        if fast_num:
            orbit_blocks = expansion.sublat_blocks_num(
                S0, members, stab, X, s_opt, onsager=same_op_sym, n_op=n_op, sym_inds=sym_inds_all,
                T=T if opt['transform_result'] else None, name=par_name, sym2=sym2)
            if sym2 is not None:
                orbit_blocks, orbit_blocks2 = orbit_blocks
                blocks2.update(orbit_blocks2)
            blocks.update(orbit_blocks)
        else:
            X0 = expansion.symmetrize_block(S0, stab, X, s_opt, onsager=same_op_sym, n_op=n_op,
                                            sym_inds=sym_inds_all)
            orbit_blocks = expansion.generate_orbit(X0, S0, members, n_op)

            def finish(Xb):
                if opt['transform_result']:
                    Xb = expansion.convert_tensor(Xb, T)
                if opt['numX']:
                    # NumTensor.copy0 does not keep the name
                    Xb.name = par_name
                    return _recognize(Xb, opt)
                # generated blocks carry float noise from the transformation (as in -p2)
                if opt['round_prec'] is not None:
                    Xb.round(opt['round_prec'])
                # symbolic mode: symmetrization relies on the default name 'x', rename afterwards
                return _rename_free_params(Xb, X, par_name)

            for S, Xb in orbit_blocks.items():
                if sym2 is not None:
                    S2, Xb2 = expansion.transform_block(Xb, sym2, S, n_op)
                    blocks2[S2] = finish(Xb2)
                blocks[S] = finish(Xb)
        if opt['debug_time']:
            print('Orbit {} ({} blocks, stabilizer of {} operations): {:.1f} s'.format(
                S0, len(members), len(stab), time.perf_counter() - t0))

    orbits_out = [(S0, sorted(members)) for S0, members in orbs]
    res = expansion.SublatExpansion(blocks, sites, k, n_op, orbits=orbits_out, op_types=opt['op_types'])
    if sym2 is not None:
        res_2 = expansion.SublatExpansion(blocks2, sites, k, n_op,
                                          orbits=expansion.map_orbits(orbits_out, sym2),
                                          op_types=opt['op_types'])
    if printit:
        res.pprint()
        if opt['latex']:
            res.pprint(latex=True)
        if sym2 is not None:
            print('')
            print('Response tensor for atom %s' % opt['atom2'])
            res_2.pprint()
            if opt['latex']:
                res_2.pprint(latex=True)
    if sym2 is not None:
        return res, res_2
    return res

def sym_res(opt,printit=False):
    """A wrapper function that returns the appropriate response tensor based on the input options.

    Args:
        opt (class options): stores all the input arguments. Only some are used here.
        printit (optional[boolean]): if true this prints the output
    """
    if printit and opt['group'] is not None:
        group_name,group_num = groups.find_group(opt['group'])
        print('group name: ', group_name, 'group number: ', group_num)
    if opt['exp'] == -1:
        return sym_res_nonexp(opt,printit=printit)
    elif opt.args.get('exp_sublat', False):
        return sym_res_exp_sublat(opt,printit=printit)
    else:
        return sym_res_exp(opt,printit=printit)

def sym_mham(opt,printit=False):
    T = symT.get_T(opt,nonmag=True)
    syms = symT.get_syms_nonmag(opt)

    if not opt['transform_result']:
        for sym in syms:
            sym.convert(T,in_place=True)

    s_opt = def_symmetr_opt(opt)
    H = mham.sym_mag_ham(opt['sites'],syms,None,s_opt)

    if opt['transform_result']:
        #H = mham.convert_mag_ham(H,T)
        H.convert(T)

    if opt['equiv']:
        print("WARNING!!! The equivalent sites feature is not fully implemented. When determining the equivalent sites"
              "the program does not take into account the unit cell of the atom. This means the result can be incomplete"
              "or even wrong.\n")
        H_E = mham.equiv(H,opt['sites'],syms,T)

    if printit:
        if H.dim2 == 2:
            print('Hamiltonian term in matrix form:')
            H.pprint(latex=opt['latex'])
            print('')
        mham.print_Ham(H,opt['sites'],latex=opt['latex'])
        if opt['equiv']:
            print('')
            print('Hamiltonian terms for all equivalent combinations of sites:')
            for sites in H_E:
                print(str(sites)+':')
                mham.print_Ham(H_E[sites],sites,latex=opt['latex'])
                print('')
    if not opt['equiv']:
        return H
    else:
        return H,H_E

def determine_onsager(op_types,op_lengths):
    if op_lengths[0] == 1 and op_lengths[1] == 1:
        if op_types[0] == 'j' and (op_types[1] in ['E','V']):
            return True
        if op_types[1] == 'j' and (op_types[0] in ['E','V']):
            return True
        if op_types[0] == 'jq' and op_types[1] == 'gT':
            return True
        if op_types[1] == 'jq' and op_types[0] == 'gT':
            return True
    return False


