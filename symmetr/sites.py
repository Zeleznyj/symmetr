# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
"""
Helpers for tensors whose indices (slots) are attached to atomic sites.

Shared by the magnetic Hamiltonian (mham) and the sublattice-resolved
expansions (expansion). These are pure relabelling operations on slots.
"""

__all__ = ['find_perms', 'sort_perm', 'permute_ham_slots']


def find_perms(sites):
    """Find permutations of identical atomic sites.

    The Hamiltonian must be invariant under interchanging atomic sites if
    they are the same. This function takes the list of sites and returns
    such permutations.
    Args:
        sites (list): list of atomic sites
    Returns:
        perms : list of permutations
    """
    perms = []
    sites_un = set(sites)
    pos_s = {}
    for s in sites_un:
        pos_s[s] = [j for j,x in enumerate(sites) if x==s]
        if len(pos_s[s]) > 1:
            for i,x in enumerate(pos_s[s]):
                for j in range(1,len(pos_s[s])):
                    if x != pos_s[s][j]:
                        perms.append((x,pos_s[s][j]))
    return perms


def sort_perm(sites):
    """Permutation that brings a list of sites into sorted order.

    Returns perm such that perm[i] is the new position of the slot currently
    at position i. This is the same convention used by perm_ind inside
    trans_mag_ham, i.e. ind_p[perm[i]] = ind[i].

    The sort is stable, so slots carrying identical sites keep their relative
    order. For a tensor already symmetrized over those slots the choice is
    immaterial, but stability keeps the behaviour reproducible.

    Args:
        sites (list): list of atomic sites (as returned by trans_sites)
    Returns:
        perm (list): the permutation
    """

    order = sorted(list(range(len(sites))), key=lambda i: sites[i])
    perm = [0] * len(sites)
    for new_pos, old_pos in enumerate(order):
        perm[old_pos] = new_pos

    return perm


def permute_ham_slots(H, perm):
    """Permutes the slots (tensor indices) of the magnetic Hamiltonian.

    This is pure relabelling: it changes which magnetic moment is contracted
    with which tensor index. It does not touch the values. All indices are of
    the same type (ind_types = (-1,)*order), so no covariant/contravariant
    bookkeeping is involved.

    Args:
        H (class tensor): the magnetic Hamiltonian
        perm (list): permutation, perm[i] is the new position of slot i
    Returns:
        H_p (class tensor): the Hamiltonian with permuted slots
    """

    if list(perm) == list(range(len(perm))):
        return H

    H_p = H.copy0()
    for ind in H:
        ind_p = [0] * len(ind)
        for i, ii in enumerate(ind):
            ind_p[perm[i]] = ii
        H_p[tuple(ind_p)] = H[ind]

    return H_p
