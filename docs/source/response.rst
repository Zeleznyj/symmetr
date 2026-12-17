Response mode
==============


This is specified using the **res** keyword.

Example:

.. code-block:: none

    symmetry res j E -f input.in

Will determine the symmetry of the conductivity tensor for system specified in 'input.in'.

The response tensor is specified using arguments op1, and op2, which determine the response observable and the perturbing field, respectively.

Currently the following are implemented:

- 'j' or 'v' denote electric current
- 'jq' denotes heat current
- 's' denotes spin 
- this can also be combined, so 's.v' is a spin current
- 'L' denotes orbital momentum
- 't' denotes torque. Note that torque acting on the magnetic moment is perpendicular to the magnetic moment, however this constraint is not
  implemented in the code!
- 'E' denotes electric field (polarization), 'V' denotes voltage
- 'B' denotes magnetic field
- 'gT' denotes thermal gradient
- 'x' denotes strain 
- higher-order response is specified as 'E.E'
- when '0' is used for op2 it specifies equilibrium properties

Note that all operators, except for the '0' can be used in op1 and op2.

Further information about the observable types can be found :doc:`here <observables>`.

The program automatically determines which indices of the tensor are symmetric and in some cases apllies the Onsager relations. In such case
the program prints a message about the symmetrization or application of the Onsager relations. However, this is not neccesarily applied in
every case and thus this can also be specified manually. For this the flags ``--sym-inds``, ``--asym-inds``, ``--T-sym-inds``,
``--T-asym-inds`` are utilized, as described :doc:`here <syminds>`.


The code outputs always two response tensor, corresponding to the time-reversal even and time-reversal odd parts. Note that the order of the two can change depending on the response tensor! The order is always such that the second tensor is the one that corresponds to the intrinsc transformation of the observables under time-reversal, whereas the first has additional minus sign for symmetries with time-reversal. Such response exists in general due to the irreversible nature of dissipative processes. 

Example output for conductivity of the bcc Fe with magnetization along *z*:

.. code-block:: none

    even part of the response tensor:
    ⎡x₀₀   0    0 ⎤
    ⎢             ⎥
    ⎢ 0   x₀₀   0 ⎥
    ⎢             ⎥
    ⎣ 0    0   x₂₂⎦
    odd part of the response tensor:
    ⎡ 0   -x₁₀  0⎤
    ⎢            ⎥
    ⎢x₁₀   0    0⎥
    ⎢            ⎥
    ⎣ 0    0    0⎦
    
The :math:`x_{ij}` variables are indepedent components of the response tensor. These can take any value. Note that the components in the even and odd parts are independent!

Other flags relevant for the response mode:

- ``--noso`` - this turns on the non-relativistic symmetry. By default the symmetry is relativistic.
- ``--exp n`` - Here *n* is an integer. This does expansion in the order paramater in the n-th order. Only works for collinear systems!!!

   For example, the first-order expansion for conductivity in bcc Fe (corresponding to lowest order anomalous Hall effect) is determined by:

   .. code:: none

       symmetr res j E -f Fe.in --exp 1

   and the output is:

   .. code::

        ⎡   0      -m₂⋅x₂₁₀  m₁⋅x₂₁₀ ⎤
        ⎢                            ⎥
        ⎢m₂⋅x₂₁₀      0      -m₀⋅x₂₁₀⎥
        ⎢                            ⎥
        ⎣-m₁⋅x₂₁₀  m₀⋅x₂₁₀      0    ⎦
       
   Note that in this case only one tensor is returned, since each term in the expansion corresponds to either T-even or T-odd component.

- ``--exp n --exp-sublat`` - expansion of order *n* in the moments of the individual magnetic sublattices, see
  :ref:`sublattice-expansions` below. Works also for non-collinear systems.

- ``-e`` - this will return symmetry of all magnetic configurations related by symmetry. This corresponds to different magnetic domains.
- ``-p a`` - this will turn on projection on a specific atom, specified by integer *a*. What this means specifically is that when an atom is chosen, only symmetries that keep this atom invariant will be considered. This is useful for the spin-orbit torque. For example, to detemrine the effective magnetic field corresponding to the spin-orbit torque acting on site 1:

   .. code:: none

      symmetr res B E -f input.in -p 1

   .. warning::

      The sites are numbered starting from 1!


- ``-p2 a2`` - this can only be used together with -p a. If a symmetry is found that connects atoms *a* and *a2* it will als return the projected tensor transformed to atom 2. Note in this case the independent variables :math:`x_{ij}` for the tensors project on *a* and *a2* are the same.

.. _sublattice-expansions:

Sublattice-resolved expansions
------------------------------

With ``--exp n --exp-sublat`` the response tensor is expanded in powers of the moments
:math:`\mathbf{m}_s` of the individual magnetic atoms (sublattices) instead of a single order parameter:

.. math::

   \chi_I(\mathbf{m}) = \sum_{S = (s_1 \le \dots \le s_n)} X^{(S)}_{I a_1 \dots a_n}\, m_{s_1 a_1} \cdots m_{s_n a_n}.

Here :math:`I` are the indices of the response tensor, :math:`a_i` are Cartesian components and :math:`S` runs over
all multisets of *n* magnetic atoms. This works for arbitrary, also non-collinear, magnetic structures, and order
parameters such as :math:`\mathbf{M} = \mathbf{m}_1 + \mathbf{m}_2` and :math:`\mathbf{L} = \mathbf{m}_1 - \mathbf{m}_2`
can be substituted afterwards (see below).

- The expansion variables are **all magnetic atoms** of the input, i.e. all atoms with a nonzero moment. The
  directions of the moments are ignored: the moments only mark which atoms are magnetic. All atoms of a Wyckoff
  orbit must be marked, otherwise the program stops with an error.
- The symmetry used is the nonmagnetic space group. Blocks :math:`X^{(S)}` for multisets :math:`S` related by
  symmetry are generated from one representative, so only the representatives are symmetrized.
- Every translated copy of an atom is assumed to carry the same moment. If you need sublattices that differ by a
  lattice translation, use a supercell as the input; the translations relating them are taken into account.
- The Onsager relations are applied as in the other modes. For ``j E`` this means that terms of odd order are
  antisymmetric and terms of even order symmetric in the two indices.
- ``-p`` (projection), ``-p2`` and ``--noso`` (see below) can be used; ``--equiv``, ``--syms``, ``--T-sym-inds``
  and ``--T-asym-inds`` cannot. With ``-p a -p2 a2`` the expansion for atom *a2* is obtained from the one for *a*
  by an operation *g* that maps *a* to *a2*, :math:`X_{a2}^{(\mathrm{sorted}(gS))} = g \cdot X_a^{(S)}`, so both
  use the same free parameters; ``sym_res`` then returns the pair of expansions.
- ``--exp n`` without ``--exp-sublat`` keeps its previous meaning (expansion in a single order parameter of a
  collinear magnet). For more than two sublattices the two are not equivalent: the sublattice-resolved expansion
  of a given order can be more constrained than the collinear one evaluated at :math:`\mathbf{m}_s = \sigma_s \mathbf{n}`.
- As everywhere in the numerical mode, the printed coefficients are reconstructed from a floating point solution
  (see :ref:`numerical-mode`). If a coefficient is recognised as a simple value only approximately, a warning is
  printed (``--num-warn-prec``); it then pays to repeat the calculation with a smaller ``--num-prec`` (e.g.
  ``1e-10``).

Example: CrMnSb (NiAs structure, Cr on 2a, Sb on 2c). Only the Cr moments matter for which atoms are magnetic:

.. code-block:: none

    CrMnSb
    0.00001
    2
    4.1 4.1 5.4 90 90 120
    2
    P
    4
    Cr Cr Sb Sb
    magnetic
    0 0 0     1 0 0
    0 0 0.5   1 0 0
    0.333333 0.666667 0.25 0 0 0
    0.666667 0.333333 0.75 0 0 0

.. code-block:: none

    symmetr res j E -f CrMnSb.in --exp 1 --exp-sublat

gives one polynomial per tensor component (only some shown):

.. code-block:: none

    Sublattice-resolved expansion, order 1, magnetic sites [1, 2].
    Orbits of site multisets (representative: members):
      (1,): [(1,), (2,)]
    xx:
    0
    xy:
    -m_1z⋅x₁ ₁₀₂ - m_2z⋅x₁ ₁₀₂
    xz:
    m_1y⋅x₁ ₂₁₀ + m_2y⋅x₁ ₂₁₀
    ...

The moments are denoted ``m_1x, m_1y, ...`` (atom number, component). The free parameters are named
``x<orbit>_<component>``, e.g. ``x1_102``; parameters belonging to different orbits are independent.
The Hall component :math:`(\chi_{xy} - \chi_{yx})/2` is thus proportional to :math:`M_z` at first order. Use
``--latex`` to also print the polynomials in LaTeX.

The computational cost grows as :math:`3^{\text{rank}}`; for CrMnSb the fifth order (rank 7) takes a few seconds.
``--debug time`` prints the time spent on each orbit.

Without spin-orbit coupling
~~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``--exp n --exp-sublat --noso`` the symmetry group is the paramagnetic group without spin-orbit coupling,
:math:`G_\text{spatial} \times SO(3)_\text{spin}` (and time reversal): the spatial operations act on positions and
on real-space indices only, and the result is invariant under global rotations of all spins (the moments and
spin-type response indices such as ``s`` in ``s.v E``).

The continuous spin rotations are imposed exactly by two rotations, about :math:`z` and :math:`x`, by the angle
:math:`\theta` with :math:`\cos\theta = 3/5`. Since :math:`\theta/\pi` is irrational, each generates a dense subgroup
of the rotations about its axis, and invariance under the two is invariance under all of :math:`SO(3)` for any
tensor rank, with rational coefficients. (A finite set of rotations, such as :math:`C_6` about an axis, is exact
only up to rank 5.)

For example, for CrMnSb without spin-orbit coupling the antisymmetric part of ``j E`` vanishes at every order,
since with two sublattices there is no time-odd rotation invariant; a Hall effect without spin-orbit coupling
needs the scalar spin chirality :math:`\mathbf{m}_1 \cdot (\mathbf{m}_2 \times \mathbf{m}_3)` of non-coplanar
moments.

In the default Cartesian basis the spin rotations have rational entries. With ``--transform-result`` or another
``--basis`` they do not and the coefficients of the result are generic floats. The printed floats are rounded to
``--round-prec`` digits, and a generic float within ``--num-prec`` of a simple value is replaced by it (see
:ref:`numerical-mode`), so the printed result is spin-rotation invariant only to that precision; use e.g.
``--num-prec 1e-12 --dont-round`` there.

Python interface and order parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    from symmetr import parse, sym_res
    from symmetr.expansion import op_substitution

    res = sym_res(parse('res j E -f CrMnSb.in --exp 3 --exp-sublat'))
    res.blocks        # {(1, 1, 1): Tensor, (1, 1, 2): Tensor, ...}, slot order follows the key
    res.sites         # [1, 2]
    res.order         # 3
    res.free_symbols  # the free parameters

    chi = res.to_sympy()   # 3x3 sympy Matrix, entries are polynomials in m_1x, m_1y, ...

    # order parameters M = m_1 + m_2, L = m_1 - m_2
    sub = op_substitution({'M': {1: 1, 2: 1}, 'L': {1: 1, 2: -1}})
    chi_ML = chi.subs(sub)            # polynomials in M_x, ..., L_z
    hall_z = (chi_ML[0, 1] - chi_ML[1, 0]) / 2

``op_substitution`` raises an error if the definition of the order parameters is not invertible. At third order
the Hall component of CrMnSb contains 7 independent invariants, e.g. :math:`M_z(M_x^2+M_y^2)`, :math:`M_z L_z^2`
and :math:`L_x(L_x^2 - 3L_y^2)`.

.. toctree::
   :maxdepth: 1
   :caption: Contents:

   observables
   syminds

