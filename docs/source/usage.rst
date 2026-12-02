Usage
=====

For a quick introduction to the code see :doc:`here <quickstart>`.

Input
------

The input to the program can be either:

- crystal structure, inclding the magnetic moments. This is specified in a separate file, which is described :doc:`here </input>`.

  To use this option use

.. code-block:: none

    -f findsym.in

where *findsym.in* is the name of the input file.

- symmetry group, however, this can be used only for limited number of functionalities as many features of the code will not work with this option.


.. code-block:: none

    -g "P4mm"

This has to be one of the magnetic space groups specified either by its name or number as given in the `list <https://bitbucket.org/zeleznyj/linear-response-symmetry/src/master/findsym/mag_groups.txt>`__ of magnetic space groups distributed with findsym. 

- id of a material in the MAGNDATA_ database of magnetic materials. This is specified using the `--magndata` keyword:

.. code:: none

   --magndata "0.222"

.. _MAGNDATA: https://www.cryst.ehu.es/magndata/

This will download the structure from MAGNDATA and store it by default in a file named "magndata_{id}.in", where {id} is the id of the material. This file can directly be used as an input.

When using the MAGNDATA database in publication, cite the corresponding papers ([J. Appl. Cryst. (2016). 49, 1750-1776], [J. Appl. Cryst. (2016). 49, 1941-1956])

One of the -f, -g or --magndata parameters must always be present.

The program has two different modes: :doc:`response mode <response>` used for response tensors (though also equilibrium tensors can also be determined) and a mode for determining the :doc:`symmetry of magnetic interactions <mham>`.

Coordinate system
------------------

The code uses by default a Cartesian coordinate system with a fixed orientation with respect to the lattice. When using Findsym input, this coordinate system is defined with respect to the lattice as defined in the Findsym input. In case the lattice vectors are explicitly given in the input, the coordinate system is simply the Cartesian coordinate system with respect to which the lattice vectors are defined. In case the type 2 lattice input is used, in which only the lattice vector lengths and angles are given, the Cartesian coordinate system is chosen such that the :math:`\hat{z}` axis is oriented along the :math:`c` lattice vector and the :math:`y` axis lies in the :math:`b-c` plane.

It is possible to specify a different coordinate system using the flag :code:`-b` or :code:`--basis`. The options are:

- :code:`abc`: this uses the conventional Bravais lattice corresponding to the magnetic space group.
- :code:`i`: Uses the Bravais lattice given in the Findsym input.
- :code:`abc_c`: Uses the convential Bravais lattice as in :code:`abc`, but normalizes the lattice vectors.

Note that this is included mainly for testing purposes and is rarely needed.


Other flags
------------

:code:`--noso`
~~~~~~~~~~~~~~

This switches on the non-relativistic mode, which utilizes the spin groups.

:code:`--generators`
~~~~~~~~~~~~~~~~~~~~~~

The program is quite fast for small tensors, however, the computation time grows roughly exponentially with the rank of the tensor. To speed
up the computeation it is possible to utilize the flag :code:`--generators`. This will search for the generators of the symmetry group and
utilize only those for the symmetrization since the generators are sufficient to determine the full symmetry. This provides a significant
speedup for larger tensor, however, the scaling remains the same.

:code:`--exp n --exp-sublat`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Response mode only. Expands the response tensor to order *n* in the moments of all magnetic atoms of the input
(sublattice-resolved expansion), which also works for non-collinear magnets. See
:ref:`sublattice-expansions`.

:code:`--legacy-solver`
~~~~~~~~~~~~~~~~~~~~~~~

By default the numerical mode uses a symmetrization algorithm that works on an orthonormal basis of the
solution space (``symmetrize.symmetr_nullspace``). It gives the same result as the original algorithm but is much
faster for large tensors. With :code:`--legacy-solver` the original algorithm (``symmetrize.symmetr_legacy``)
is used instead, e.g. for comparison. The symbolic mode always uses the original algorithm.

:code:`--latex`
~~~~~~~~~~~~~~~

Prints the matrices in a latex format.

.. _numerical-mode:

Numerical and symbolic mode
~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default symmetr works in the **numerical mode**: the symmetry constraints are solved in floating point
arithmetic, and the printed result is reconstructed from the floating point solution. The output can look exact
(integers, :math:`\sqrt{3}/2`, ...), but it is not the result of exact arithmetic:

1. The constraints are solved numerically (null space by SVD, then reduced row echelon form); a singular value or
   pivot smaller than ``--num-prec`` counts as zero. All intermediate steps (every symmetrization stage,
   transformations such as ``-p2`` or ``--transform-result``) work with the unrounded floating point numbers.
2. At the end, every coefficient is **recognised**: a coefficient smaller than ``--num-prec`` is set to zero, and a
   coefficient that lies within ``--num-prec`` of a simple value is replaced by that exact value. The simple values
   are the integers and :math:`\pm k/j`, :math:`\pm\sqrt{2}\,k/j`, :math:`\pm\sqrt{3}\,k/j` with :math:`j, k \le 6`.
3. Coefficients that are not recognised are printed as floats rounded to ``--round-prec`` decimal digits (default
   :math:`\log_{10}(1/\text{num-prec})`, i.e. 3 digits). ``--dont-round`` prints them unrounded. This rounding
   affects only the printed (and returned) result.

The printed result is therefore exact only if the true coefficients are such simple values and the numerical error
is well below ``--num-prec``. This is typically the case in the default Cartesian basis for structures with integer
or :math:`\sqrt{3}` geometry, where the coefficients come out within about :math:`10^{-12}` of the simple values. In
other bases (``--basis``, ``--transform-result``) the coefficients usually depend on the lattice parameters (e.g.
:math:`(c/a)^2`) and are printed as floats.

**Warning for unreliable recognition.** If a coefficient is recognised (as a simple value or as zero) although it
differs from that value by more than ``--num-warn-prec`` (default :math:`10^{-8}`), a warning is printed with the
worst case. With accurate input this does not happen. It indicates either imprecise input (positions or lattice
parameters that are only approximately symmetric, accepted by a loose findsym tolerance), or a true coefficient
that is close to, but not equal to, a simple value (e.g. 0.8667 replaced by :math:`\sqrt{3}/2 = 0.8660`). Check
such a result with a smaller ``--num-prec``, more digits in the input, or ``--symbolic``. A negative
``--num-warn-prec`` switches the check off.

What the warning cannot detect: a true coefficient that differs from a simple value by less than
``--num-warn-prec``, or a term that should vanish but survives because the numerical error exceeds ``--num-prec``
(it is then printed as a small float).

In the **symbolic mode** (``--symbolic``) the constraints are solved with exact sympy arithmetic. It is much slower
for large tensors, and it is only as exact as the symmetry operations: floats in the input (positions, lattice
parameters) can enter the transformation to the chosen basis. The symbolic mode should not be used without other 
verification since it can give wrong results! 

``--no-numX`` and the ``mham`` mode use the original implementation with sympy tensors, but solve the constraints
numerically as well. There the coefficients are still rounded to ``--round-prec`` digits after every symmetrization
stage, and there is no recognition step and no warning. The ``-no-numX`` is present for testing only.

:code:`--num-prec`
~~~~~~~~~~~~~~~~~~

The numerical precision of the numerical mode, default :math:`10^{-3}`: the tolerance for comparing numbers, for
setting small coefficients to zero and for recognising simple exact values (see :ref:`numerical-mode`). Setting it to
the precision used for findsym is a reasonable choice.

:code:`--round-prec`, :code:`--dont-round`, :code:`--num-warn-prec`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The number of decimal digits to which coefficients that are not recognised as simple exact values are printed
(default :math:`\log_{10}(1/\text{num-prec})`), printing them unrounded, and the threshold for the warning about
unreliable recognition (default :math:`10^{-8}`, negative: off). See :ref:`numerical-mode`.




   
.. warning::

   Beside the features and flags discussed here there are many other command line parameters implemented in the code. You can see them using the '-h' flag. Many of these are included only for development or testing purposes and some may be obsolete. Use at your own risk.

.. toctree::
   :maxdepth: 1
   :caption: Contents:

   quickstart
   input
   response
   mham

