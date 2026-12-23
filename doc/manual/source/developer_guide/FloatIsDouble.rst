.. _FloatIsDouble:
.. _VariablePrecisionInEnzo:

Variable precision in Enzo
==========================

In order to provide global compile-time control over variable
precision without redefining C++ keywords, Enzo defines explicit type
aliases in ``src/include/EnzoTypes.h`` (re-exported in
``src/enzo/macros_and_parameters.h``) together with MPI, HDF5, math,
formatting, and parameter-I/O traits in ``EnzoTraits.h``,
``EnzoFormat.h``, and ``EnzoParamIO.h``.

Floating-point precision
------------------------

There are two different kinds of floating-point quantities in Enzo, those that
explicitly deal with positional information (grid edges/locations, cell sizes,
particle positions, time, and so on), and those that deal with non-position
information (baryon density, temperature, velocity, etc.). Any variables that
deal with position or time information should be declared with ``Coord``
(or the legacy alias ``FLOAT``):

.. code-block:: c

    Coord xpos, ypos, zpos;

Quantities that deal with non-positional baryon/physics data should be
declared using ``Real``:

.. code-block:: c

    Real cell_HI_density, cell_H2I_density, cell_temperature;

The actual precisions of ``Real`` and ``Coord`` are controlled by CMake
options (``-DENZO_PRECISION=32|64`` and ``-DENZO_PARTICLES=32|64|128``):

- ``Real`` maps to ``float`` (32-bit) or ``double`` (64-bit).
- ``Coord`` / ``FLOAT`` maps to ``float`` (32-bit), ``double`` (64-bit), or
  ``long double`` (128-bit, 80-bit extended precision on x86_64).

It is not recommended that you use ``ENZO_PARTICLES=128`` unless you need
more than ~30 levels of AMR, since ``long double`` arithmetic requires
extended instructions or software libraries and is slower.

**Mixing ``Real`` and ``Coord``**: Enzo enforces at compile time that
``sizeof(Coord) >= sizeof(Real)``. When precision is critical or when mixing
``Real`` and ``Coord``, promote variables explicitly to ``Coord``.

Integer precision
-----------------

Enzo uses fixed-width integer types for general simulation integers and particle IDs:

- Standard 32-bit ``int`` and ``unsigned int`` (enforced by
  ``static_assert(sizeof(int) == 4)``) are used for grid dimensions, array
  indices, parameters, Fortran integer arguments, and MPI/Grackle/HYPRE calls.
- ``PINT`` (``enzo::ParticleID``) is unconditionally 64-bit
  (``std::int64_t``) and is used for particle indices and global particle counts
  (> 2\ :sup:`31` particles). Legacy 32-bit ``particle_index`` HDF5 datasets
  are automatically upcast to 64-bit ``PINT`` on read.
- ``std::int32_t``, ``std::int64_t``, and ``std::size_t`` are used for
  fixed-width POD/GPU descriptors, global > 2\ :sup:`31` counters, and
  multi-field slab stride products.

The legacy ``-DENZO_INTEGERS`` and ``-DENZO_PARTICLE_IDS`` CMake options are
retired (passing ``-DENZO_INTEGERS=64`` or ``-DENZO_PARTICLE_IDS=32`` is a
configure error; ``32`` / ``64`` emit a deprecation warning).

Type-safe formatting and parameter I/O
--------------------------------------

All ``printf``/``sscanf`` format macros (``ISYM``, ``PISYM``, ``FSYM``,
``ESYM``, ``PSYM``, ``GSYM``, ``GOUTSYM``) are retired. Instead:

- Use ``enzo::print(fptr, fmt, ...)``, ``enzo::format(fmt, ...)``, and
  ``enzo::format_to_buf(buf, fmt, ...)`` from ``EnzoFormat.h`` (built on
  ``std::format`` / ``{fmt}``).
- Wrap full-precision coordinate or parameter dumps with ``enzo::full_prec(val)``:

.. code-block:: c

    enzo::print("Hello there, your value is {}.\n", some_real);
    enzo::print(fptr, "Time = {}\n", enzo::full_prec(CurrentTime));

- Use ``EnzoParamIO.h`` helpers (``enzo::read_param``, ``enzo::read_param_array``,
  ``enzo::write_param``, ``enzo::write_param_full``) when reading or writing
  parameter and hierarchy files:

.. code-block:: c

    ret += enzo::read_param_array(line, "PartPos", pos, 3);
    enzo::write_param(fptr, "MyParameter", MyParameter);

Datatype traits (``EnzoTraits.h``)
----------------------------------

``EnzoTraits.h`` replaces precision-dependent MPI, HDF5, Python, and math
macros with templates: ``enzo::mpi_type<T>()``, ``enzo::hdf5_mem_type<T>()``,
``enzo::hdf5_file_type<T>()``, ``enzo::hdf5_file_real_type()``,
``enzo::numpy_type<T>()``, ``enzo::libyt_type<T>()``, and precision-preserving
``enzo::min``, ``enzo::max``, ``enzo::sign``, ``enzo::nint``, ``enzo::abs``,
``enzo::exp``, ``enzo::modf``, and ``enzo::pow``.

The Fortran-C++ interface
-------------------------

It is critical to make sure that if you are interfacing Fortran
and C/C++ code, the variable precision agrees between the two
languages. Compilers do not attempt to ensure that calls from C/C++
to Fortran make any sense, so the developer is responsible for matching types.
In Fortran routines, include ``fortran_types.def`` after ``implicit none``
and declare variables using these specifiers:

====================  ===================
**Enzo C/C++**        **Enzo F/F90**
``Real``              ``R_PREC``
``int``               ``integer(kind=4)``
``PINT``              ``PINT_PREC``
``Coord``/``FLOAT``   ``P_PREC``
====================  ===================

In addition, Fortran provides ``logical(kind=4)`` and ``CMPLX_PREC`` matching
32-bit logicals and ``Real`` complex numbers. Three kind parameters are
provided for precision-varying constants:

===================  ============
**Variable Type**    **Suffix**
``R_PREC``           ``RKIND``
``PINT_PREC``        ``PINTKIND``
``P_PREC``           ``PKIND``
===================  ============

Note: since a complex number in Fortran is defined through a pair of
real numbers, to create a complex constant of type ``CMPLX_PREC`` you
would use the ``RKIND`` suffix on both components.

For example, the type specifiers and constant suffixes could be used
in the following ways:

.. code-block:: fortran

    c     Declarations
          R_PREC           third, tenth
          integer(kind=4)  one
          P_PREC           fifth
          CMPLX_PREC       two_i
          logical(kind=4)  test

    c     Calculations
          third = 1._RKIND / 3._RKIND
          tenth = 1.e-1_RKIND
          one   = 1
          fifth = real(1, PKIND) / 5._PKIND
          two_i = (0._RKIND, 2._RKIND)
          test  = .true.


All of these type definitions are supplied in ``src/enzo/fortran_types.def``
and should be included within a Fortran routine after any ``implicit none``
declaration and before declaring any variables, e.g.

.. code-block:: fortran

          subroutine foo(a)
             implicit none
    #include "fortran_types.def"
             R_PREC a

The Enzo build system preprocesses Fortran files to include
``fortran_types.def`` cleanly for both fixed-source-form and free-source-form
Fortran files, using standard Fortran ``kind=`` declarations.

**A word of warning:** mismatching the data types between C/C++ and
Fortran codes can cause misalignment in the data, and will often
result in nonsense values that will break Enzo elsewhere in the
code.

If you need more details...
---------------------------

Inspect the core headers in ``src/include/`` (``EnzoTypes.h``, ``EnzoTraits.h``,
``EnzoFormat.h``, ``EnzoParamIO.h``), ``src/enzo/macros_and_parameters.h``, and
``src/enzo/fortran_types.def``, along with the unit/ABI tests in ``tests/unit/``.
