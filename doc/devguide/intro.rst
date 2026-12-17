.. _devguide-general:

#################
General concepts
#################

All C, C++ and fortran source files are compiled and embedded in :file:`libaster.so`.
This shared library defines the Python module ``libaster`` which contains
the Python bindings to the C++ objects (using `pybind11 <https://pybind11.readthedocs.io>`_)
and the submodules ``aster``, ``aster_core`` and ``aster_fonctions``
(use ``from libaster import aster``).
The C++ objects may be extended with pure Python methods.

The user does not directly import ``libaster`` but the ``code_aster`` package.

The initialization of the memory manager (*Jeveux*) should be explicit done.
The closure of the memory manager is automatically done when there is no more
reference to ``libaster``.

Some Python objects are created during the initialization and are callable
by C/C++ functions (see :py:mod:`code_aster.Supervis` for details).

.. note::
    Please read carefully the :ref:`devguide-recommendations`.
