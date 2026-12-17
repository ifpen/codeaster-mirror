.. _devguide-general:

#################
General concepts
#################

All C, C++ and fortran source files are compiled and embedded in the
Python module :file:`code_aster/_core/_libaster.so`.
It contains the Python bindings to the C++ objects
(using `pybind11 <https://pybind11.readthedocs.io>`_)
and the submodules ``aster``, ``aster_core`` and ``aster_fonctions``.
The C++ objects may be extended with pure Python methods.

``code_aster._core`` is a private package: the user does not directly import it
but the objects from ``code_aster.Objects`` (or ``code_aster.CA``).

The initialization of the memory manager (*Jeveux*) should be explicit done.
The closure of the memory manager is automatically done when there is no more
reference to the compiled module.

Some Python objects are created during the initialization and are callable
by C/C++ functions (see :py:mod:`code_aster.Supervis` for details).

.. note::
    Please read carefully the :ref:`devguide-recommendations`.
