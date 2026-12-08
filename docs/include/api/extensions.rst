Extensions Module
========================

This module contains the ``numba``-compiled routines used to compute the polarized reflection of light from
the Fourier coefficients of a scattering model.

.. note::

   :class:`~pryngles.extensions.StokesScatterer` is the interface used by :doc:`system`.
   The functions below are the numerical kernels it relies on.

.. autoclass:: pryngles.extensions.StokesScatterer
   :members:
   :special-members: __init__

.. autofunction:: pryngles.extensions.calculate_spline_derivs

.. autofunction:: pryngles.extensions.spline_weights

.. autofunction:: pryngles.extensions.fourier_at

.. autofunction:: pryngles.extensions.reflection
