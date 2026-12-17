Quadratic detector response
============================

Silvia's map-based nonlinear workflow models a detector response that depends
quadratically on the signal, HWP-synchronous terms, their cross terms, map
noise, and the resulting B-mode impact. SBM can express this directly with
spin-component models and its general map-maker.

The quadratic response
----------------------

For an input signal :math:`d`, the response is

.. math::

   d_{\\rm out} = d + \\beta d^2.

Use :func:`sbm.quadratic_response` on the complete signal at the detector
input. The model product convolves the spin components, so it generates the
higher spin and HWP harmonics and the cross terms automatically.

If a HWP Mueller error acts before the detector nonlinearity, include it in the
input model before applying the quadratic response::

   detector_input = sy.sky_signal(sky, hwp=True) + sy.hwp_mueller(sky, harmonics)
   model = sbm.quadratic_response(detector_input, beta)

This includes the products between the ideal signal and the HWP term, as well
as the square of the HWP term. It reproduces the model structure of the
combined-effects branch in ``produce_nonlin_maps.py`` without listing each
cross term by hand. ``beta`` is in inverse units of the maps.

Use the response for an individual detector before pair differencing. If the
two detectors have different nonlinear responses, apply the response to each
detector model separately and then form their difference.

Higher-order h-maps from Falcons.jl
-----------------------------------

The modified ``get_scanfield_2`` in ``FalconsForNL.ipynb`` writes 18 bespoke
maps for the nonlinear terms. In the SBM workflow, compute the ordinary
:math:`h_{n,m}` couples required by the expanded signal model and the chosen
map-making basis. Falcons.jl's ``make_h_maps`` already accepts arbitrary
integer ``(n, m)`` couples, and SBM's :class:`sbm.HMaps` reads the resulting
files.

The example below computes the exact required couples for its model. For the
quadratic CMB signal with a 2f HWP term, a broad Falcons grid such as

.. code-block:: julia

   n_m_couples = nm_grid(-6:6, -12:2:12)
   hmaps = make_h_maps(obs; nside=nside, n_m_couples=n_m_couples)
   save_h_maps(hmaps, "h_maps")

covers the products through the IQU basis. Extend the grid if adding terms
with higher spin or HWP harmonics. Load each detector file in Python with
``sbm.HMaps.load``.

Map and likelihood analysis
---------------------------

Use :func:`sbm.noise_maps` for map noise with the covariance of the selected
basis. Compute the B-mode spectrum of the nonlinear residual and pass it with
the noise spectrum to :func:`sbm.forecast`. For a Monte Carlo ensemble,
repeat with independent sky and noise realizations and retain the forecast for
each realization. This provides the same analysis stages as Silvia's
``build_noise_model`` and likelihood loop, while avoiding the hard-coded local
FITS paths and keeping the map-making conventions in SBM.

.. literalinclude:: ../examples/nonlinear_response.py
   :language: python

