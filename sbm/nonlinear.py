"""Quadratic detector response for a single detector."""

from __future__ import annotations

import numpy as np

from .signal_model import SignalModel


def quadratic_response(signal: SignalModel, beta: float) -> SignalModel:
    """Return the signal after a quadratic detector response.

    The response is ``d_out = d_in + beta * d_in**2``. ``signal`` is the
    complete spin-component model at the input to the nonlinear detector,
    including any sky, optical, or HWP terms that act before the detector
    response. Multiplying models convolves their spin components, so all
    quadratic terms and cross terms are retained.

    Args:
        signal: Complete input signal of one detector, before pair differencing.
        beta: Finite real coefficient in inverse units of the signal maps.

    Returns:
        The complete output signal as a :class:`.SignalModel`.

    A pair-difference model is not a valid input when the two detectors have
    independent nonlinear responses: apply the response to each detector
    signal separately, then form the pair difference.
    """
    if not isinstance(signal, SignalModel):
        raise TypeError("signal must be a SignalModel")
    if np.ndim(beta) != 0 or isinstance(beta, (bool, np.bool_)):
        raise TypeError("beta must be a finite real scalar")
    try:
        beta = float(beta)
    except (TypeError, ValueError, OverflowError):
        raise TypeError("beta must be a finite real scalar") from None
    if not np.isfinite(beta):
        raise ValueError("beta must be finite")
    return signal + beta * (signal * signal)
