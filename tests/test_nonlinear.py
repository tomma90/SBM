"""Quadratic detector response against independent real-space TOD."""

import numpy as np
import pytest

from sbm import Basis, SignalModel, quadratic_response, systematics as sy
from sbm.spin import SpinMap
from sbm.testing import RealSky, assert_matches_tod, random_samples


@pytest.mark.parametrize("hwp", [False, True], ids=["no-hwp", "hwp-with-2f-term"])
def test_quadratic_response_matches_direct_tod(hwp):
    real = RealSky(nside=2, seed=21)
    sky = real.sky()
    samples = random_samples(nside=2, n_per_pixel=80, seed=22)
    pixels, psi, phi = samples

    detector_input = sy.sky_signal(sky, hwp=hwp)
    tod_input = real.detector(pixels, psi, phi if hwp else None)

    if hwp:
        # A real 2f signal: S_(0,2) and its conjugate give 2 A cos(2 phi).
        amplitude = 0.05 * np.ones(real.npix)
        detector_input += SignalModel({(0, 2): SpinMap(amplitude, 0)})
        tod_input = tod_input + 2.0 * amplitude[pixels] * np.cos(2.0 * phi)

    beta = 0.07
    response = quadratic_response(detector_input, beta)
    tod_response = tod_input + beta * tod_input**2

    assert_matches_tod(response, tod_response, samples, Basis.iqu(hwp=hwp))


def test_quadratic_response_is_identity_at_zero_beta():
    sky = RealSky(nside=2, seed=23).sky()
    signal = sy.sky_signal(sky, hwp=True)
    response = quadratic_response(signal, 0.0)

    for couple in set(signal.couples) | set(response.couples):
        np.testing.assert_allclose(response.component(*couple), signal.component(*couple))
