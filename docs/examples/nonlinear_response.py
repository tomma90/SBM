"""Quadratic detector-response example, used by nonlinear_response.rst."""

import healpy as hp
import numpy as np

import sbm
from sbm import systematics as sy
from sbm.conventions import canonical

nside = 4
rng = np.random.default_rng(4)
sky = sbm.Sky.from_maps(*sbm.generate_cmb(nside, cmb_seed=1))
basis = sbm.Basis.iqu(hwp=True)

# Compose everything that reaches the detector before applying its response.
# An HWP term from sy.hwp_mueller(sky, harmonics=...) belongs here as well.
detector_input = sy.sky_signal(sky, hwp=True)
beta = 1e-6  # inverse map units; use the units of the sky maps
model = sbm.quadratic_response(detector_input, beta)

# Ask for every h-map couple used by the map-making matrix and model projection.
required = set(model.required_couples(basis.full))
for ni, mi in basis.full:
    for nj, mj in basis.full:
        couple, _ = canonical(ni - nj, mi - mj)
        if couple != (0, 0):
            required.add(couple)

npix = 12 * nside**2
samples_per_pixel = 256
pixels = np.repeat(np.arange(npix), samples_per_pixel)
psi, phi = rng.uniform(-np.pi, np.pi, size=(2, pixels.size))
hmaps = sbm.HMaps.from_samples(
    nside, pixels, psi, phi, couples=sorted(required), coordinate_system="Galactic"
)

linear_maps = sbm.map_make((hmaps, detector_input), basis).iqu
response_maps = sbm.map_make((hmaps, model), basis).iqu
residual_maps = response_maps - linear_maps

# A map-noise realization and residual BB spectrum feed the existing r forecast.
noise_maps = sbm.noise_maps(
    hmaps, basis, net_ukrts=50.0, sampling_rate_hz=19.0, rng=rng
).iqu
lmax = 3 * nside - 1
cl_residual = hp.anafast(residual_maps, pol=True)[2]
cl_noise = hp.anafast(noise_maps, pol=True)[2]
cl_residual[:2] = 0.0
cl_noise[:2] = 0.0
forecast = sbm.forecast(cl_residual, n_el=cl_noise, lmax=lmax)
delta_r = forecast["delta_r"]
