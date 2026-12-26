"""The simplified spectroscopy: every absorption coefficient is a short formula in wavenumber.

    lines       kappa(nu) = sum_i k_i exp(-|nu - nu_i| / l_i)     straight lines in log(kappa), i.e. "triangles"
    continuum   constant within each of a few wavenumber ranges
    Rayleigh    a polynomial in 1 / wavelength**2

All coefficients are in m2 kg-1. To change a number, use dataclasses.replace(Spectroscopy(), ...).
"""
from dataclasses import dataclass

import numpy as np

from .constants import BOLTZMANN_K, GRAV, LIGHT_C, PLANCK_H


@dataclass(frozen=True)
class Spectroscopy:
    """Spectroscopic parameters. Each exponential is (k [m2 kg-1], centre nu0 [cm-1], width l [cm-1])."""

    # Lines, at p_ref: RTE-RRTMGP pull request #379 (ssm/mo_optics_ssm.F90, commit 23cb3e2)
    lw_h2o: tuple = ((298.0, 0.0, 64.0),            # rotation band
                     (12.0, 1600.0, 36.0),          # vibration-rotation band, core
                     (16.0, 1600.0, 54.0))          # vibration-rotation band, wings
    lw_co2: tuple = ((110.0, 667.0, 12.0),)         # 15 micron band
    sw_h2o: tuple = ((1.0, 0.0, 1200.0),)           # all near-infrared bands, smoothed into one slope
    p_ref: float = 500e2                            # Pa

    # H2O self-continuum, longwave: Williams (2026, JAMES; arXiv:2508.09353), Eqs. 6 and 8 and Table 1
    continuum: tuple = (0.004, 0.0002)              # m2 kg-1 in each range, at T_ref and 100% relative humidity
    continuum_edges: tuple = (1700.0,)              # cm-1, boundaries between the ranges
    continuum_sigma: float = 0.02                   # K-1
    T_ref: float = 260.0                            # K

    rayleigh: bool = True
    T_sun: float = 5760.0                           # K, colour temperature of sunlight (RTE-RRTMGP)


def exponentials(nu, params):
    """Sum of k * exp(-|nu - nu0| / l) over the (k, nu0, l) in params [m2 kg-1]."""
    nu = np.asarray(nu, float)
    return sum((k * np.exp(-np.abs(nu - nu0) / l) for k, nu0, l in params), np.zeros_like(nu))


def continuum(nu, spec):
    """H2O continuum coefficient at reference conditions [m2 kg-1]: one constant per wavenumber range."""
    return np.asarray(spec.continuum, float)[np.searchsorted(spec.continuum_edges, nu, side="right")]


def rayleigh(nu):
    """Rayleigh scattering coefficient per kg of air [m2 kg-1] (Hansen & Travis 1974, Eq. 2.30)."""
    x = (np.asarray(nu, float) / 1e4) ** 2          # 1 / wavelength**2, in micrometres**-2
    return 0.008569 * x**2 * (1 + 0.0113 * x + 0.00013 * x**2) * GRAV / 101325.0


def planck(T, nu):
    """Planck flux pi * B_nu(T) [W m-2 per cm-1]."""
    k = 100.0 * np.maximum(nu, 1e-6)                # m-1
    return 200.0 * np.pi * PLANCK_H * LIGHT_C**2 * k**3 / np.expm1(PLANCK_H * LIGHT_C * k / (BOLTZMANN_K * np.asarray(T, float)))


def saturation_vapour_pressure(T):
    """Over liquid water [Pa] (Bolton 1980)."""
    return 611.2 * np.exp(17.67 * (T - 273.15) / (T - 29.65))
