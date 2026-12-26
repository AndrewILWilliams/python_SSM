"""Where to put the wavenumber points. Spectral integrals are sums over intervals, F = sum_j F_j.

The default grid makes the spacing inversely proportional to the spectral slope of a reference column's optical depth,

    d nu  ~  1 / |d ln(tau) / d nu| ,

so ln(tau) changes by the same amount across every interval: many points where absorption changes quickly (the flanks of
the CO2 band), few where it is flat (the window). It is computed once, when the model is created.
"""
from dataclasses import dataclass

import numpy as np

from .atmosphere import absorber_paths, moist_adiabat
from .spectroscopy import continuum, exponentials, planck, rayleigh

LIMITS = {"lw": (0.0, 3500.0), "sw": (0.0, 50000.0)}       # spectral range [cm-1], as in RTE-RRTMGP


@dataclass(frozen=True)
class SpectralGrid:
    nu: np.ndarray          # wavenumber of each point [cm-1]
    edges: np.ndarray       # interval edges [cm-1], one more than points

    @property
    def dnu(self):
        return np.diff(self.edges)

    def planck_fractions(self, T, n=16):
        """Planck flux in each interval, integrated over the interval (Gauss-Legendre) [W m-2]. Shape T.shape + (nnu,)."""
        x, w = np.polynomial.legendre.leggauss(n)
        half = self.dnu[:, None] / 2
        nu = (self.edges[:-1, None] + self.edges[1:, None]) / 2 + half * x
        return (planck(np.asarray(T, float)[..., None, None], nu) * half * w).sum(-1)


def column_optical_depth(column, nu, band, spec):
    """Vertical optical depth of a whole clear column at each wavenumber (Rayleigh scattering included in the shortwave)."""
    u = {k: v.sum(-1) for k, v in absorber_paths(column.p_lay.values, column.p_lev.values, column.T_lay.values,
                                                 column.h2o.values, float(column.co2), spec).items()}
    if band == "lw":
        return u["h2o"] * exponentials(nu, spec.lw_h2o) + u["co2"] * exponentials(nu, spec.lw_co2) + u["continuum"] * continuum(nu, spec)
    return u["h2o"] * exponentials(nu, spec.sw_h2o) + u["air"] * rayleigh(nu) * spec.rayleigh


def uniform_grid(n, band):
    """n intervals of equal width, with a point at the centre of each."""
    edges = np.linspace(*LIMITS[band], n + 1)
    return SpectralGrid((edges[1:] + edges[:-1]) / 2, edges)


def optical_depth_grid(n, band, spec, column=None, nfine=100001):
    """n intervals with spacing inversely proportional to |d ln(tau) / d nu| of a reference column.

    column: a one-column Dataset; by default a moist adiabat with a 290 K surface, 70% relative humidity and 280 ppm CO2.
    """
    column = moist_adiabat() if column is None else column
    lo, hi = LIMITS[band]
    nu = np.linspace(lo, hi, nfine)[1:]                     # Rayleigh scattering vanishes at nu = 0
    change = np.abs(np.diff(np.log(column_optical_depth(column, nu, band, spec))))
    total = np.r_[0.0, np.cumsum(change)]                   # accumulated |change in ln(tau)|
    edges = np.interp(np.linspace(0, total[-1], n + 1), total, nu)
    edges[0], edges[-1] = lo, hi
    return SpectralGrid((edges[1:] + edges[:-1]) / 2, edges)


def rte_rrtmgp_grid(band):
    """The 41 evenly spaced points of RTE-RRTMGP's SSM, with interval edges midway between them."""
    nu = np.linspace(50, 3000, 41) if band == "lw" else np.linspace(1000, 45000, 41)
    return SpectralGrid(nu, np.r_[LIMITS[band][0], (nu[1:] + nu[:-1]) / 2, LIMITS[band][1]])
