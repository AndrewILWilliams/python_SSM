"""Atmospheric columns as xarray Datasets, and the absorber amounts the SSM needs from them.

Variables (`...` is any number of other dimensions; index 0 of layer and level is the top of the atmosphere):
    p_lay, T_lay, h2o   (..., layer)    Pa, K, mole fraction relative to dry air
    p_lev, T_lev        (..., level)    Pa, K
    T_sfc, co2          (...)           K, mole fraction
Optional:
    emissivity (1), albedo (0), tsi (1360 W m-2), mu0 (needed for the shortwave)
    cloud_path (..., layer) in-cloud water path [kg m-2], cloud_fraction (1), the fraction of the column that is overcast
"""
import numpy as np
import xarray as xr

from .constants import CP_AIR, GRAV, M_CO2, M_DRY, M_H2O
from .spectroscopy import saturation_vapour_pressure


def absorber_paths(p_lay, p_lev, T_lay, h2o, co2, spec):
    """Scaled mass paths of each layer [kg m-2]; optical depth is path times reference coefficient.

    h2o, co2     gas mass * p / p_ref                          (pressure broadening of lines)
    continuum    H2O mass * e / e_sat(T_ref) * exp(sigma (T_ref - T))     (self broadening; weaker when warm)
    air          mass of air, for Rayleigh scattering
    """
    air = np.diff(p_lev, axis=-1) / GRAV
    m_h2o = air * h2o * M_H2O / M_DRY
    m_co2 = air * co2 * M_CO2 / M_DRY
    e = p_lay * h2o / (1 + h2o)
    cnt = m_h2o * e / saturation_vapour_pressure(spec.T_ref) * np.exp(spec.continuum_sigma * (spec.T_ref - T_lay))
    return dict(air=air, h2o=m_h2o * p_lay / spec.p_ref, co2=m_co2 * p_lay / spec.p_ref, continuum=cnt)


def moist_adiabat(T_sfc=290.0, rh=0.7, co2=280e-6, T_strat=200.0, p_sfc=1e5, p_top=100.0, nlay=60):
    """Pseudoadiabat up to an isothermal stratosphere, at fixed relative humidity.

    T_sfc may be a number or a 1-D array (giving a `column` dimension). In the stratosphere, h2o keeps its tropopause value.
    """
    Rd, Lv, eps = 287.0, 2.5e6, M_H2O / M_DRY
    T0 = np.atleast_1d(np.asarray(T_sfc, float))

    def slope(T, lnp):                              # dT / dln(p)
        es = saturation_vapour_pressure(T)
        w = eps * es / np.maximum(np.exp(lnp) - es, 1.0)
        return Rd * T / CP_AIR * (1 + Lv * w / (Rd * T)) / (1 + Lv**2 * w * eps / (CP_AIR * Rd * T**2))

    lnp = np.linspace(np.log(p_sfc), np.log(p_top), 2001)
    h, T = lnp[1] - lnp[0], np.full((T0.size, lnp.size), T_strat)
    T[:, 0] = T0
    for i in range(lnp.size - 1):                   # midpoint steps upward from the surface
        mid = T[:, i] + h / 2 * slope(T[:, i], lnp[i])
        T[:, i + 1] = np.maximum(T[:, i] + h * slope(mid, lnp[i] + h / 2), T_strat)

    p_lev = p_sfc * np.linspace((p_top / p_sfc) ** 0.4, 1, nlay + 1) ** 2.5
    p_lay = np.sqrt(p_lev[1:] * p_lev[:-1])
    at = lambda p: np.array([np.interp(np.log(p), lnp[::-1], t[::-1]) for t in T])
    T_lay, T_lev = at(p_lay), at(p_lev)
    e = rh * saturation_vapour_pressure(T_lay)
    h2o = e / (p_lay - e)
    for x, strat in zip(h2o, T_lay <= T_strat + 1e-6):
        if strat.any() and not strat.all():
            x[strat] = x[~strat][0]

    ds = xr.Dataset(dict(p_lay=("layer", p_lay), p_lev=("level", p_lev), T_lay=(("column", "layer"), T_lay),
                         T_lev=(("column", "level"), T_lev), h2o=(("column", "layer"), h2o), T_sfc=("column", T0),
                         co2=((), float(co2))))
    for v, u in dict(p_lay="Pa", p_lev="Pa", T_lay="K", T_lev="K", T_sfc="K", h2o="mol mol-1", co2="mol mol-1").items():
        ds[v].attrs["units"] = u
    return ds if np.ndim(T_sfc) else ds.isel(column=0)


def cloud_layer(ds, p_top, p_base, water_path):
    """In-cloud water path of each layer [kg m-2] for a cloud between two pressures [Pa], in proportion to layer mass."""
    mass = xr.DataArray(np.diff(ds.p_lev.values, axis=-1) / GRAV, dims=ds.p_lay.dims)
    inside = mass.where((ds.p_lay >= p_top) & (ds.p_lay <= p_base), 0.0)
    if not (inside.sum("layer") > 0).all():
        raise ValueError("no layer centre lies between p_top and p_base")
    return (water_path * inside / inside.sum("layer")).assign_attrs(units="kg m-2")
