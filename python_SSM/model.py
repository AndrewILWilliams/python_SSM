"""The Simple Spectral Model: xarray Dataset of columns in, xarray Dataset of fluxes and heating rates out."""
from dataclasses import dataclass

import numpy as np
import xarray as xr

from .atmosphere import absorber_paths
from .constants import CP_AIR, GRAV
from .grid import SpectralGrid, optical_depth_grid, uniform_grid
from .longwave import solve_longwave
from .shortwave import delta_scale, solve_shortwave
from .spectroscopy import Spectroscopy, continuum, exponentials, planck, rayleigh

DEFAULTS = dict(emissivity=1.0, albedo=0.0, tsi=1360.0, cloud_fraction=1.0)


@dataclass(frozen=True)
class CloudOptics:
    """Grey clouds: the same optical properties at every wavenumber, no liquid/ice distinction (RTE-RRTMGP's SSM values)."""
    k_lw: float = 50.0          # longwave absorption [m2 per kg of cloud water]
    k_sw: float = 100.0         # shortwave extinction [m2 per kg of cloud water]
    ssa_sw: float = 0.9999      # single-scattering albedo
    g_sw: float = 0.85          # asymmetry factor


class SSM:
    """Simple Spectral Model.

    grid              "optical_depth" (default): spacing inversely proportional to |d ln(tau) / d nu| of a reference column;
                      "uniform": equal spacing. Or pass your own SpectralGrid as lw_grid / sw_grid.
    reference_column  one-column Dataset for the default grid; by default a 290 K moist adiabat.
    planck_source     "interval" integrates the Planck function over each interval; "point" uses its value at the point times
                      the interval width, as RTE-RRTMGP's SSM does.

    Everything that depends on wavenumber alone is computed once, here.
    """

    def __init__(self, n_lw=41, n_sw=41, grid="optical_depth", reference_column=None, spectroscopy=Spectroscopy(),
                 clouds=CloudOptics(), lw_grid=None, sw_grid=None, planck_source="interval"):
        if grid not in ("optical_depth", "uniform"):
            raise ValueError("grid must be 'optical_depth' or 'uniform'")
        if planck_source not in ("interval", "point"):
            raise ValueError("planck_source must be 'interval' or 'point'")
        self.spec, self.clouds = spectroscopy, clouds
        make = uniform_grid if grid == "uniform" else lambda n, band: optical_depth_grid(n, band, spectroscopy, reference_column)
        self.lw: SpectralGrid = lw_grid or make(n_lw, "lw")
        self.sw: SpectralGrid = sw_grid or make(n_sw, "sw")

        nu = self.lw.nu
        self.k_lw = {"h2o": exponentials(nu, spectroscopy.lw_h2o), "co2": exponentials(nu, spectroscopy.lw_co2),
                     "continuum": continuum(nu, spectroscopy)}
        self.k_sw = exponentials(self.sw.nu, spectroscopy.sw_h2o)
        self.k_rayleigh = rayleigh(self.sw.nu) * spectroscopy.rayleigh

        def flux(g, T):
            return g.planck_fractions(T) if planck_source == "interval" else planck(np.asarray(T, float)[..., None], g.nu) * g.dnu
        self._T0, self._dT = 100.0, 0.5             # Planck fluxes tabulated from 100 to 400 K
        self._planck = flux(self.lw, np.arange(self._T0, 400 + self._dT, self._dT))
        self._planck_step = np.diff(self._planck, axis=0)
        sun = flux(self.sw, spectroscopy.T_sun)
        self.solar_fraction = sun / sun.sum()       # share of the total solar irradiance in each interval

    # ---- numpy core: arrays are (column, layer) or (column, level) in, (vertical, column, wavenumber) out ----

    def planck_flux(self, T):
        """Planck flux in each longwave interval [W m-2], linearly interpolated in the table."""
        x = (np.asarray(T, float) - self._T0) / self._dT
        if not (np.all(x >= 0) and np.all(x < len(self._planck_step))):
            raise ValueError("temperatures must be between 100 and 400 K")
        i = x.astype(int)
        return self._planck[i] + (x - i)[..., None] * self._planck_step[i]

    def lw_optical_depth(self, u, cloud_path=None):
        tau = sum(u[g].T[..., None] * k for g, k in self.k_lw.items())
        return tau if cloud_path is None else tau + self.clouds.k_lw * cloud_path.T[..., None]

    def sw_optics(self, u, cloud_path=None):
        """Optical depth, single-scattering albedo and asymmetry of gas, air and (delta-scaled) cloud together."""
        scat = u["air"].T[..., None] * self.k_rayleigh              # Rayleigh: no absorption, asymmetry 0
        tau = u["h2o"].T[..., None] * self.k_sw + scat
        g = np.zeros((1, 1, 1))
        if cloud_path is not None:
            t, w, gc = delta_scale(self.clouds.k_sw * cloud_path.T[..., None], self.clouds.ssa_sw, self.clouds.g_sw)
            tau, scat = tau + t, scat + w * t
            g = gc * w * t / np.maximum(scat, 1e-300)
        return tau, scat / np.maximum(tau, 1e-300), g

    # ---- xarray interface ----

    def longwave(self, ds, spectral=False, block=32):
        """Longwave fluxes (lw_up, lw_down) and heating rate; see the atmosphere module for the inputs."""
        def solve(a, u, cloud):
            return solve_longwave(self.lw_optical_depth(u, cloud), self.planck_flux(a["T_lay"].T), self.planck_flux(a["T_lev"].T),
                                  self.planck_flux(a["T_sfc"]), a["emissivity"][:, None])
        return self._run(ds, "lw", ("up", "down"), solve, spectral, block)

    def shortwave(self, ds, spectral=False, block=32):
        """Shortwave fluxes (sw_up, sw_down, sw_direct) and heating rate; ds must hold mu0."""
        def solve(a, u, cloud):
            day = a["mu0"] > 0
            flux = (a["tsi"] * day)[:, None] * self.solar_fraction
            return solve_shortwave(*self.sw_optics(u, cloud), np.where(day, a["mu0"], 1.0)[:, None], flux, a["albedo"][:, None])
        return self._run(ds, "sw", ("up", "down", "direct"), solve, spectral, block)

    def __call__(self, ds, spectral=False):
        """Longwave, plus shortwave if ds holds mu0."""
        out = self.longwave(ds, spectral)
        return out.merge(self.shortwave(ds, spectral)) if "mu0" in ds else out

    def _run(self, ds, band, names, solve, spectral, block):
        """Unpack ds to numpy, solve a block of columns at a time (which keeps arrays in cache), and repack."""
        with_layer = ["p_lay", "T_lay", "h2o"] + (["cloud_path"] if "cloud_path" in ds else [])
        with_level = ["p_lev", "T_lev"]
        single = ["T_sfc", "co2", "emissivity", "albedo", "tsi", "cloud_fraction"] + (["mu0"] if band == "sw" else [])
        used = [ds[v] for v in with_layer + with_level + single if v in ds]
        sizes = {d: n for v in used for d, n in v.sizes.items() if d not in ("layer", "level")}
        shape, ncol = tuple(sizes.values()), int(np.prod(list(sizes.values()), dtype=int))

        def flat(name, vertical=()):
            if name not in ds and name in DEFAULTS:
                return np.full(ncol, DEFAULTS[name])
            v = ds[name]
            missing = [d for d in sizes if d not in v.dims]
            v = v.expand_dims(missing).transpose(*sizes, *vertical)
            tail = tuple(ds.sizes[d] for d in vertical)
            return np.broadcast_to(v.values, shape + tail).reshape((ncol,) + tail).astype(float)
        a = {v: flat(v, ("layer",)) for v in with_layer} | {v: flat(v, ("level",)) for v in with_level} | {v: flat(v) for v in single}
        if a["p_lev"].size and not np.all(np.diff(a["p_lev"], axis=-1) > 0):
            raise ValueError("pressure must increase with index: index 0 is the top of the atmosphere")

        grid, cloudy = getattr(self, band), "cloud_path" in ds
        nlev = a["p_lev"].shape[1]
        def blank():
            return {n: np.empty((ncol, nlev) + ((grid.nu.size,) if spectral else ())) for n in names}
        total, clear = blank(), blank() if cloudy else None
        for i in range(0, ncol, block):
            s = slice(i, i + block)
            b = {k: v[s] for k, v in a.items()}
            u = absorber_paths(b["p_lay"], b["p_lev"], b["T_lay"], b["h2o"], b["co2"][:, None], self.spec)
            pack = lambda f: np.moveaxis(f, 0, 1) if spectral else f.sum(-1).T
            f_clear = [pack(f) for f in solve(b, u, None)]
            f_total = f_clear
            if cloudy:
                c = b["cloud_fraction"].reshape((-1, 1) + (1,) * spectral)
                f_total = [(1 - c) * x + c * pack(y) for x, y in zip(f_clear, solve(b, u, b["cloud_path"]))]
            for n, x, y in zip(names, f_total, f_clear):
                total[n][s] = x
                if cloudy:
                    clear[n][s] = y

        lev = (*sizes, "level")
        out = xr.Dataset(coords={d: ds[d] for d in sizes if d in ds.coords})
        for suffix, fluxes in (("", total), ("_clear", clear)):
            if fluxes is None:
                continue
            broadband = {n: f.sum(-1) if spectral else f for n, f in fluxes.items()}
            for n in names:
                out[f"{band}_{n}{suffix}"] = (lev, broadband[n].reshape(shape + (nlev,)), {"units": "W m-2"})
                if spectral:
                    out[f"{band}_{n}_nu{suffix}"] = (lev + (f"nu_{band}",), (fluxes[n] / grid.dnu).reshape(shape + (nlev, -1)),
                                                     {"units": "W m-2 / cm-1"})
            hr = heating_rate(broadband["down"] - broadband["up"], a["p_lev"])
            out[f"{band}_heating{suffix}"] = ((*sizes, "layer"), hr.reshape(shape + (nlev - 1,)), {"units": "K day-1"})
        return out.assign_coords({f"nu_{band}": grid.nu}) if spectral else out


def heating_rate(net_down, p_lev):
    """Heating rate of each layer [K day-1] from the net downward flux at levels; the vertical is the last axis."""
    return -np.diff(net_down, axis=-1) * GRAV / (CP_AIR * np.diff(p_lev, axis=-1)) * 86400
