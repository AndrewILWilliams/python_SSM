"""Make data/rrtmgp_h2o_co2_*.nc: RTE-RRTMGP clear-sky fluxes with only H2O and CO2 absorbing.

1. Build RTE-RRTMGP (this also downloads its atmospheric states and its reference fluxes):
       git clone https://github.com/earth-system-radiation/rte-rrtmgp
       cmake -S rte-rrtmgp -B build -DCMAKE_BUILD_TYPE=Release -DRTE_BUILD_TESTING=ON
       cmake --build build
2. python scripts/make_reference.py build data

Every other gas (O3, CH4, N2O, CO, N2, O2, halocarbons) is set to zero in a copy of the input states, and RTE-RRTMGP's
`rte_examples` program is run on that copy. The H2O continuum (self and foreign) stays on, as does Rayleigh scattering.
The shortwave is also run with CO2 removed, because the SSM has no shortwave CO2 absorption.

As a check on the build, the script first runs the unmodified states and compares with the published reference fluxes.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import xarray as xr

NOT_GASES = {"surface_temperature", "surface_emissivity", "surface_albedo", "solar_zenith_angle", "rh"}
G_POINTS = {"lw": "rrtmgp-gas-lw-g128.nc", "sw": "rrtmgp-gas-sw-g112.nc"}

# RFMIP experiments to keep: index in the file, short name. (Many of the 18 become identical once only H2O and CO2 absorb.)
RFMIP = {0: "present_day", 1: "preindustrial_co2", 2: "4xCO2", 14: "plus_4K_constant_rh"}


def gas_names(states):
    return [v for v in states.data_vars if "variant" in states[v].dims
            and not v.startswith(("temp_", "pres_")) and v not in NOT_GASES and states[v].dtype.kind == "f"]


def run(build, band, states, out):
    exe = next(p for p in (build / "examples/rte-examples").rglob("rte_examples") if p.is_file())
    r = subprocess.run([exe, "8", "rrtmgp", build / "rrtmgp-data" / G_POINTS[band], states, out],
                       capture_output=True, text=True)
    if r.returncode or not Path(out).exists():
        raise RuntimeError(r.stdout + r.stderr)
    with xr.open_dataset(out) as d:
        return d.load()


def main(build, out_dir):
    build, out_dir, tmp = Path(build).resolve(), Path(out_dir), Path(tempfile.mkdtemp())
    commit = "dc7f0d9"
    for case in ("rfmip", "rce"):
        path = build / "rte-examples-data" / f"{case}-states.nc"
        states = xr.open_dataset(path, decode_times=False).load()

        for band in G_POINTS:                                                # check the build
            ref = xr.open_dataset(build / f"rrtmgp-data/examples/rte-examples/reference/rrtmgp-{band}-{case}.nc")
            new = run(build, band, path, tmp / f"check-{band}-{case}.nc")
            err = max(float(abs(new[v].values - ref[v].values).max()) for v in (f"{band}_flux_up", f"{band}_flux_dn"))
            print(f"{case} {band}: unmodified run differs from the published reference by at most {err:.1e} W m-2")

        fluxes = {}
        for tag, keep in (("h2o_co2", {"h2o", "co2"}), ("h2o", {"h2o"})):
            subprocess.run(["cp", path, tmp / f"{tag}-{case}.nc"], check=True)
            zero = [g for g in gas_names(states) if g not in keep]
            import netCDF4
            with netCDF4.Dataset(tmp / f"{tag}-{case}.nc", "a") as d:
                for g in zero:
                    d[g][:] = 0
            print(f"{case} {tag}: set to zero: {', '.join(zero)}")
            for band in G_POINTS:
                if (tag, band) != ("h2o", "lw"):
                    fluxes[tag, band] = run(build, band, tmp / f"{tag}-{case}.nc", tmp / f"{tag}-{band}-{case}.nc")

        # tidy up: layer 0 at the top, experiments in front, SSM variable names
        flip = states.pres_level.values[0, 0] > states.pres_level.values[-1, 0]
        z = slice(None, None, -1) if flip else slice(None)
        keep = list(RFMIP) if case == "rfmip" else [0, 1]
        names = list(RFMIP.values()) if case == "rfmip" else ["280ppm", "560ppm"]

        def f(a, dims):
            """(variant, vertical, col) -> (experiment, column, vertical), top first"""
            return dims, np.moveaxis(np.asarray(a, float)[keep], 1, 2)[..., z]
        nv = states.sizes["variant"]
        tile = lambda a: np.tile(np.asarray(a, float), (nv, 1, 1))
        lay, lev, sfc = ("experiment", "column", "layer"), ("experiment", "column", "level"), ("experiment", "column")
        ds = xr.Dataset({
            "p_lay": f(tile(states.pres_layer), lay), "p_lev": f(tile(states.pres_level), lev),
            "T_lay": f(states.temp_layer, lay), "T_lev": f(states.temp_level, lev), "h2o": f(states.h2o, lay),
            "co2": (("experiment",), states.co2.values[keep].astype(float)),
            "T_sfc": (sfc, states.surface_temperature.values[keep].astype(float)),
            "emissivity": (sfc, states.surface_emissivity.values[keep].astype(float)),
            "albedo": (sfc, states.surface_albedo.values[keep].astype(float)),
            "mu0": (sfc, np.cos(np.deg2rad(states.solar_zenith_angle.values[keep].astype(float)))),
            "tsi": ((), float(states.total_solar_irradiance)),
            "lw_up": f(fluxes["h2o_co2", "lw"].lw_flux_up, lev), "lw_down": f(fluxes["h2o_co2", "lw"].lw_flux_dn, lev),
            "sw_up": f(fluxes["h2o_co2", "sw"].sw_flux_up, lev), "sw_down": f(fluxes["h2o_co2", "sw"].sw_flux_dn, lev),
            "sw_up_h2o_only": f(fluxes["h2o", "sw"].sw_flux_up, lev),
            "sw_down_h2o_only": f(fluxes["h2o", "sw"].sw_flux_dn, lev),
        }, coords={"experiment": names})
        units = dict(p_lay="Pa", p_lev="Pa", T_lay="K", T_lev="K", T_sfc="K", h2o="mol mol-1", co2="mol mol-1", tsi="W m-2",
                     emissivity="1", albedo="1", mu0="1")
        long = dict(h2o="H2O mole fraction relative to dry air", co2="CO2 mole fraction relative to dry air",
                    mu0="cosine of the solar zenith angle", tsi="total solar irradiance",
                    sw_up_h2o_only="as sw_up, without CO2", sw_down_h2o_only="as sw_down, without CO2")
        for v in ds.data_vars:
            ds[v].attrs = {"units": units.get(v, "W m-2"), **({"long_name": long[v]} if v in long else {})}
        ds.attrs = dict(
            title=f"RTE-RRTMGP clear-sky fluxes for the {case.upper()} columns, with only H2O and CO2 absorbing",
            source=f"RTE-RRTMGP commit {commit}, rrtmgp-data v1.9.3 (g128 longwave, g112 shortwave); states from "
                   "earth-system-radiation/rte-examples v0.2.0",
            gases="H2O (lines, self and foreign continuum) and CO2; all other gases zero. Rayleigh scattering on.",
            columns="100 RFMIP-IRF sites (Pincus et al. 2016, doi:10.5194/gmd-9-3447-2016)" if case == "rfmip" else
                    "moist adiabats, surface temperature 273 to 304 K, 50% relative humidity",
            vertical="index 0 is the top of the atmosphere", made_with="scripts/make_reference.py")
        out = out_dir / f"rrtmgp_h2o_co2_{case}.nc"
        ds.to_netcdf(out, encoding={v: {"zlib": True, "complevel": 4, "dtype": "float32"} for v in ds.data_vars if ds[v].ndim > 1})
        print(f"wrote {out} ({out.stat().st_size / 1e3:.0f} kB)")


if __name__ == "__main__":
    main(*sys.argv[1:3])
