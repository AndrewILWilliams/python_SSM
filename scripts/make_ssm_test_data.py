"""Make tests/rte_ssm.nc: fluxes from RTE-RRTMGP's own Fortran SSM, to check this package against.

python scripts/make_ssm_test_data.py build     (build as in make_reference.py)
Uses ten RFMIP columns with ozone set to zero. That code has no continuum and no Rayleigh scattering.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import netCDF4
import numpy as np
import xarray as xr

build, tmp = Path(sys.argv[1]).resolve(), Path(tempfile.mkdtemp())
exe = next(p for p in (build / "examples/rte-examples").rglob("rte_examples") if p.is_file())
path = tmp / "states.nc"
subprocess.run(["cp", build / "rte-examples-data/rfmip-states.nc", path], check=True)
with netCDF4.Dataset(path, "a") as d:
    d["o3"][:] = 0
s = xr.open_dataset(path, decode_times=False)
out = {}
for band in ("lw", "sw"):
    subprocess.run([exe, "8", "ssm", band, path, tmp / f"{band}.nc"], check=True, capture_output=True)
    out[band] = xr.open_dataset(tmp / f"{band}.nc")
v, c = 0, slice(0, 100, 10)
lay = lambda a: (("column", "layer"), np.asarray(a, float).T)
lev = lambda a: (("column", "level"), np.asarray(a, float).T)
sfc = lambda a: ("column", np.asarray(a, float))
xr.Dataset(dict(
    p_lay=lay(s.pres_layer[:, c]), p_lev=lev(s.pres_level[:, c]), T_lay=lay(s.temp_layer[v, :, c]), T_lev=lev(s.temp_level[v, :, c]),
    h2o=lay(s.h2o[v, :, c]), co2=((), float(s.co2[v])), T_sfc=sfc(s.surface_temperature[v, c]),
    emissivity=sfc(s.surface_emissivity[v, c]), albedo=sfc(s.surface_albedo[v, c]),
    mu0=sfc(np.cos(np.deg2rad(s.solar_zenith_angle[v, c].astype(float)))),
    lw_up=lev(out["lw"].lw_flux_up[v, :, c]), lw_down=lev(out["lw"].lw_flux_dn[v, :, c]),
    sw_up=lev(out["sw"].sw_flux_up[v, :, c]), sw_down=lev(out["sw"].sw_flux_dn[v, :, c]),
), attrs=dict(source="Fortran SSM in RTE-RRTMGP commit dc7f0d9, RFMIP present-day columns, ozone set to zero")
).to_netcdf("tests/rte_ssm.nc")
