# python_SSM

The Simple Spectral Model (SSM) of atmospheric radiation in `numpy` and `xarray`: longwave and shortwave fluxes and heating rates from a spectroscopy simple enough to write on one page.

**Start with the notebook:** [notebooks/python_SSM_demo.ipynb](notebooks/python_SSM_demo.ipynb) explains the physics step by step, compares the model with RTE-RRTMGP and times it.

**Documentation:** [docs/](docs/README.md) covers inputs and options, every equation with the function that computes it, and how the shortwave solver uses Meador and Weaver (1980).

## Use

```bash
git clone https://github.com/AndrewILWilliams/python_SSM
pip install -e "python_SSM[notebook]"
```

```python
import python_SSM as ssm

model = ssm.SSM()                                                  # 41 longwave and 41 shortwave points
column = ssm.moist_adiabat(T_sfc=290, rh=0.7, co2=280e-6).assign(mu0=0.5, albedo=0.1)
out = model(column)                                                # Dataset: lw_up, lw_down, lw_heating, sw_up, ...
```

To use your own columns, pass an `xarray.Dataset` with `p_lay`, `T_lay`, `h2o` on dimension `layer`, `p_lev`, `T_lev` on dimension `level`, and `T_sfc` and `co2`. Index 0 is the top of the atmosphere. Other dimensions are carried through. `python_SSM/atmosphere.py` lists units and optional inputs.

## What is in the model

| | Representation | Values from |
|---|---|---|
| Longwave H₂O lines | 3 exponentials | RTE-RRTMGP's SSM, [PR #379](https://github.com/earth-system-radiation/rte-rrtmgp/pull/379) (commit `23cb3e2`) |
| Longwave CO₂ lines | 1 exponential | same |
| Longwave H₂O continuum | piecewise uniform, 2 ranges | [Williams (2026)](https://arxiv.org/abs/2508.09353), Table 1 |
| Shortwave H₂O lines | 1 exponential | RTE-RRTMGP's SSM, PR #379 |
| Rayleigh scattering | analytic | Hansen and Travis (1974) |
| Clouds | grey, one set of constants for liquid and ice | RTE-RRTMGP's SSM (see note) |

- **Longwave solver:** no scattering, one angle, source linear in optical depth within each layer.
- **Shortwave solver:** delta-Eddington scaling, the exact two-stream solution for layers with uniform properties ([Meador and Weaver 1980](docs/meador_weaver_1980.md)), and the adding method ([Shonk and Hogan 2008](docs/equations.md#stacking-the-layers)).
- Both follow the choices made in RTE ([Pincus et al. 2019](https://doi.org/10.1029/2019MS001621), Sect. 2.2).
- **Wavenumbers:** by default the spacing is inversely proportional to |d ln τ / dν| of a reference column, computed once when the model is created. `SSM(grid="uniform")` spaces them evenly.
- **Changing the spectroscopy:** `SSM(spectroscopy=dataclasses.replace(ssm.Spectroscopy(), lw_co2=((110, 667, 14),)))`.

*Cloud note:* that code multiplies cloud coefficients by 1000 with water paths in g m⁻². Here the shortwave extinction is its effective value, 100 m² kg⁻¹, and the longwave absorption is its documented value, 50 m² kg⁻¹.

## Accuracy

The coefficients have not been tuned to these cases. This is SSM minus RTE-RRTMGP ([Pincus et al. 2019](https://doi.org/10.1029/2019MS001621)) with the same gases (mean, then rms, in W m⁻²):

| | RFMIP, 100 sites × 4 experiments | RCE, 273–304 K × 2 CO₂ levels |
|---|---|---|
| Outgoing longwave | +15.6, 16.5 | +19.1, 19.6 |
| Surface downward longwave | −13.4, 14.4 | −16.5, 16.7 |
| Reflected shortwave | +15.9, 17.6 | +15.2, 15.2 |
| Surface downward shortwave | +36.7, 42.5 | +47.4, 47.7 |

There is no ozone, and no CO₂ absorption in the shortwave.

## Reference data

`data/rrtmgp_h2o_co2_rfmip.nc` and `data/rrtmgp_h2o_co2_rce.nc` hold the atmospheric states and RTE-RRTMGP's clear-sky fluxes with **only H₂O and CO₂ absorbing**. Variables ending in `_h2o_only` are a shortwave run without CO₂, which is what the SSM's shortwave represents. `scripts/make_reference.py` remakes them. The states come from [rte-examples](https://github.com/earth-system-radiation/rte-examples) (RFMIP: Pincus et al. 2016, [doi:10.5194/gmd-9-3447-2016](https://doi.org/10.5194/gmd-9-3447-2016)).

## Tests

`pip install -e ".[test]" && pytest`. Among other things, they check that the solvers reproduce RTE-RRTMGP's own Fortran SSM within 0.03 W m⁻² when given its settings, and that the adding method matches a direct matrix solve.
