# Using the model

```python
import python_SSM as ssm

model = ssm.SSM()              # create once: this builds the spectral grids
out = model(ds)                # longwave, plus shortwave if ds holds mu0
```

`model.longwave(ds)` and `model.shortwave(ds)` run one part alone.

## Input

An `xarray.Dataset`. **Index 0 of `layer` and `level` is the top of the atmosphere,** and there is one more level than layers. Any other dimensions are carried through, and variables that lack one are repeated along it.

| Variable | Vertical dimension | Units | If missing |
|---|---|---|---|
| `p_lay`, `T_lay` | `layer` | Pa, K | required |
| `h2o` | `layer` | mole fraction, relative to dry air | required |
| `p_lev`, `T_lev` | `level` | Pa, K | required |
| `T_sfc` | | K | required |
| `co2` | | mole fraction (280 ppm is `280e-6`) | required |
| `mu0` | | cosine of the solar zenith angle | no shortwave |
| `albedo` | | surface, shortwave | 0 |
| `emissivity` | | surface, longwave | 1 |
| `tsi` | | W m⁻² | 1360 |
| `cloud_path` | `layer` | in-cloud water path, kg m⁻² | no cloud |
| `cloud_fraction` | | fraction of the column that is overcast | 1 |

From specific humidity `q`, with the molar masses used here: `h2o = q / (1 - q) * 0.029 / 0.018`.

Temperatures must lie between 100 and 400 K. Where `mu0` is zero or negative, the shortwave fluxes are zero.

`ssm.moist_adiabat(T_sfc, rh, co2)` makes idealised columns, and `ssm.cloud_layer(ds, p_top, p_base, water_path)` makes a `cloud_path`.

## Output

| Variable | Dimension | Units |
|---|---|---|
| `lw_up`, `lw_down`, `sw_up`, `sw_down` | `level` | W m⁻² |
| `sw_direct` (the part of `sw_down` that was never scattered, or only by the cloud's forward peak) | `level` | W m⁻² |
| `lw_heating`, `sw_heating` | `layer` | K day⁻¹ |
| the same with `_clear` added, if there is cloud | | |
| `lw_up_nu` and so on, with `spectral=True` | `level`, `nu_lw` or `nu_sw` | W m⁻² per cm⁻¹ |

## Options

| Argument of `SSM` | Default | Meaning |
|---|---|---|
| `n_lw`, `n_sw` | 41 | number of wavenumber points |
| `grid` | `"optical_depth"` | spacing that follows the slope of a reference column's optical depth, or `"uniform"` |
| `reference_column` | 290 K moist adiabat | one-column dataset used to build the default grid |
| `lw_grid`, `sw_grid` | | your own `SpectralGrid`, which overrides `grid` |
| `spectroscopy` | `Spectroscopy()` | all gas and Rayleigh parameters |
| `clouds` | `CloudOptics()` | the four cloud constants |
| `planck_source` | `"interval"` | integrate the Planck function over each interval, or `"point"` to match RTE-RRTMGP's SSM |

## Changing the spectroscopy

```python
from dataclasses import replace

wider = replace(ssm.Spectroscopy(), lw_co2=((110.0, 667.0, 14.0),))      # (strength, centre, width)
test = ssm.SSM(spectroscopy=wider, lw_grid=model.lw, sw_grid=model.sw)
```

Pass the original model's grids when you compare two versions. The default grid depends on the spectroscopy, so otherwise part of the difference comes from the grid.

You can use any number of exponentials for each gas, and any number of continuum ranges:

```python
replace(ssm.Spectroscopy(), continuum=(0.01, 0.004, 0.0002), continuum_edges=(500.0, 1700.0))
```

## Matching RTE-RRTMGP's Fortran SSM

```python
spec = ssm.Spectroscopy(lw_h2o=((282.0, 0.0, 64.0), (24.0, 1600.0, 52.0)), continuum=(0.0, 0.0), rayleigh=False)
fortran = ssm.SSM(spectroscopy=spec, planck_source="point",
                  lw_grid=ssm.rte_rrtmgp_grid("lw"), sw_grid=ssm.rte_rrtmgp_grid("sw"))
```

This gives the settings of its main branch in December 2026, without ozone. Clear-sky fluxes agree within 0.03 W m⁻² (`tests/test_ssm.py`).
