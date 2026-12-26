from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

import python_SSM as ssm
from python_SSM.longwave import DIFFUSIVITY, solve_longwave
from python_SSM.shortwave import delta_scale, solve_shortwave, two_stream_layer

SIGMA = 5.67051e-8


@pytest.fixture(scope="module")
def columns():
    return ssm.moist_adiabat([270.0, 290.0, 310.0]).assign(mu0=0.5, albedo=0.1)


def test_matches_fortran_ssm():
    """Same physics and grid as RTE-RRTMGP's SSM (its main branch has two H2O exponentials, no continuum, no Rayleigh)."""
    ref = xr.open_dataset(Path(__file__).parent / "rte_ssm.nc")
    spec = ssm.Spectroscopy(lw_h2o=((282.0, 0.0, 64.0), (24.0, 1600.0, 52.0)), continuum=(0.0, 0.0), rayleigh=False)
    model = ssm.SSM(spectroscopy=spec, lw_grid=ssm.rte_rrtmgp_grid("lw"), sw_grid=ssm.rte_rrtmgp_grid("sw"), planck_source="point")
    out = model(ref)
    for v in ("lw_up", "lw_down", "sw_up", "sw_down"):
        assert abs(out[v] - ref[v]).max() < 0.03, v


def test_isothermal_enclosure():
    """Air, surface and incoming radiation at one temperature: nothing changes along the path."""
    tau, B = np.random.default_rng(0).uniform(0, 3, (20, 5)), np.full((21, 5), 7.0)
    up, down = solve_longwave(tau, B[1:], B, B[0], 1.0)
    np.testing.assert_allclose(up, 7.0)
    np.testing.assert_allclose(down[-1], 7.0 * (1 - np.exp(-DIFFUSIVITY * tau.sum(0))))


def test_planck_closure():
    T = np.array([200.0, 250.0, 300.0])
    grid = ssm.uniform_grid(50, "lw")
    np.testing.assert_allclose(grid.planck_fractions(T).sum(-1), SIGMA * T**4, rtol=2e-3)


def test_adding_equals_matrix_solve():
    r = np.random.default_rng(1)
    for _ in range(50):
        n, mu0, alb = 6, r.uniform(0.05, 1), r.uniform(0, 1)
        tau, w, g = 10 ** r.uniform(-4, 1, n), r.uniform(0, 1, n), r.uniform(0, 0.8, n)
        R, T, R0, T0, t0 = two_stream_layer(tau, w, g, mu0)
        S = np.r_[1.0, np.cumprod(t0)]
        M, b = np.zeros((2 * n + 2, 2 * n + 2)), np.zeros(2 * n + 2)      # unknowns U0, D0, U1, D1, ...
        M[0, 1] = 1
        for k in range(n):
            M[2 * k + 1, [2 * k, 2 * k + 2, 2 * k + 1]], b[2 * k + 1] = [1, -T[k], -R[k]], R0[k] * S[k]
            M[2 * k + 2, [2 * k + 3, 2 * k + 1, 2 * k + 2]], b[2 * k + 2] = [1, -T[k], -R[k]], T0[k] * S[k]
        M[-1, [-2, -1]], b[-1] = [1, -alb], alb * mu0 * S[-1]
        x = np.linalg.solve(M, b)
        up, down, direct = solve_shortwave(tau, w, g, mu0, 1.0, alb)
        np.testing.assert_allclose(up, x[::2], atol=1e-12)
        np.testing.assert_allclose(down - direct, x[1::2], atol=1e-12)


def test_layer_solution_satisfies_two_stream_equations():
    """Integrate the two-stream equations numerically through one layer and compare."""
    from scipy.integrate import solve_bvp
    tau, w, g, mu0 = 1.3, 0.9, 0.4, 0.6
    g1, g2, g3 = (8 - w * (5 + 3 * g)) / 4, 3 * w * (1 - g) / 4, (2 - 3 * mu0 * g) / 4
    beam = lambda t: np.exp(-t / mu0)
    f = lambda t, y: np.array([g1 * y[0] - g2 * y[1] - w * g3 * beam(t), g2 * y[0] - g1 * y[1] + w * (1 - g3) * beam(t)])
    s = solve_bvp(f, lambda a, b: np.array([a[1], b[0]]), np.linspace(0, tau, 50), np.zeros((2, 50)), tol=1e-9)
    _, _, R0, T0, _ = two_stream_layer(tau, w, g, mu0)
    np.testing.assert_allclose([R0, T0], [s.y[0, 0], s.y[1, -1]], rtol=1e-6)


def test_conservative_scattering_conserves_energy():
    shape = (30, 4)
    tau = np.random.default_rng(2).uniform(0, 1, shape)
    up, down, _ = solve_shortwave(*delta_scale(tau, np.ones(shape), np.full(shape, 0.85)), 0.5, 1.0, 0.3)
    np.testing.assert_allclose(down - up, (down - up)[:1].repeat(31, 0), rtol=1e-4)


@pytest.mark.parametrize("grid", ["optical_depth", "uniform"])
def test_grids(grid, columns):
    m = ssm.SSM(grid=grid)
    for g, (lo, hi) in ((m.lw, (0, 3500)), (m.sw, (0, 50000))):
        assert g.edges[0] == lo and g.edges[-1] == hi and np.all(g.dnu > 0)
    exact = ssm.SSM(2000, 1000, grid="uniform")(columns)
    out = m(columns)
    assert abs(out.lw_up - exact.lw_up).max() < 6 and abs(out.sw_down - exact.sw_down).max() < 1


def test_optical_depth_grid_has_equal_steps_in_log_tau():
    spec, col = ssm.Spectroscopy(), ssm.moist_adiabat()
    g = ssm.optical_depth_grid(41, "lw", spec)
    fine = [np.linspace(a, b, 2001) for a, b in zip(g.edges[:-1], g.edges[1:])]
    steps = [np.abs(np.diff(np.log(ssm.column_optical_depth(col, f, "lw", spec)))).sum() for f in fine]
    np.testing.assert_allclose(steps, np.mean(steps), rtol=2e-2)


def test_any_dimensions_and_night(columns):
    m = ssm.SSM()
    ds = columns.assign(co2=("gas", [280e-6, 560e-6]), mu0=("time", [0.5, 0.0, -0.3]))
    out = m(ds)
    assert out.lw_up.sizes == {"column": 3, "gas": 2, "level": 61}
    np.testing.assert_allclose(out.lw_up.isel(gas=0), m.longwave(columns).lw_up)
    np.testing.assert_allclose(out.sw_up.isel(gas=1, time=0).transpose("column", "level"), m.shortwave(columns).sw_up)
    assert np.all(out.sw_down.isel(time=[1, 2]) == 0) and not any(out[v].isnull().any() for v in out)


def test_clouds(columns):
    m = ssm.SSM()
    c = columns.assign(cloud_path=ssm.cloud_layer(columns, 700e2, 850e2, 0.05))
    clear, half, full = m(columns), m(c.assign(cloud_fraction=0.5)), m(c)
    np.testing.assert_allclose(half.sw_up, (clear.sw_up + full.sw_up) / 2)
    np.testing.assert_allclose(full.lw_up_clear, clear.lw_up)
    assert (full.sw_up[:, 0] > clear.sw_up[:, 0]).all() and (full.lw_up[:, 0] < clear.lw_up[:, 0]).all()
    none = m(columns.assign(cloud_path=0 * c.cloud_path))
    np.testing.assert_allclose(none.sw_up, clear.sw_up, rtol=1e-10)


def test_spectral_output_sums_to_broadband(columns):
    m = ssm.SSM()
    out = m(columns, spectral=True)
    np.testing.assert_allclose((out.lw_up_nu * m.lw.dnu).sum("nu_lw"), out.lw_up)
    np.testing.assert_allclose(out.lw_up, m(columns).lw_up)


def test_wrong_way_up_is_refused(columns):
    with pytest.raises(ValueError):
        ssm.SSM()(columns.isel(level=slice(None, None, -1)))


def test_replace_spectroscopy(columns):
    """Use one grid for both, because the default grid depends on the spectroscopy."""
    m = ssm.SSM()
    dry = ssm.SSM(spectroscopy=replace(ssm.Spectroscopy(), continuum=(0.0, 0.0)), lw_grid=m.lw, sw_grid=m.sw)
    assert (dry(columns).lw_up[:, 0] > m(columns).lw_up[:, 0]).all()
