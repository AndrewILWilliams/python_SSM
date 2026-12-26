"""Longwave solver: absorption and emission, no scattering, one angle."""
import numpy as np

DIFFUSIVITY = 1 / 0.6096748751      # secant of the single quadrature angle, as in RTE


def solve_longwave(tau, B_lay, B_lev, B_sfc, emissivity):
    """Up and down fluxes at levels, from the exact solution of each layer with a source linear in optical depth.

    tau, B_lay: (nlay, ...); B_lev: (nlay + 1, ...); B_sfc, emissivity: (...). Index 0 is the top.
    """
    nlay = tau.shape[0]
    x = DIFFUSIVITY * tau
    absorbed = -np.expm1(-x)                        # 1 - t
    t = 1 - absorbed
    thin = x < 1e-3
    phi = 2 * np.where(thin, x * (0.5 - x / 3), absorbed / np.where(thin, 1.0, x) - t)
    down, up = np.zeros_like(B_lev), np.empty_like(B_lev)
    for k in range(nlay):
        down[k + 1] = down[k] * t[k] + absorbed[k] * B_lev[k + 1] + phi[k] * (B_lay[k] - B_lev[k + 1])
    up[nlay] = emissivity * B_sfc + (1 - emissivity) * down[nlay]
    for k in reversed(range(nlay)):
        up[k] = up[k + 1] * t[k] + absorbed[k] * B_lev[k] + phi[k] * (B_lay[k] - B_lev[k])
    return up, down
