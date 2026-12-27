"""Shortwave solver: delta-Eddington scaling, exact two-stream solution of each layer, adding method.

docs/meador_weaver_1980.md and docs/equations.md explain the formulas.
"""
import numpy as np


def delta_scale(tau, ssa, g):
    """Delta-Eddington scaling (Joseph et al. 1976): treat the forward peak, a fraction g**2, as not scattered."""
    f = g * g
    return (1 - ssa * f) * tau, (1 - f) * ssa / (1 - ssa * f), (g - f) / (1 - f)


def two_stream_layer(tau, ssa, g, mu0):
    """Exact two-stream solution for layers with uniform properties: Meador & Weaver (1980), Eqs. 14-18, 25 and 26, with
    PIFM coefficients (Zdunkowski et al. 1980), rearranged to avoid overflow and rounding error.

    Returns R, T: reflectance and transmittance for diffuse light; R0, T0: the parts of the direct beam scattered up and
    down, per unit flux normal to the beam; t0: the direct beam's own transmittance.
    """
    g1 = (8 - ssa * (5 + 3 * g)) / 4
    g2 = 3 * ssa * (1 - g) / 4
    g3 = (2 - 3 * mu0 * g) / 4
    g4 = 1 - g3
    a1, a2 = g1 * g4 + g2 * g3, g1 * g3 + g2 * g4
    lam = np.sqrt(np.maximum((g1 - g2) * (g1 + g2), 1e-12))
    mu = np.where(np.abs(1 - lam * mu0) < 1e-7, mu0 * (1 + 1e-6), mu0)     # step off a removable singularity
    d, m1 = -np.expm1(-tau / mu), -np.expm1(-lam * tau)     # expm1 keeps thin layers accurate
    t0, e = 1 - d, 1 - m1
    e2 = e * e
    m2 = m1 * (1 + e)                                       # 1 - e**2
    denom = lam * (1 + e2) + g1 * m2
    R, T = g2 * m2 / denom, 2 * lam * e / denom
    c = mu * ssa / (denom * (1 - (lam * mu) ** 2))
    R0 = c * ((a2 - mu * lam**2 * g3) * m2 + lam * (g3 - mu * a2) * (m1 * m1 + 2 * e * d))
    T0 = c * (lam * (g4 + mu * a1) * (d * (1 + e2) - m1 * m1) - t0 * (a1 + mu * lam**2 * g4) * m2)
    R0 = np.clip(R0, 0, mu * d)                             # a layer cannot scatter more than it takes from the beam
    return R, T, R0, np.clip(T0, 0, mu * d - R0), t0


def solve_shortwave(tau, ssa, g, mu0, normal_flux, albedo):
    """Up, total down and direct down fluxes at levels, by the adding method: Shonk & Hogan (2008), Eqs. 8-12.

    tau, ssa, g: (nlay, ...); mu0, normal_flux (flux normal to the beam at the top), albedo: (...). Index 0 is the top.
    """
    nlay = tau.shape[0]
    R, T, R0, T0, t0 = two_stream_layer(tau, ssa, g, mu0)
    S = np.empty((nlay + 1,) + tau.shape[1:])               # direct beam
    S[0] = normal_flux
    for k in range(nlay):
        S[k + 1] = S[k] * t0[k]
    A, Q, beta = np.empty_like(S), np.empty_like(S), np.empty_like(tau)
    A[nlay], Q[nlay] = albedo, albedo * mu0 * S[nlay]
    for k in reversed(range(nlay)):                         # up: albedo and upward source of everything below
        beta[k] = 1 / (1 - A[k + 1] * R[k])                 # all the bounces between layer k and what lies below
        A[k] = R[k] + T[k] ** 2 * A[k + 1] * beta[k]
        Q[k] = R0[k] * S[k] + T[k] * beta[k] * (Q[k + 1] + A[k + 1] * T0[k] * S[k])
    diffuse = np.zeros_like(S)
    for k in range(nlay):                                   # down: fill in the fluxes
        diffuse[k + 1] = beta[k] * (T[k] * diffuse[k] + R[k] * Q[k + 1] + T0[k] * S[k])
    direct = mu0 * S
    return A * diffuse + Q, diffuse + direct, direct
