"""Make docs/two_stream_albedo.png: the two-stream layer solution against an accurate many-angle calculation.

The cases are those of Figs. 1 and 5 of Meador and Weaver (1980): one layer with a Henyey-Greenstein phase function,
g = 0.75, over a black surface.   python scripts/plot_two_stream.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from python_SSM.shortwave import delta_scale, two_stream_layer


def accurate_albedo(tau, ssa, g, n=48, doublings=30):
    """Plane albedo from the doubling method with n angles per hemisphere: returns cosines and albedos."""
    x, w = np.polynomial.legendre.leggauss(n)
    mu, w = (x + 1) / 2, w / 2
    legendre = lambda m: np.polynomial.legendre.legvander(m, 2 * n - 1) * np.sqrt(2 * np.arange(2 * n) + 1)
    c = g ** np.arange(2 * n)                                   # azimuth-averaged Henyey-Greenstein, as in their Eq. 3
    same, opposite = (legendre(mu) * c) @ legendre(mu).T, (legendre(mu) * c) @ legendre(-mu).T
    thin = tau / 2**doublings                                   # start from a layer so thin that it scatters at most once
    scatter = ssa * thin * w / (2 * mu[:, None])
    R, T, one = scatter * opposite, scatter * same + np.diag(np.exp(-thin / mu)), np.eye(n)
    for _ in range(doublings):                                  # put two copies of the layer together
        bounce = np.linalg.inv(one - R @ R)
        R, T = R + T @ bounce @ R @ T, T @ bounce @ T
    return mu, (mu * w) @ R / (mu * w)


def two_stream_albedo(tau, ssa, g, mu0, scaled=True):
    return two_stream_layer(*(delta_scale(tau, ssa, g) if scaled else (tau, ssa, g)), mu0)[2] / mu0


def main():
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
    fig, ax = plt.subplots(2, 4, figsize=(11, 5.6), sharex=True, sharey="row", layout="constrained")
    mu0 = np.linspace(0.02, 1, 200)
    for row, ssa in zip(ax, (1.0, 0.8)):
        for a, tau in zip(row, (0.25, 1.0, 4.0, 16.0)):
            mu, exact = accurate_albedo(tau, ssa, 0.75)
            a.axhline(0, color="0.8", lw=0.8)
            a.plot(mu, exact, color="0.4", lw=2.5, label="Accurate (many angles)")
            a.plot(mu0, two_stream_albedo(tau, ssa, 0.75, mu0, scaled=False), color="#0072B2", ls="--", label="Two-stream, no scaling")
            a.plot(mu0, two_stream_albedo(tau, ssa, 0.75, mu0), color="#D55E00", ls="-.", label="Two-stream, delta-scaled (this model)")
            a.set_title(f"$\\tau$ = {tau:g}, $\\omega$ = {ssa:g}")
            err = [np.sqrt(np.mean((two_stream_albedo(tau, ssa, 0.75, mu, s) - exact) ** 2)) for s in (False, True)]
            print(f"ssa {ssa}, tau {tau:>5}: albedo at mu0 = 1 {np.interp(1, mu, exact):.3f}; rms error unscaled {err[0]:.3f}, scaled {err[1]:.3f}; "
                  f"lowest unscaled {two_stream_albedo(tau, ssa, 0.75, mu0, False).min():.3f}")
        row[0].set_ylabel("Albedo of the layer")
    for a in ax[1]:
        a.set_xlabel("Cosine of zenith angle, $\\mu_0$")
    fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside lower center", ncols=3)
    fig.savefig(Path(__file__).resolve().parents[1] / "docs" / "two_stream_albedo.png", dpi=150)


if __name__ == "__main__":
    main()
