"""The code against the equations printed in Meador and Weaver (1980), as docs/meador_weaver_1980.md says they correspond."""
import numpy as np
import pytest

from python_SSM.shortwave import delta_scale, two_stream_layer


@pytest.fixture(scope="module")
def layer():
    r = np.random.default_rng(3)
    n = 20000
    tau, w, g, mu0 = 10 ** r.uniform(-2, 1, n), r.uniform(0.05, 0.999, n), r.uniform(0, 0.5, n), r.uniform(0.05, 1, n)
    g1, g2, g3 = (8 - w * (5 + 3 * g)) / 4, 3 * w * (1 - g) / 4, (2 - 3 * mu0 * g) / 4
    k = np.sqrt(g1**2 - g2**2)                                                          # Eq. 18
    ok = abs(1 - k * mu0) > 1e-2                                                        # away from the 0/0
    return [x[ok] for x in (tau, w, g, mu0, g1, g2, g3, 1 - g3, k)]


def test_direct_beam_eqs_14_and_15(layer):
    tau, w, g, mu0, g1, g2, g3, g4, k = layer
    a1, a2 = g1 * g4 + g2 * g3, g1 * g3 + g2 * g4                                       # Eqs. 16, 17
    ep, em, beam = np.exp(k * tau), np.exp(-k * tau), np.exp(-tau / mu0)
    D = (1 - k**2 * mu0**2) * ((k + g1) * ep + (k - g1) * em)
    R = w / D * ((1 - k * mu0) * (a2 + k * g3) * ep - (1 + k * mu0) * (a2 - k * g3) * em - 2 * k * (g3 - a2 * mu0) * beam)
    T = beam * (1 - w / D * ((1 + k * mu0) * (a1 + k * g4) * ep - (1 - k * mu0) * (a1 - k * g4) * em
                             - 2 * k * (g4 + a1 * mu0) / beam))
    _, _, R0, T0, t0 = two_stream_layer(tau, w, g, mu0)
    np.testing.assert_allclose(R0, mu0 * R, atol=1e-9)                                  # per unit flux normal to the beam
    np.testing.assert_allclose(T0, mu0 * (T - beam), atol=1e-9)                         # their T includes the direct beam
    np.testing.assert_allclose(t0, beam, atol=1e-15)


def test_diffuse_light_eqs_25_and_26(layer):
    tau, w, g, mu0, g1, g2, g3, g4, k = layer
    d = k + g1 + (k - g1) * np.exp(-2 * k * tau)
    R, T, *_ = two_stream_layer(tau, w, g, mu0)
    np.testing.assert_allclose(R, g2 * (1 - np.exp(-2 * k * tau)) / d, atol=1e-12)
    np.testing.assert_allclose(T, 2 * k * np.exp(-k * tau) / d, atol=1e-12)


def test_no_absorption_eqs_24_and_29():
    tau, g, mu0 = np.array([0.01, 1.0, 30.0]), 0.46, 0.6
    g1, g3 = 0.75 * (1 - g), (2 - 3 * mu0 * g) / 4
    R, T, R0, T0, t0 = two_stream_layer(tau, 1.0, g, mu0)
    np.testing.assert_allclose(R0 / mu0, (g1 * tau + (g3 - g1 * mu0) * (1 - np.exp(-tau / mu0))) / (1 + g1 * tau), rtol=1e-4)
    np.testing.assert_allclose(R, g1 * tau / (1 + g1 * tau), rtol=1e-4)
    np.testing.assert_allclose(R + T, 1, rtol=1e-4)
    np.testing.assert_allclose(R0 + T0 + mu0 * t0, mu0, rtol=1e-4)


def test_pifm_is_eddington_plus_a_quarter_of_the_absorption():
    w, g = np.meshgrid(np.linspace(0, 1, 11), np.linspace(0, 0.9, 10))
    np.testing.assert_allclose((8 - w * (5 + 3 * g)) / 4, (7 - w * (4 + 3 * g)) / 4 + (1 - w) / 4, atol=1e-14)
    np.testing.assert_allclose(3 * w * (1 - g) / 4, -(1 - w * (4 - 3 * g)) / 4 + (1 - w) / 4, atol=1e-14)


def test_delta_scaling_keeps_gamma3_positive():
    g = np.linspace(0, 0.999, 100)
    scaled = delta_scale(1.0, 0.9, g)[2]
    np.testing.assert_allclose(scaled, g / (1 + g))
    assert ((2 - 3 * scaled) / 4 > 0.12).all()


def test_delta_scaling_leaves_diffuse_light_unchanged():
    """tau (1 - ssa) and tau ssa (1 - g) are the same before and after scaling, and R and T depend on nothing else."""
    tau, ssa, g = np.meshgrid(np.geomspace(1e-3, 100, 20), np.linspace(0, 0.9999, 20), np.linspace(0, 0.95, 10))
    before = two_stream_layer(tau, ssa, g, 0.5)[:2]
    after = two_stream_layer(*delta_scale(tau, ssa, g), 0.5)[:2]
    np.testing.assert_allclose(after, before, atol=1e-10)
