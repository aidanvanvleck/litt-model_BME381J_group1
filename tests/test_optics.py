"""
Tests for source_optics (Fresnel) and mie.

1. Fresnel at normal incidence equals ((n1-n2)/(n1+n2))^2; R -> 1 at grazing
   incidence; total internal reflection above the critical angle.
2. Single-pass transmission of a stack at normal incidence is the product of
   the interface transmissions.
"""
import numpy as np
import pytest

from litt_model import source_optics as so


def test_fresnel_limits():
    n1, n2 = 1.33, 1.58
    assert so.fresnel(n1, n2, 1.0) == pytest.approx(so.fresnel_normal(n1, n2), rel=1e-12)
    assert so.fresnel(n1, n2, 1e-9) == pytest.approx(1.0, abs=1e-6)
    # Total internal reflection: 1.58 -> 1.33 beyond asin(1.33/1.58) reflects fully.
    theta_c = np.arcsin(1.33 / 1.58)
    assert so.fresnel(1.58, 1.33, np.cos(theta_c + 0.01)) == 1.0
    assert so.fresnel(1.58, 1.33, np.cos(theta_c - 0.01)) < 1.0


def test_stack_normal_incidence_is_product():
    idx = (1.33, 1.58, 1.37)
    T = so.stack_transmission(idx, np.array([1.0]))[0]
    expect = (1 - so.fresnel_normal(1.33, 1.58)) * (1 - so.fresnel_normal(1.58, 1.37))
    assert T == pytest.approx(expect, rel=1e-12)


def test_mie_rayleigh_limit_and_population():
    """Small spheres: g -> 0 and Q_sca ~ lambda^-4. A very narrow population
    reproduces the single-sphere mu_s = f * 1.5 * Q_sca / d."""
    from litt_model import mie
    lam = np.array([600.0, 1200.0])
    d = np.array([0.02])
    Q, G = mie.mie_table(1.46, lam, d_um=d)
    assert np.all(G < 0.01)
    assert Q[0, 0] / Q[1, 0] == pytest.approx(16.0, rel=0.02)
    grid = np.geomspace(0.9, 1.1, 101)
    Qg, Gg = mie.mie_table(1.46, np.array([1064.0]), d_um=grid)
    mu, g = mie.population(Qg, Gg, 1.0, 0.001, 0.01, d_um=grid)
    Q1, G1 = mie.mie_table(1.46, np.array([1064.0]), d_um=np.array([1.0]))
    assert mu[0] == pytest.approx(0.01 * 1.5 * Q1[0, 0] / 1.0 * 1e4, rel=1e-3)
    assert g[0] == pytest.approx(G1[0, 0], abs=1e-3)


def test_catheter_loss_is_small():
    R_avg, R_norm = so.catheter_reflectance()
    assert 0.0 < R_norm < R_avg < 0.1
    # No total internal reflection from water through polycarbonate into tissue.
    assert so.stack_transmission((1.33, 1.58, 1.37), np.array([1e-6]))[0] >= 0.0
    assert 0.995 < so.net_power_factor(0.05) < 1.0
