"""
Tests for the 1D Monte Carlo mode and the coupled driver.

1. 1D Monte Carlo (infinite line source) matches the diffusion-theory
   line-source solution, the same check as the 2D test but exact geometry.
2. Negative control: dynamic with coagulated == native reproduces the static
   run exactly (same seed), and never re-runs Monte Carlo.
3. Positive control: exaggerated scattering triggers Monte Carlo re-runs and
   pulls absorption toward the fiber (absorption centroid moves inward).
"""
import numpy as np
from scipy.special import k0

from litt_model import params, properties
from litt_model.grid import Grid
from litt_model.monte_carlo import run_mc
from litt_model.simulate import simulate

NAT = params.optical_props(1064)


def test_1d_mc_matches_line_source_diffusion():
    grid = Grid.radial(r_c=0.05e-3, r_max=25e-3, dr=0.25e-3, diffuser_length=10e-3)
    res = run_mc(grid, NAT["mu_a"], NAT["mu_s"], NAT["g"], 0.0,
                 power_W=1.0, diffuser_length=10e-3, n_photons=200_000, seed=3)
    r = grid.r_centers
    D = 1.0 / (3.0 * (NAT["mu_a"] + params.reduced_scattering(NAT)))
    mueff = np.sqrt(NAT["mu_a"] / D)
    phi = (1.0 / 10e-3) * k0(mueff * r) / (2 * np.pi * D)
    w = (r > 4e-3) & (r < 12e-3)
    err = np.abs(res.fluence[w, 0] - phi[w]) / phi[w]
    assert np.median(err) < 0.05
    # Photons cannot leave through the ends in 1D; only a little light
    # reaches the outer radial boundary at 25 mm.
    assert res.frac_escaped < 0.01
    assert res.energy_balance == np.float64(res.energy_balance)  # finite
    assert abs(res.energy_balance - 1.0) < 0.01


def _short_run(**kw):
    grid = Grid.radial(r_c=0.775e-3, r_max=20e-3, dr=0.2e-3)
    return simulate(grid, 1064, power_W=8.0, time_s=30.0,
                    n_photons=40_000, seed=2, mc_update_interval=5.0, **kw)


def test_negative_control_reproduces_static():
    static = _short_run()
    neg = _short_run(dynamic=True, coag=NAT)
    assert neg.n_mc_runs == 1
    assert np.array_equal(static.T_final, neg.T_final)
    assert np.array_equal(static.omega_d, neg.omega_d)


def test_cooldown_grows_lesion_and_brackets_coolant():
    """After laser-off: damage only grows, tissue cools, and a stopped coolant
    (insulated wall) leaves the tissue hotter and the lesion at least as large
    as flowing coolant."""
    off = _short_run()
    on = _short_run(cooldown_s=60.0, cooldown_coolant=True)
    ins = _short_run(cooldown_s=60.0, cooldown_coolant=False)
    i_off = int(np.argmin(np.abs(on.t - 30.0)))
    for run in (on, ins):
        assert np.all(np.diff(run.lesion_radius_t) >= -1e-12)   # never shrinks
        assert run.T_peak[-1] < run.T_peak[i_off]                # cools down
        assert run.lesion["diameter_mm"] >= off.lesion["diameter_mm"] - 0.01
    assert ins.T_final[0].max() > on.T_final[0].max() + 1.0     # wall side hotter
    assert ins.lesion["diameter_mm"] >= on.lesion["diameter_mm"] - 1e-9


def test_vaporization_caps_temperature():
    """A hot 1D run: with vaporization the tissue holds near 100 C (until it
    dries) and boils some water; without it, it runs well past 100 C."""
    grid = Grid.radial(r_c=0.775e-3, r_max=20e-3, dr=0.2e-3)
    kw = dict(power_W=30.0, time_s=30.0, n_photons=40_000, seed=2)
    dry = simulate(grid, 1064, **kw)
    wet = simulate(grid, 1064, vaporization=True, **kw)
    assert dry.T_max_field.max() > 105.0
    assert wet.vapor_energy_J > 0.0
    assert wet.T_max_field.max() < dry.T_max_field.max()
    assert np.all((wet.vapor_frac >= 0.0) & (wet.vapor_frac <= 1.0))
    # Off by default: the default run boiled nothing.
    assert dry.vapor_energy_J == 0.0 and not dry.vapor_frac.any()


def test_positive_control_moves_absorption_inward():
    pos = _short_run(dynamic=True, coag=properties.exaggerated_coag(NAT))
    assert pos.n_mc_runs > 1
    assert pos.mc_absorption_centroid[-1] < pos.mc_absorption_centroid[0]
