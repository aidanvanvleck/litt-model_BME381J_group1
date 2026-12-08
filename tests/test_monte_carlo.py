"""
Verification tests for the Monte Carlo module.

Run from the project root:   python -m pytest -v tests/

1. Energy conservation: tissue + coolant + escaped = launched power.
2. Diffusion theory: far from a long line source in uniform tissue, fluence
   at the midplane must follow the analytic solution
       phi(r) = (P/L) * K0(mu_eff r) / (2 pi D),  D = 1 / (3 (mu_a + mu_s'))
3. Reproducibility: the same seed gives the same answer.
4. Feedback sanity (positive-control style): a high-scattering shell around
   the catheter must reduce the fluence outside it.
"""
import numpy as np
import pytest
from scipy.special import k0

from litt_model import params
from litt_model.grid import Grid
from litt_model.monte_carlo import run_mc

P_1064 = params.optical_props(1064)


def test_energy_conservation():
    grid = Grid()
    res = run_mc(grid, P_1064["mu_a"], P_1064["mu_s"], P_1064["g"],
                 params.water_mu_a(1064), power_W=1.0,
                 diffuser_length=10e-3, n_photons=100_000, seed=3)
    assert res.energy_balance == pytest.approx(1.0, abs=0.01)
    assert res.frac_tissue > 0.9  # domain is large; little should escape


def diffusion_line_source(r, mu_a, mu_s_prime, power_per_length):
    D = 1.0 / (3.0 * (mu_a + mu_s_prime))
    mu_eff = np.sqrt(mu_a / D)
    return power_per_length * k0(mu_eff * r) / (2.0 * np.pi * D)


def test_matches_diffusion_theory_far_from_source():
    # Long diffuser so the midplane looks like an infinite line source;
    # tiny, non-absorbing catheter so it does not perturb the field.
    L = 40e-3
    grid = Grid(r_c=0.05e-3, r_max=25e-3, z_max=40e-3, dr=0.25e-3, dz=0.5e-3)
    res = run_mc(grid, P_1064["mu_a"], P_1064["mu_s"], P_1064["g"],
                 mu_a_coolant=0.0, power_W=1.0, diffuser_length=L,
                 n_photons=400_000, seed=11)

    # Average the fluence over |z| < 2 mm to cut Monte Carlo noise.
    zmask = np.abs(grid.z_centers) < 2e-3
    phi_mc = res.fluence[:, zmask].mean(axis=1)

    r = grid.r_centers
    phi_dt = diffusion_line_source(r, P_1064["mu_a"],
                                   params.reduced_scattering(P_1064), 1.0 / L)

    # Diffusion theory is valid several transport mean free paths out
    # (1/mu_s' ~ 1.75 mm here) and before MC noise dominates.
    window = (r > 4e-3) & (r < 12e-3)
    rel_err = np.abs(phi_mc[window] - phi_dt[window]) / phi_dt[window]
    assert np.median(rel_err) < 0.08, f"median rel. error {np.median(rel_err):.3f}"


def test_reproducible_with_same_seed():
    grid = Grid(r_max=10e-3, z_max=10e-3)
    kw = dict(mu_a=P_1064["mu_a"], mu_s=P_1064["mu_s"], g=P_1064["g"],
              mu_a_coolant=params.water_mu_a(1064), power_W=1.0,
              diffuser_length=10e-3, n_photons=20_000, seed=5)
    a = run_mc(grid, **kw)
    b = run_mc(grid, **kw)
    assert np.array_equal(a.Q, b.Q)


def test_scattering_shell_reduces_outer_fluence():
    grid = Grid()
    mu_s = grid.uniform(P_1064["mu_s"])
    shell = grid.r_centers < 3e-3
    mu_s_shell = mu_s.copy()
    mu_s_shell[shell, :] *= 3.0  # exaggerated "coagulated" shell

    common = dict(mu_a=P_1064["mu_a"], g=P_1064["g"],
                  mu_a_coolant=params.water_mu_a(1064), power_W=1.0,
                  diffuser_length=10e-3, n_photons=200_000, seed=7)
    base = run_mc(grid, mu_s=mu_s, **common)
    shelled = run_mc(grid, mu_s=mu_s_shell, **common)

    iz = grid.midplane_index()
    outer = (grid.r_centers > 5e-3) & (grid.r_centers < 9e-3)
    ratio = shelled.fluence[outer, iz].sum() / base.fluence[outer, iz].sum()
    assert ratio < 0.9, f"outer fluence ratio {ratio:.2f}"
    # Light trapped near the fiber: more of it is lost into the coolant.
    assert shelled.frac_coolant > base.frac_coolant
