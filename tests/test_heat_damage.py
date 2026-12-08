"""
Verification tests for heat.py, damage.py and properties.py.

Heat:
  1. 1D steady conduction between the catheter wall and the outer boundary
     must match the analytic log profile
         T(r) = T_wall + (T_far - T_wall) ln(r / r_c) / ln(r_max / r_c)
  2. With uniform heating and perfusion, a cell far from any boundary must
     follow the analytic lumped solution
         T(t) = T_a + (Q / b) (1 - exp(-b t / (rho c))),  b = omega rho_b c_b
  3. 2D with a source uniform in z and distant z boundaries must reproduce
     the 1D result at the midplane (consistency of the two modes).
  4. The reported time step must actually be stable.
Damage:
  5. At constant temperature, Omega reaches 1 at exactly 1 / rate.
  6. Known value: Henriques parameters give ~1 s at 60 C.
Properties:
  7. F = 0 gives native, F = 1 gives coagulated; g is scattering-weighted.
"""
import numpy as np
import pytest

from litt_model import damage, params, properties
from litt_model.grid import Grid
from litt_model.heat import HeatSolver

TH = params.THERMAL
NO_PERF = dict(TH, omega_b=0.0)


def run_to(solver, T, Q, t_end, omega_b=None):
    dt = solver.stable_dt()
    n = int(np.ceil(t_end / dt))
    dt = t_end / n
    for _ in range(n):
        T = solver.step(T, Q, dt, omega_b)
    return T


def test_equilibrium_stays_put():
    """Null test: tissue, catheter wall and outer boundaries all at 37 C, no
    light, perfusion on. Nothing drives heat flow, so the temperature must
    not change anywhere (2D, every boundary)."""
    grid = Grid(r_c=0.775e-3, r_max=10e-3, z_max=10e-3, dr=0.5e-3, dz=0.5e-3)
    solver = HeatSolver(grid, T_wall=37.0, T_far=37.0)
    T = run_to(solver, solver.initial(37.0), 0.0, 300.0)
    assert np.max(np.abs(T - 37.0)) < 1e-9


def test_1d_steady_state_matches_log_profile():
    grid = Grid.radial(r_c=1e-3, r_max=10e-3, dr=0.1e-3)
    solver = HeatSolver(grid, thermal=NO_PERF, T_wall=25.0, T_far=37.0)
    T = solver.initial(37.0)
    # Diffusion time across 9 mm is ~ L^2/alpha ~ 600 s; run well past it.
    T = run_to(solver, T, 0.0, 3000.0)
    r = grid.r_centers
    exact = 25.0 + 12.0 * np.log(r / 1e-3) / np.log(10e-3 / 1e-3)
    assert np.max(np.abs(T[:, 0] - exact)) < 0.05


def test_1d_steady_state_with_wall_resistance():
    """Convective catheter wall: log profile plus a temperature jump at the
    wall, T(r_c) - T_wall = (k / (h r_c)) * dT/dr-coefficient."""
    h, rc, rm, k = 1500.0, 1e-3, 10e-3, NO_PERF["k"]
    grid = Grid.radial(r_c=rc, r_max=rm, dr=0.1e-3)
    solver = HeatSolver(grid, thermal=NO_PERF, T_wall=25.0, T_far=37.0, h_wall=h)
    T = run_to(solver, solver.initial(37.0), 0.0, 3000.0)
    B = 12.0 / (k / (h * rc) + np.log(rm / rc))
    exact = 25.0 + k * B / (h * rc) + B * np.log(grid.r_centers / rc)
    assert np.max(np.abs(T[:, 0] - exact)) < 0.05
    # The wall is warmer than the coolant: the fixed-25 C case over-cools.
    assert T[0, 0] > 25.5


def test_vaporization_plateau_and_energy():
    """A block heated at constant power P reaches 100 C, holds there for
    exactly rho w L V / P while its water boils, then heats again; and all
    energy put in is accounted for as sensible plus latent heat."""
    from litt_model.heat import apply_vaporization
    rho, c, V, P = TH["rho"], TH["c"], 1e-9, 0.05        # 1 mm^3, 50 mW
    w, L = params.WATER_FRACTION_GREY, params.LATENT_HEAT_WATER
    C = np.array([rho * c * V])
    E0 = rho * w * L * V
    E_left = np.array([E0])
    T = np.array([37.0])
    dt, t = 1e-3, 0.0
    t_reach = t_leave = None
    while t < 2.0 * (E0 + C[0] * 80.0) / P:
        T, E_left = apply_vaporization(T + dt * P / C, C, E_left)
        t += dt
        if t_reach is None and T[0] >= 100.0:
            t_reach = t
        if t_leave is None and T[0] > 100.0 + 1e-9:
            t_leave = t
    assert t_reach == pytest.approx(C[0] * 63.0 / P, abs=2 * dt)
    assert t_leave - t_reach == pytest.approx(E0 / P, abs=2 * dt)
    sensible = C[0] * (T[0] - 37.0)
    assert sensible + (E0 - E_left[0]) == pytest.approx(P * t, rel=1e-9)
    # Irreversible: cooling below 100 C does not give the water back.
    T2, E2 = apply_vaporization(np.array([60.0]), C, E_left)
    assert T2[0] == 60.0 and E2[0] == E_left[0] == 0.0


def test_uniform_heating_with_perfusion_matches_lumped_solution():
    grid = Grid.radial(r_c=1e-3, r_max=60e-3, dr=0.2e-3)
    solver = HeatSolver(grid, T_wall=37.0, T_far=37.0)
    Q = grid.uniform(2e5)  # W/m^3
    t_end = 60.0
    T = run_to(solver, solver.initial(37.0), Q, t_end)
    b = TH["omega_b"] * TH["rho_b"] * TH["c_b"]
    exact = 37.0 + (2e5 / b) * (1 - np.exp(-b * t_end / (TH["rho"] * TH["c"])))
    i = np.argmin(np.abs(grid.r_centers - 30e-3))  # far from both boundaries
    assert T[i, 0] == pytest.approx(exact, abs=0.01)


def test_2d_matches_1d_for_z_uniform_source():
    r_c, r_max, dr = 1e-3, 15e-3, 0.25e-3
    g1 = Grid.radial(r_c=r_c, r_max=r_max, dr=dr, diffuser_length=10e-3)
    g2 = Grid(r_c=r_c, r_max=r_max, z_max=40e-3, dr=dr, dz=0.5e-3)
    Q1 = 3e6 * np.exp(-(g1.r_centers - r_c) / 2e-3)[:, None]
    Q2 = np.repeat(Q1, g2.nz, axis=1)
    t_end = 30.0
    T1 = run_to(HeatSolver(g1), HeatSolver(g1).initial(), Q1, t_end)
    T2 = run_to(HeatSolver(g2), HeatSolver(g2).initial(), Q2, t_end)
    # Axial boundaries are 40 mm away; diffusion length in 30 s is ~4 mm.
    assert np.max(np.abs(T2[:, g2.midplane_index()] - T1[:, 0])) < 0.01


def test_reported_time_step_is_stable():
    grid = Grid(r_max=8e-3, z_max=8e-3)
    solver = HeatSolver(grid)
    rng = np.random.default_rng(0)
    T = 37.0 + rng.normal(0, 5, grid.shape)  # rough start excites all modes
    T = run_to(solver, T, 0.0, 20.0)
    assert np.all(np.isfinite(T)) and T.max() < 60 and T.min() > 20


def test_damage_constant_temperature():
    A, Ea = params.ARRHENIUS_CELL_DEATH["A"], params.ARRHENIUS_CELL_DEATH["Ea"]
    T = 57.0
    t1 = damage.time_to_omega1(T, A, Ea)
    n = 500
    dt = t1 / n
    omega = 0.0
    for _ in range(n):
        omega = damage.update(omega, T, T, dt, A, Ea)
    assert omega == pytest.approx(1.0, rel=1e-10)


def test_damage_known_times():
    A, Ea = params.ARRHENIUS_CELL_DEATH["A"], params.ARRHENIUS_CELL_DEATH["Ea"]
    # Henriques: ~1 s at 60 C, ~7-8 s at 57 C, and damage roughly doubles
    # per degree near 60 C.
    assert 0.5 < damage.time_to_omega1(60.0, A, Ea) < 2.0
    assert 5.0 < damage.time_to_omega1(57.0, A, Ea) < 12.0
    ratio = damage.rate(61.0, A, Ea) / damage.rate(60.0, A, Ea)
    assert 1.8 < ratio < 2.2


def test_property_mixing():
    nat = {"mu_a": 50.0, "mu_s": 5700.0, "g": 0.9}
    coag = {"mu_a": 80.0, "mu_s": 12000.0, "g": 0.8}
    a, s, g = properties.mix(np.array([0.0]), nat, coag)
    assert (a[0], s[0], g[0]) == (50.0, 5700.0, 0.9)
    a, s, g = properties.mix(np.array([1.0]), nat, coag)
    assert (a[0], s[0], g[0]) == pytest.approx((80.0, 12000.0, 0.8))
    a, s, g = properties.mix(np.array([0.5]), nat, coag)
    expected_g = (0.5 * 5700 * 0.9 + 0.5 * 12000 * 0.8) / (0.5 * 5700 + 0.5 * 12000)
    assert g[0] == pytest.approx(expected_g)
