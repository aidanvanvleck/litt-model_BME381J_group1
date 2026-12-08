"""
Pennes bioheat equation on the shared grid (explicit finite volume).

    rho c dT/dt = div(k grad T) + Q + omega_b rho_b c_b (T_a - T)

Discretization
--------------
Each grid cell is a ring (2D) or a ring of length L (1D). Heat flowing
between neighboring cells = conductance x temperature difference, with
conductance G = k * (face area) / (distance between cell centers). This is
the finite-volume form of the finite-difference scheme; on a cylindrical grid
it handles the 1/r geometry exactly, because the face areas grow with r.

    C_i dT_i/dt = sum_nb G_(i,nb) (T_nb - T_i) + Q_i V_i
                  + omega_b rho_b c_b V_i (T_a - T_i)

Explicit (forward Euler) in time: stable when dt < C_i / sum(G) for every
cell. `stable_dt` computes this from the actual conductances, which is
slightly stricter than the textbook h^2/(4 alpha) because boundary cells sit
only half a cell from the boundary.

Boundary conditions
-------------------
    r = r_c (catheter wall): T = T_wall (25 C, Cao2023) by default; with
                             h_wall given, convective (Robin):
                             -k dT/dr = h_wall (T_wall - T), the series
                             resistance of the polycarbonate wall and the
                             coolant film (wall_h_from_thickness); or zero flux
                             (insulated) with step(..., wall_insulated=True),
                             used for the coolant-off bound after laser-off
    r = r_max:               T = T_far (37 C)
    z = +/- z_max (2D):      T = T_far
    1D mode:                 no axial heat flow (infinite line)
"""
import numpy as np

from . import params


def wall_h_from_thickness(thickness_m, k_wall=params.POLYCARBONATE["k"],
                          h_coolant=None):
    """Heat-transfer coefficient (W/(m^2 K), per outer-wall area) of a plastic
    catheter wall, plus an optional coolant film in series. A thin wall:
    h = k / thickness; the coolant side is usually several times larger and can
    be left out (h_coolant=None)."""
    h = k_wall / thickness_m
    if h_coolant is not None:
        h = 1.0 / (1.0 / h + 1.0 / h_coolant)
    return h


class HeatSolver:
    def __init__(self, grid, thermal=None, T_wall=params.T_COOLANT_C,
                 T_far=params.T_BODY_C, h_wall=None):
        """h_wall: None = catheter wall held at T_wall (infinite h); a number
        (W/(m^2 K)) = convective boundary through the wall resistance."""
        th = dict(params.THERMAL if thermal is None else thermal)
        self.grid = grid
        self.th = th
        self.T_wall = float(T_wall)
        self.T_far = float(T_far)
        self.h_wall = None if h_wall is None else float(h_wall)

        k, dr, dz = th["k"], grid.dr, grid.dz
        r_e = grid.r_edges                       # (nr+1,)
        V = grid.cell_volumes()                  # (nr, nz)
        self.V = V
        self.C = th["rho"] * th["c"] * V         # heat capacity of each cell

        # Radial conductances on the nr+1 faces. Faces 0 and nr are boundary
        # faces, half a cell from the nearest cell center.
        dist_r = np.full(grid.nr + 1, dr)
        dist_r[0] = dist_r[-1] = 0.5 * dr
        G_r = k * 2.0 * np.pi * r_e * dz / dist_r
        if self.h_wall is not None:
            # Wall resistance in series with the half cell of tissue.
            G_film = self.h_wall * 2.0 * np.pi * r_e[0] * dz
            G_r[0] = 1.0 / (1.0 / G_r[0] + 1.0 / G_film)
        self.G_r = G_r[:, None]  # (nr+1, 1)

        # Axial conductances (2D only): interior faces and the two end faces.
        if grid.one_d:
            self.G_z_int = None
            self.G_z_end = None
        else:
            ring = grid.ring_areas()[:, None]                    # (nr, 1)
            self.G_z_int = k * ring / dz
            self.G_z_end = k * ring / (0.5 * dz)

        self.perf_coef = th["rho_b"] * th["c_b"] * V  # times omega_b

    # ------------------------------------------------------------------
    def stable_dt(self, omega_b=None, safety=0.9):
        """Largest stable explicit time step (s), times a safety factor."""
        omega = self.th["omega_b"] if omega_b is None else np.max(omega_b)
        G_sum = self.G_r[:-1] + self.G_r[1:]
        if not self.grid.one_d:
            G_sum = G_sum + 2.0 * np.maximum(self.G_z_int, self.G_z_end)
        rate = (G_sum + omega * self.perf_coef) / self.C
        return safety / float(np.max(rate))

    def initial(self, T0=None):
        T0 = self.T_far if T0 is None else T0
        return self.grid.uniform(T0)

    def step(self, T, Q, dt, omega_b=None, wall_insulated=False):
        """Advance temperature (deg C) by dt. Q in W/m^3, same shape as T.

        omega_b: scalar or array perfusion rate (1/s); default from params.
        wall_insulated: if True, no heat crosses the catheter wall (coolant
            stopped). This is the upper bound: real stagnant water would still
            soak up some heat.
        """
        omega = self.th["omega_b"] if omega_b is None else omega_b

        # Radial neighbors, with boundary temperatures padded on.
        T_in = np.empty_like(T)
        T_in[0] = T[0] if wall_insulated else self.T_wall
        T_in[1:] = T[:-1]
        T_out = np.empty_like(T)
        T_out[-1] = self.T_far
        T_out[:-1] = T[1:]
        flux = self.G_r[:-1] * (T_in - T) + self.G_r[1:] * (T_out - T)

        if not self.grid.one_d:
            T_dn = np.empty_like(T)
            T_up = np.empty_like(T)
            T_dn[:, 0] = self.T_far
            T_dn[:, 1:] = T[:, :-1]
            T_up[:, -1] = self.T_far
            T_up[:, :-1] = T[:, 1:]
            G_dn = np.broadcast_to(self.G_z_int, T.shape).copy()
            G_up = G_dn.copy()
            G_dn[:, 0] = self.G_z_end[:, 0]
            G_up[:, -1] = self.G_z_end[:, 0]
            flux = flux + G_dn * (T_dn - T) + G_up * (T_up - T)

        source = Q * self.V
        perf = omega * self.perf_coef * (self.th["T_a"] - T)
        return T + dt * (flux + source + perf) / self.C


def latent_capacity(solver, water_fraction=params.WATER_FRACTION_GREY,
                    L=params.LATENT_HEAT_WATER):
    """Energy (J) each cell can absorb by boiling its water: rho w L V."""
    return solver.th["rho"] * water_fraction * L * solver.V


def apply_vaporization(T_new, C, E_left, T_vap=params.T_VAP_C):
    """Enthalpy correction after a heat step, irreversible.

    Any cell pushed above T_vap that still has water spends the excess energy
    (T_new - T_vap) * C on boiling instead, up to its remaining latent
    capacity E_left (J). Returns the corrected temperatures and E_left. Water
    never comes back, so cooling below T_vap later releases nothing.
    """
    hot = (T_new > T_vap) & (E_left > 0.0)
    if not hot.any():
        return T_new, E_left
    T_new = T_new.copy()
    E_left = E_left.copy()
    excess = (T_new[hot] - T_vap) * C[hot]
    used = np.minimum(excess, E_left[hot])
    E_left[hot] -= used
    T_new[hot] = T_vap + (excess - used) / C[hot]
    return T_new, E_left


def stable_dt(grid, **kw):
    """Convenience: stable time step for a grid with default properties."""
    return HeatSolver(grid).stable_dt(**kw)
