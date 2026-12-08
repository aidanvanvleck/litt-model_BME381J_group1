"""
Monte Carlo photon transport for an interstitial diffusing-tip applicator.

What it does
------------
Launches photon packets from the fiber axis, uniformly along the diffuser
length, with isotropic directions. Each packet random-walks through:

  - the catheter (r < r_c): clear coolant that only absorbs (water mu_a), and
  - the tissue (r >= r_c): voxels on the shared (r, z) grid, each with its own
    mu_a, mu_s and g, so properties can vary in space (the dynamic model).

Output is the absorbed-power map Q(r, z) in W/m^3 on the shared grid, plus
energy-balance diagnostics.

Method notes
------------
- Woodcock (delta) tracking: steps are sampled with a single majorant
  coefficient mu_t_max >= mu_t everywhere, and a collision is accepted as
  "real" with probability mu_t(local) / mu_t_max. This handles arbitrary
  voxel-by-voxel heterogeneity exactly, with no boundary-crossing geometry.
- Implicit capture: at each real collision in tissue the packet deposits
  W * mu_a/mu_t and keeps going with the rest.
- Henyey-Greenstein phase function, MCML direction update.
- Russian roulette below W_THRESH (survival 1/M, weight x M): unbiased.
- Refractive indices are treated as matched. source_optics.py quantifies the
  cost: the catheter wall reflects 3.7% (isotropic average), but reflected
  light stays in the catheter and only the coolant's share of an extra pass is
  lost, a net 0.09-0.17% of launched power, so it is not applied.
- The catheter wall itself is assumed transparent and thin.

Simplifications to state in the write-up
----------------------------------------
- Isotropic emission from the axis is an idealization of a real diffuser.
- The catheter is modeled as an infinite coolant-filled cylinder along z.
- 1D mode (grid.one_d): photons are not tracked out the ends in z, which is
  equivalent to an infinitely long diffuser. Q is then per unit length P/L.
"""
from dataclasses import dataclass

import numpy as np
from numba import njit, prange

from .grid import Grid

W_THRESH = 1e-4    # roulette threshold weight
ROULETTE_M = 10.0  # survival chance 1/M, surviving weight multiplied by M


# ---------------------------------------------------------------------------
# Numba kernels
# ---------------------------------------------------------------------------
@njit(cache=True)
def _run_chunk(n_photons, seed, mu_a, mu_s, g, mu_a_cool, mu_t_max,
               r_c, r_max, dr, z_max, dz, nr, nz, z_src_lo, z_src_hi,
               infinite_z):
    """Trace n_photons packets. Returns tissue absorption tally and stats."""
    np.random.seed(seed)
    A = np.zeros((nr, nz))
    absorbed_cool = 0.0
    escaped = 0.0
    back_into_cath = 0.0  # weight crossing from tissue back into the catheter

    for _ in range(n_photons):
        # Launch on the axis, uniformly along the diffuser, isotropic direction.
        x = 0.0
        y = 0.0
        z = z_src_lo + (z_src_hi - z_src_lo) * np.random.random()
        uz = 2.0 * np.random.random() - 1.0
        phi = 2.0 * np.pi * np.random.random()
        st = np.sqrt(max(0.0, 1.0 - uz * uz))
        ux = st * np.cos(phi)
        uy = st * np.sin(phi)
        W = 1.0
        in_cath = True

        while True:
            # Step to the next tentative collision site.
            s = -np.log(1.0 - np.random.random()) / mu_t_max
            x += ux * s
            y += uy * s
            z += uz * s
            r = np.sqrt(x * x + y * y)

            # Left the computational domain (1D mode: infinite in z).
            if r >= r_max or (not infinite_z and (z < -z_max or z >= z_max)):
                escaped += W
                break

            # Local properties.
            if r < r_c:
                now_in_cath = True
                mua = mu_a_cool
                mus = 0.0
                gg = 0.0
                ir = -1
                iz = -1
            else:
                now_in_cath = False
                ir = int((r - r_c) / dr)
                iz = 0 if infinite_z else int((z + z_max) / dz)
                if ir >= nr:
                    ir = nr - 1
                if iz >= nz:
                    iz = nz - 1
                mua = mu_a[ir, iz]
                mus = mu_s[ir, iz]
                gg = g[ir, iz]

            if now_in_cath and not in_cath:
                back_into_cath += W
            in_cath = now_in_cath

            # Null collision? Then just keep flying.
            mut = mua + mus
            if np.random.random() * mu_t_max >= mut:
                continue

            # Real collision.
            if now_in_cath:
                # Coolant only absorbs: the whole packet is absorbed here.
                absorbed_cool += W
                W = 0.0
                break

            dW = W * mua / mut
            A[ir, iz] += dW
            W -= dW

            # Scatter: Henyey-Greenstein polar angle, uniform azimuth.
            xi = np.random.random()
            if gg == 0.0:
                cost = 2.0 * xi - 1.0
            else:
                tmp = (1.0 - gg * gg) / (1.0 - gg + 2.0 * gg * xi)
                cost = (1.0 + gg * gg - tmp * tmp) / (2.0 * gg)
            if cost > 1.0:
                cost = 1.0
            elif cost < -1.0:
                cost = -1.0
            sint = np.sqrt(1.0 - cost * cost)
            psi = 2.0 * np.pi * np.random.random()
            cosp = np.cos(psi)
            sinp = np.sin(psi)
            if abs(uz) > 0.99999:
                ux = sint * cosp
                uy = sint * sinp
                uz = cost if uz > 0.0 else -cost
            else:
                temp = np.sqrt(1.0 - uz * uz)
                nux = sint * (ux * uz * cosp - uy * sinp) / temp + ux * cost
                nuy = sint * (uy * uz * cosp + ux * sinp) / temp + uy * cost
                nuz = -sint * cosp * temp + uz * cost
                ux = nux
                uy = nuy
                uz = nuz

            # Russian roulette.
            if W < W_THRESH:
                if np.random.random() < 1.0 / ROULETTE_M:
                    W *= ROULETTE_M
                else:
                    W = 0.0
                    break

    return A, absorbed_cool, escaped, back_into_cath


@njit(parallel=True, cache=True)
def _run_parallel(n_chunks, n_per_chunk, base_seed, mu_a, mu_s, g, mu_a_cool,
                  mu_t_max, r_c, r_max, dr, z_max, dz, nr, nz,
                  z_src_lo, z_src_hi, infinite_z):
    """Split the photons into chunks, each with its own seed, run in parallel."""
    A_all = np.zeros((n_chunks, nr, nz))
    stats = np.zeros((n_chunks, 3))
    for c in prange(n_chunks):
        A_c, a_cool, esc, back = _run_chunk(
            n_per_chunk, base_seed + c, mu_a, mu_s, g, mu_a_cool, mu_t_max,
            r_c, r_max, dr, z_max, dz, nr, nz, z_src_lo, z_src_hi, infinite_z)
        A_all[c] = A_c
        stats[c, 0] = a_cool
        stats[c, 1] = esc
        stats[c, 2] = back
    return A_all.sum(axis=0), stats.sum(axis=0)


# ---------------------------------------------------------------------------
# Python interface
# ---------------------------------------------------------------------------
@dataclass
class MCResult:
    Q: np.ndarray            # absorbed power density in tissue, W/m^3, (nr, nz)
    fluence: np.ndarray      # fluence rate, W/m^2, (nr, nz)
    frac_tissue: float       # fraction of launched power absorbed in tissue
    frac_coolant: float      # fraction absorbed by the coolant
    frac_escaped: float      # fraction leaving the domain
    frac_back_into_catheter: float  # weight re-entering catheter (diagnostic)
    n_photons: int
    seed: int

    @property
    def energy_balance(self):
        """Should be ~1.0 (roulette conserves energy on average)."""
        return self.frac_tissue + self.frac_coolant + self.frac_escaped


def _as_field(grid, value):
    arr = np.asarray(value, dtype=np.float64)
    if arr.ndim == 0:
        return grid.uniform(float(arr))
    if arr.shape != grid.shape:
        raise ValueError(f"Property array shape {arr.shape} != grid {grid.shape}")
    return np.ascontiguousarray(arr)


def run_mc(grid: Grid, mu_a, mu_s, g, mu_a_coolant, power_W, diffuser_length,
           n_photons=1_000_000, seed=1, n_chunks=None):
    """Run Monte Carlo light transport on the shared grid.

    Parameters
    ----------
    grid : Grid
    mu_a, mu_s : float or (nr, nz) array, m^-1
    g : float or (nr, nz) array, anisotropy
    mu_a_coolant : float, m^-1, absorption of coolant inside the catheter
    power_W : float, optical power launched from the diffuser, W
    diffuser_length : float, m, emitting length centered on z = 0
        (ignored in 1D mode, where the grid's dz is the diffuser length)
    n_photons : int, total packets (statistical noise ~ 1/sqrt(N))
    seed : int, base random seed; record it to reproduce a run
    n_chunks : int, number of independent chunks (default 32)
    """
    mu_a = _as_field(grid, mu_a)
    mu_s = _as_field(grid, mu_s)
    g = _as_field(grid, g)
    if np.any(mu_a < 0) or np.any(mu_s < 0):
        raise ValueError("Optical coefficients must be non-negative")
    if np.any(np.abs(g) >= 1):
        raise ValueError("Anisotropy g must satisfy |g| < 1")

    mu_t_max = max(float((mu_a + mu_s).max()), float(mu_a_coolant))
    if mu_t_max <= 0:
        raise ValueError("Medium has zero attenuation everywhere")

    if n_chunks is None:
        n_chunks = 32
    n_per_chunk = int(np.ceil(n_photons / n_chunks))
    n_total = n_per_chunk * n_chunks

    A, stats = _run_parallel(
        n_chunks, n_per_chunk, int(seed) * 100_003, mu_a, mu_s, g,
        float(mu_a_coolant), mu_t_max,
        grid.r_c, grid.r_max, grid.dr, grid.z_max, grid.dz, grid.nr, grid.nz,
        -0.5 * diffuser_length, 0.5 * diffuser_length, bool(grid.one_d))

    frac_map = A / n_total                         # fraction of power per cell
    Q = frac_map * power_W / grid.cell_volumes()   # W/m^3
    with np.errstate(divide="ignore", invalid="ignore"):
        fluence = np.where(mu_a > 0, Q / mu_a, 0.0)  # W/m^2

    return MCResult(
        Q=Q,
        fluence=fluence,
        frac_tissue=float(frac_map.sum()),
        frac_coolant=float(stats[0] / n_total),
        frac_escaped=float(stats[1] / n_total),
        frac_back_into_catheter=float(stats[2] / n_total),
        n_photons=n_total,
        seed=int(seed),
    )


def run_homogeneous(grid, wavelength_nm, power_W, diffuser_length,
                    state="native", n_photons=1_000_000, seed=1):
    """Convenience wrapper: uniform tissue at one wavelength, from params."""
    from . import params
    p = params.optical_props(wavelength_nm, state)
    return run_mc(grid, p["mu_a"], p["mu_s"], p["g"],
                  params.water_mu_a(wavelength_nm), power_W, diffuser_length,
                  n_photons=n_photons, seed=seed)
