"""
Driver: the coupled light -> heat -> damage loop, static or dynamic.

Algorithm
---------
    T = 37 C, Omega_d = Omega_opt = 0, native optical properties
    Q = Monte Carlo(native properties)
    for each heat time step (dt set by stability, ~0.05 s):
        T     <- bioheat step with Q (Q = 0 after the laser turns off)
        Omega <- Arrhenius update (cell death and optical change)
        if dynamic and a Monte Carlo update is due (every mc_update_interval s):
            mix optical properties from F = 1 - exp(-Omega_opt)
            if mu_a or mu_s' changed by more than prop_tol anywhere since the
            last Monte Carlo run:
                Q <- Monte Carlo(updated properties)

Static mode never updates the properties, so Monte Carlo runs once.

Negative control: dynamic=True with coag equal to native. The properties never
change, so the tolerance gate never re-runs Monte Carlo and the result is
identical to the static run (same seed). A difference means a bug.

Time scales
-----------
- The heat step dt is fixed by numerical stability and cannot be made long.
- mc_update_interval is the feedback time scale. Long intervals let the
  optical properties lag behind the damage, which pushes the dynamic model
  toward the static answer. Shorten it until the lesion stops changing
  (see experiments/run_1d_development.py).
"""
from dataclasses import dataclass, field

import numpy as np

from . import damage, params, properties
from .heat import HeatSolver, apply_vaporization, latent_capacity
from .monte_carlo import run_mc


@dataclass
class SimResult:
    # setup
    wavelength_nm: int
    power_W: float
    time_s: float
    dynamic: bool
    one_d: bool
    r_centers: np.ndarray
    z_centers: np.ndarray
    # time histories (sampled every record_dt)
    t: np.ndarray
    probe_radii: np.ndarray
    probe_T: np.ndarray          # (n_t, n_probes) deg C at the midplane
    T_peak: np.ndarray           # (n_t,) hottest tissue temperature
    lesion_radius_t: np.ndarray  # (n_t,) midplane Omega_d = 1 radius, m
    # final fields
    T_final: np.ndarray
    T_max_field: np.ndarray      # max temperature reached in each cell
    omega_d: np.ndarray
    omega_opt: np.ndarray
    Q_final: np.ndarray
    mu_a_final: np.ndarray
    mu_s_final: np.ndarray
    g_final: np.ndarray
    # Monte Carlo update log (one row per MC run)
    mc_t: np.ndarray
    mc_frac_tissue: np.ndarray
    mc_frac_coolant: np.ndarray
    mc_back_into_catheter: np.ndarray
    mc_absorption_centroid: np.ndarray  # power-weighted mean radius, m
    mc_detector_fluence: np.ndarray     # W/m^2 at the detector point
    detector_radius: float
    # lesion summary
    lesion: dict = field(default_factory=dict)
    exceeded_100C: bool = False
    dt: float = 0.0
    # vaporization (all zeros when vaporization=False)
    vapor_frac: np.ndarray = None    # fraction of each cell's water boiled off
    vapor_energy_J: float = 0.0      # total energy spent boiling water
    dried_volume_mm3: float = 0.0    # cells with all water gone (char risk)

    @property
    def n_mc_runs(self):
        return len(self.mc_t)


# ---------------------------------------------------------------------------
# Lesion metrics
# ---------------------------------------------------------------------------
def midplane_radius(grid, omega, threshold=1.0):
    """Outermost radius (m, from the fiber axis) where Omega >= threshold at
    the diffuser midplane, interpolated in log(Omega) between cell centers.
    Returns 0.0 if no tissue at the midplane has reached the threshold."""
    w = omega[:, grid.midplane_index()]
    r = grid.r_centers
    above = np.nonzero(w >= threshold)[0]
    if above.size == 0:
        return 0.0
    i = above.max()
    if i == len(r) - 1:
        return float(grid.r_max)
    w0, w1 = max(w[i], 1e-300), max(w[i + 1], 1e-300)
    l0, l1, lt = np.log(w0), np.log(w1), np.log(threshold)
    frac = 0.0 if l0 == l1 else (l0 - lt) / (l0 - l1)
    return float(r[i] + frac * (r[i + 1] - r[i]))


def lesion_metrics(grid, omega, threshold=1.0):
    """Diameter, longitudinal-plane area, and volume of the Omega >= 1 zone.

    diameter_mm : 2 x midplane radius, measured through the fiber (what Cao
                  reports from axial MRI slices)
    area_mm2    : area in a plane containing the fiber (both sides of the
                  axis); 2D only. Excludes the catheter itself.
    volume_mm3  : 2D only.
    """
    R = midplane_radius(grid, omega, threshold)
    out = {"radius_mm": R * 1e3, "diameter_mm": 2 * R * 1e3}
    if not grid.one_d:
        mask = omega >= threshold
        out["area_mm2"] = float(2.0 * mask.sum() * grid.dr * grid.dz * 1e6)
        out["volume_mm3"] = float((grid.cell_volumes() * mask).sum() * 1e9)
    return out


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
def simulate(grid, wavelength_nm, power_W, time_s, *, dynamic=False,
             coag=None, native=None, diffuser_length=None,
             n_photons=500_000, seed=1, mc_update_interval=10.0,
             prop_tol=0.02, cooldown_s=0.0, cooldown_coolant=True, h_wall=None,
             vaporization=False, water_fraction=params.WATER_FRACTION_GREY,
             perfusion_shutdown=False,
             record_dt=1.0, probe_radii=params.THERMOMETRY_RADII,
             detector_radius=10e-3, arrhenius_d=None, arrhenius_opt=None,
             verbose=False):
    """Run one coupled simulation. Returns a SimResult.

    grid            : Grid (2D) or Grid.radial(...) (1D)
    wavelength_nm   : 980 or 1064 (selects coolant absorption, and properties
                      from params unless native/coag are given)
    power_W         : laser power launched from the diffuser
    time_s          : laser-on time
    dynamic         : update optical properties from damage
    coag            : coagulated properties dict (SI). Required if dynamic and
                      params has no coagulated values yet. Pass the native
                      dict for the negative control, or
                      properties.exaggerated_coag(...) for the positive one.
    native          : override native properties (SI dict)
    diffuser_length : m; defaults to params.APPLICATOR (2D) or grid.dz (1D)
    mc_update_interval : s between checks for a Monte Carlo re-run
    prop_tol        : relative change in mu_a or mu_s' that triggers a re-run
    cooldown_s      : time after laser-off to keep accumulating damage
    cooldown_coolant: during cooldown, True keeps the 25 C catheter wall
                      (coolant still flowing); False makes the wall insulated
                      (coolant stopped). Cao2023 does not say which; the two
                      bracket the answer.
    h_wall          : None = catheter outer wall held at 25 C; a number =
                      convective wall, W/(m^2 K) (see heat.wall_h_from_thickness)
    vaporization    : if True, tissue holds at 100 C while its water boils
                      (latent heat, irreversible); see heat.apply_vaporization
    water_fraction  : kg water per kg tissue, for the latent heat
    perfusion_shutdown : if True, omega_b = omega_0 exp(-Omega_d)
    detector_radius : radius (m) of the virtual light detector, midplane
    """
    if native is None:
        native = params.optical_props(wavelength_nm, "native")
    if dynamic and coag is None:
        coag = params.optical_props(wavelength_nm, "coagulated")
    if diffuser_length is None:
        diffuser_length = grid.dz if grid.one_d else params.APPLICATOR["diffuser_length"]
    A_d = (arrhenius_d or params.ARRHENIUS_CELL_DEATH)
    A_o = (arrhenius_opt or params.ARRHENIUS_OPTICAL)
    mua_cool = params.water_mu_a(wavelength_nm)

    solver = HeatSolver(grid, h_wall=h_wall)
    E_lat0 = latent_capacity(solver, water_fraction) if vaporization else None
    E_left = E_lat0.copy() if vaporization else None
    total = time_s + cooldown_s
    dt = solver.stable_dt()
    n_steps = int(np.ceil(total / dt))
    dt = total / n_steps

    # Fields
    T = solver.initial()
    T_max_field = T.copy()
    omega_d = np.zeros(grid.shape)
    omega_opt = np.zeros(grid.shape)
    mu_a = grid.uniform(native["mu_a"])
    mu_s = grid.uniform(native["mu_s"])
    g = grid.uniform(native["g"])

    iz = grid.midplane_index()
    r = grid.r_centers
    V = grid.cell_volumes()
    i_det = int(np.argmin(np.abs(r - detector_radius)))

    mc_log = {k: [] for k in ("t", "tissue", "coolant", "back", "centroid", "det")}

    def run_light(t_now, k_run):
        res = run_mc(grid, mu_a, mu_s, g, mua_cool, power_W, diffuser_length,
                     n_photons=n_photons, seed=seed * 1000 + k_run)
        absorbed = res.Q * V
        mc_log["t"].append(t_now)
        mc_log["tissue"].append(res.frac_tissue)
        mc_log["coolant"].append(res.frac_coolant)
        mc_log["back"].append(res.frac_back_into_catheter)
        mc_log["centroid"].append(float((absorbed.sum(axis=1) * r).sum() / absorbed.sum()))
        mc_log["det"].append(float(res.fluence[i_det, iz]))
        if verbose:
            print(f"  MC run {k_run} at t = {t_now:6.1f} s | coolant "
                  f"{res.frac_coolant:.3f} | centroid {mc_log['centroid'][-1]*1e3:.2f} mm")
        return res.Q

    Q = run_light(0.0, 0)
    n_mc = 1
    ref_mua, ref_musp = mu_a.copy(), mu_s * (1 - g)
    t_last_check = 0.0

    # Recording
    n_rec = int(np.floor(total / record_dt + 1e-9)) + 1
    rec_t = np.zeros(n_rec)
    rec_probe = np.zeros((n_rec, len(probe_radii)))
    rec_peak = np.zeros(n_rec)
    rec_R = np.zeros(n_rec)

    def record(j, t_now):
        rec_t[j] = t_now
        rec_probe[j] = np.interp(probe_radii, r, T[:, iz])
        rec_peak[j] = T.max()
        rec_R[j] = midplane_radius(grid, omega_d)

    record(0, 0.0)
    j_rec = 1
    omega0 = solver.th["omega_b"]

    for k in range(n_steps):
        t0 = k * dt
        t1 = (k + 1) * dt
        laser_on = t0 < time_s - 1e-12
        omega_b = omega0 * np.exp(-omega_d) if perfusion_shutdown else None

        T_new = solver.step(T, Q if laser_on else 0.0, dt, omega_b,
                            wall_insulated=not (laser_on or cooldown_coolant))
        if vaporization:
            T_new, E_left = apply_vaporization(T_new, solver.C, E_left)
        omega_d = damage.update(omega_d, T, T_new, dt, A_d["A"], A_d["Ea"])
        if dynamic:
            omega_opt = damage.update(omega_opt, T, T_new, dt, A_o["A"], A_o["Ea"])
        T = T_new
        np.maximum(T_max_field, T, out=T_max_field)

        if dynamic:
            mu_a, mu_s, g = properties.mix(damage.fraction_damaged(omega_opt),
                                           native, coag)
            if laser_on and t1 - t_last_check >= mc_update_interval - 1e-9:
                t_last_check = t1
                musp = mu_s * (1 - g)
                change = max(np.max(np.abs(mu_a - ref_mua) / ref_mua),
                             np.max(np.abs(musp - ref_musp) / ref_musp))
                if change > prop_tol:
                    Q = run_light(t1, n_mc)
                    n_mc += 1
                    ref_mua, ref_musp = mu_a.copy(), musp.copy()

        while j_rec < n_rec and t1 >= j_rec * record_dt - 1e-9:
            record(j_rec, j_rec * record_dt)
            j_rec += 1

    if vaporization:
        boiled = E_lat0 - E_left
        vapor_frac = boiled / E_lat0
        vapor_energy = float(boiled.sum())
        dried_mm3 = float(grid.cell_volumes()[E_left <= 0.0].sum() * 1e9)
    else:
        vapor_frac, vapor_energy, dried_mm3 = np.zeros(grid.shape), 0.0, 0.0

    return SimResult(
        wavelength_nm=wavelength_nm, power_W=power_W, time_s=time_s,
        dynamic=dynamic, one_d=grid.one_d,
        r_centers=r, z_centers=grid.z_centers,
        t=rec_t, probe_radii=np.asarray(probe_radii), probe_T=rec_probe,
        T_peak=rec_peak, lesion_radius_t=rec_R,
        T_final=T, T_max_field=T_max_field, omega_d=omega_d,
        omega_opt=omega_opt, Q_final=Q,
        mu_a_final=mu_a, mu_s_final=mu_s, g_final=g,
        mc_t=np.array(mc_log["t"]), mc_frac_tissue=np.array(mc_log["tissue"]),
        mc_frac_coolant=np.array(mc_log["coolant"]),
        mc_back_into_catheter=np.array(mc_log["back"]),
        mc_absorption_centroid=np.array(mc_log["centroid"]),
        mc_detector_fluence=np.array(mc_log["det"]),
        detector_radius=float(r[i_det]),
        lesion=lesion_metrics(grid, omega_d),
        exceeded_100C=bool(T_max_field.max() > 100.0),
        dt=dt,
        vapor_frac=vapor_frac, vapor_energy_J=vapor_energy,
        dried_volume_mm3=dried_mm3,
    )


def to_dict(res: SimResult, prefix=""):
    """Flatten a SimResult into arrays for np.savez (keys get a prefix)."""
    out = {}
    for k, v in res.__dict__.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                out[f"{prefix}lesion_{kk}"] = np.asarray(vv)
        else:
            out[f"{prefix}{k}"] = np.asarray(v)
    return out
