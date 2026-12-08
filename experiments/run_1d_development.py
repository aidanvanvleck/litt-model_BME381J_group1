"""
1D development study: get the dynamic loop working before going to 2D.

Uses the infinite-line (1D radial) model at 8 W over a 10 mm diffuser
(0.8 W/mm), chosen so tissue stays below 100 C (peak ~88 C) and the lesion
is about the size of Cao's canine lesions. Because 1D has no heat or light
loss off the diffuser ends, it needs less power than the real 15 W cases.

Runs
----
A. Static, three seeds -> Monte Carlo noise floor on the lesion radius.
B. Negative control: dynamic, coagulated == native -> must equal static.
C. Positive control: dynamic, scattering x3 (a test value; real grey-matter
   coagulation turned out stronger: mu_s' x4, mu_a x2.8)
   at several Monte Carlo update intervals -> convergence study
   (the professor's "start long, then shorten").
D. 2 x 2 preview with the x3 test properties: {980, 1064} x
   {static, dynamic} at the converged interval.

Run from the project root:   python -m experiments.run_1d_development
Takes ~10-20 min on a laptop (most of it in C with short intervals).
"""
import time
from pathlib import Path

import numpy as np

from litt_model import params, properties
from litt_model.grid import Grid
from litt_model.simulate import simulate, to_dict

POWER_W = 8.0
TIME_S = 120.0
N_PHOTONS = 50_000          # 1D tallies are low-noise; see run A
INTERVALS = (60.0, 30.0, 15.0, 10.0, 5.0, 2.0)
PREVIEW_INTERVAL = 5.0
OUT = Path(__file__).resolve().parents[1] / "results" / "dev_1d.npz"


def main():
    grid = Grid.radial(r_c=params.APPLICATOR["catheter_outer_radius"],
                       diffuser_length=params.APPLICATOR["diffuser_length"])
    common = dict(n_photons=N_PHOTONS)
    data = {"power_W": POWER_W, "time_s": TIME_S, "intervals": np.array(INTERVALS)}

    def go(tag, **kw):
        t0 = time.time()
        res = simulate(grid, kw.pop("wl", 1064), POWER_W, TIME_S, **common, **kw)
        print(f"{tag:24s} {time.time() - t0:6.1f} s | diameter "
              f"{res.lesion['diameter_mm']:.2f} mm | peak {res.T_peak.max():.1f} C"
              f" | MC runs {res.n_mc_runs}")
        data.update(to_dict(res, prefix=f"{tag}__"))
        return res

    nat = params.optical_props(1064)
    coag_x = properties.exaggerated_coag(nat)

    # A. static seeds
    for s in (1, 2, 3):
        go(f"static_seed{s}", seed=s)

    # B. negative control
    neg = go("negative_control", seed=1, dynamic=True, coag=nat)
    static1_omega = data["static_seed1__omega_d"]
    data["negative_control_identical"] = np.array_equal(neg.omega_d, static1_omega)
    print("negative control identical to static:", data["negative_control_identical"])

    # C. positive control vs update interval
    for dt_mc in INTERVALS:
        go(f"positive_dt{dt_mc:g}", seed=1, dynamic=True, coag=coag_x,
           mc_update_interval=dt_mc)

    # D. 2 x 2 preview (exaggerated coagulated properties at both wavelengths)
    for wl in (980, 1064):
        nat_wl = params.optical_props(wl)
        go(f"preview_{wl}_static", wl=wl, seed=1)
        go(f"preview_{wl}_dynamic", wl=wl, seed=1, dynamic=True,
           coag=properties.exaggerated_coag(nat_wl),
           mc_update_interval=PREVIEW_INTERVAL)

    OUT.parent.mkdir(exist_ok=True)
    np.savez_compressed(OUT, **data)
    print(f"saved {OUT}")


if __name__ == "__main__":
    main()
