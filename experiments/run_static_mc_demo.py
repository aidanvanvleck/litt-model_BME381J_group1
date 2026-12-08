"""
First experiment: static Monte Carlo light distribution, native brain tissue.

Runs:
  1. 1064 nm and 980 nm, clinical-style geometry (10 mm diffuser, 1 W launched).
     Outputs are per watt; scale Q linearly by the real laser power.
  2. The diffusion-theory verification case (long line source, 1064 nm).

Saves results/static_mc_demo.npz for analysis/plot_static_mc_demo.py.

Run from the project root:   python -m experiments.run_static_mc_demo
"""
import time
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.monte_carlo import run_homogeneous, run_mc

N_PHOTONS = 1_000_000
SEED = 2026
OUT = Path(__file__).resolve().parents[1] / "results" / "static_mc_demo.npz"


def main():
    grid = Grid(r_c=params.APPLICATOR["catheter_outer_radius"])
    L = params.APPLICATOR["diffuser_length"]
    data = {"r": grid.r_centers, "z": grid.z_centers, "r_c": grid.r_c,
            "diffuser_length": L, "n_photons": N_PHOTONS, "seed": SEED}

    for wl in (1064, 980):
        t0 = time.time()
        res = run_homogeneous(grid, wl, power_W=1.0, diffuser_length=L,
                              n_photons=N_PHOTONS, seed=SEED)
        print(f"{wl} nm: {time.time() - t0:.1f} s | tissue {res.frac_tissue:.3f} "
              f"coolant {res.frac_coolant:.3f} escaped {res.frac_escaped:.4f} "
              f"| energy balance {res.energy_balance:.4f}")
        data[f"Q_{wl}"] = res.Q
        data[f"fluence_{wl}"] = res.fluence
        data[f"frac_coolant_{wl}"] = res.frac_coolant

    # Verification case: long line source, tiny clear catheter.
    vgrid = Grid(r_c=0.05e-3, r_max=25e-3, z_max=40e-3, dr=0.25e-3, dz=0.5e-3)
    p = params.optical_props(1064)
    Lv = 40e-3
    res = run_mc(vgrid, p["mu_a"], p["mu_s"], p["g"], mu_a_coolant=0.0,
                 power_W=1.0, diffuser_length=Lv, n_photons=N_PHOTONS, seed=SEED)
    zmask = np.abs(vgrid.z_centers) < 2e-3
    data["verif_r"] = vgrid.r_centers
    data["verif_fluence"] = res.fluence[:, zmask].mean(axis=1)
    data["verif_L"] = Lv

    OUT.parent.mkdir(exist_ok=True)
    np.savez_compressed(OUT, **data)
    print(f"saved {OUT}")


if __name__ == "__main__":
    main()
