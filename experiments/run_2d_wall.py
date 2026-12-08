"""
Catheter-wall cooling sweep (open item 4), 1064 nm, Cao canines.

The main runs hold the catheter's OUTER wall at 25 C. In reality 25 C coolant
sits inside a polycarbonate wall (Cao2023 Table 1: k = 0.341 W/(m K)) of
unreported thickness, so the outer wall runs warmer. Here the wall is a
convective (Robin) boundary with heat-transfer coefficient h. The plastic wall
dominates the resistance (h ~ k / thickness); the coolant film in a narrow
annulus at 15-20 mL/min transfers heat several times faster, so it is ignored.

H_VALUES (W/(m^2 K)):
  250    fitted value from an MR-thermometry-validated 1064 nm model
         (arXiv 2204.07502): the weak-cooling end
  850    ~0.4 mm polycarbonate wall
  1700   ~0.2 mm wall
  3400   ~0.1 mm wall
  inf    the current fixed 25 C wall (results/cooldown/*__coolant_on.npz)

All runs include the 600 s cooldown with coolant still flowing, as in
run_2d_cooldown. Choose h from the probe temperatures (independent data), not
from the MRI diameters (the quantity under test).

Usage (from the project root):
    python -m experiments.run_2d_wall
Then:  python -m analysis.plot_2d_wall
"""
import sys
import time
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.simulate import simulate, to_dict

N_PHOTONS = 300_000
MC_INTERVAL = 10.0
SEED = 1
COOLDOWN_S = 600.0
H_VALUES = [250.0, 850.0, 1700.0, 3400.0]
OUT_DIR = Path(__file__).resolve().parents[1] / "results" / "wall"


def main(ids):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cases = [c for c in params.CANINE_CASES if not ids or c["id"] in ids]
    for h in H_VALUES:
        for case in cases:
            cid = case["id"]
            out = OUT_DIR / f"{cid}__h{h:g}.npz"
            if out.exists():
                continue
            grid = Grid(r_c=case["catheter_diameter"] / 2)
            data = {"id": cid, "h_wall": h, "cooldown_s": COOLDOWN_S}
            for mode in ("static", "dynamic"):
                t0 = time.time()
                res = simulate(grid, 1064, case["power_W"], case["time_s"],
                               diffuser_length=case["diffuser_length"],
                               dynamic=(mode == "dynamic"),
                               n_photons=N_PHOTONS, seed=SEED,
                               mc_update_interval=MC_INTERVAL,
                               cooldown_s=COOLDOWN_S, h_wall=h)
                print(f"h {h:6g} {cid} {mode:7s} {time.time() - t0:5.0f} s | diameter "
                      f"{res.lesion['diameter_mm']:5.2f} mm | peak {res.T_peak.max():5.1f} C",
                      flush=True)
                data.update(to_dict(res, prefix=f"{mode}__"))
            np.savez_compressed(out, **data)


if __name__ == "__main__":
    main(sys.argv[1:])
