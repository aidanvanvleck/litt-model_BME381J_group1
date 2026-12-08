"""
Vaporization of tissue water (open item 5), 1064 nm, Cao canines.

Without it, dynamic runs reach 154-195 C next to the catheter, and boiling the
water in the >100 C region would take 13-65% of the delivered energy: a
first-order sink. With vaporization=True each cell holds at 100 C while its
water boils (latent heat, irreversible; heat.apply_vaporization).

Run for two catheter walls (the headline fixed 25 C wall, and h = 1700, the
weakest wall the probe temperatures allow), static and dynamic, with the 600 s
cooldown. Charring is not modeled: the dried-out volume (all water boiled) is
reported as the char-risk region.

Compare with the matching runs without vaporization:
  fixed wall : results/cooldown/<canine>__coolant_on.npz
  h = 1700   : results/wall/<canine>__h1700.npz

Usage (from the project root):
    python -m experiments.run_2d_vapor
Then:  python -m analysis.plot_2d_vapor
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
WALLS = {"fixed": None, "h1700": 1700.0}
OUT_DIR = Path(__file__).resolve().parents[1] / "results" / "vapor"


def main(ids):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cases = [c for c in params.CANINE_CASES if not ids or c["id"] in ids]
    for wall, h in WALLS.items():
        for case in cases:
            cid = case["id"]
            out = OUT_DIR / f"{cid}__{wall}.npz"
            if out.exists():
                continue
            grid = Grid(r_c=case["catheter_diameter"] / 2)
            data = {"id": cid, "wall": wall, "cooldown_s": COOLDOWN_S}
            for mode in ("static", "dynamic"):
                t0 = time.time()
                res = simulate(grid, 1064, case["power_W"], case["time_s"],
                               diffuser_length=case["diffuser_length"],
                               dynamic=(mode == "dynamic"),
                               n_photons=N_PHOTONS, seed=SEED,
                               mc_update_interval=MC_INTERVAL,
                               cooldown_s=COOLDOWN_S, h_wall=h, vaporization=True)
                print(f"{wall:6s} {cid} {mode:7s} {time.time() - t0:5.0f} s | diameter "
                      f"{res.lesion['diameter_mm']:5.2f} mm | peak {res.T_peak.max():5.1f} C"
                      f" | boiled {res.vapor_energy_J:6.0f} J | dried "
                      f"{res.dried_volume_mm3:6.1f} mm3", flush=True)
                data.update(to_dict(res, prefix=f"{mode}__"))
            np.savez_compressed(out, **data)


if __name__ == "__main__":
    main(sys.argv[1:])
