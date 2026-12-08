"""
Cooldown after laser-off, to match the MRI timing (1064 nm, Cao canines).

Cao2023's T2 MRI was taken ~10 min after laser-off, but the main runs stop at
laser-off. Here every canine is run static and dynamic with COOLDOWN_S of
cooling after the laser turns off: no light, heat and Arrhenius damage keep
going.

Cao2023 does not say whether the coolant kept flowing after laser-off, so the
answer is bracketed:
  coolant_on  : catheter wall stays at 25 C
  coolant_off : catheter wall insulated (upper bound on post-laser damage;
                stagnant water would still absorb some heat)

The lesion radius is recorded every second, so the figure shows when growth
stops. If it stops well before 10 min, the exact MRI time does not matter.

Usage (from the project root):
    python -m experiments.run_2d_cooldown                    # all six
    python -m experiments.run_2d_cooldown canine1 canine4
Then:  python -m analysis.plot_2d_cooldown
"""
import sys
import time
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.simulate import simulate, to_dict

N_PHOTONS = 300_000   # same as run_2d_dynamic_canines
MC_INTERVAL = 10.0
SEED = 1
COOLDOWN_S = 600.0    # s, ~ the MRI time after laser-off [Cao2023]
OUT_DIR = Path(__file__).resolve().parents[1] / "results" / "cooldown"


def main(ids):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cases = [c for c in params.CANINE_CASES if not ids or c["id"] in ids]
    for case in cases:
        cid = case["id"]
        grid = Grid(r_c=case["catheter_diameter"] / 2)
        mri = params.CANINE_DIAMETERS_MM[cid][0]
        for coolant in ("on", "off"):
            out = OUT_DIR / f"{cid}__coolant_{coolant}.npz"
            if out.exists():
                continue
            data = {"id": cid, "coolant": coolant, "cooldown_s": COOLDOWN_S}
            for mode in ("static", "dynamic"):
                t0 = time.time()
                res = simulate(grid, 1064, case["power_W"], case["time_s"],
                               diffuser_length=case["diffuser_length"],
                               dynamic=(mode == "dynamic"),
                               n_photons=N_PHOTONS, seed=SEED,
                               mc_update_interval=MC_INTERVAL,
                               cooldown_s=COOLDOWN_S,
                               cooldown_coolant=(coolant == "on"))
                print(f"{cid} coolant {coolant:3s} {mode:7s} {time.time() - t0:5.0f} s"
                      f" | diameter {res.lesion['diameter_mm']:5.2f} mm (MRI {mri})",
                      flush=True)
                data.update(to_dict(res, prefix=f"{mode}__"))
            np.savez_compressed(out, **data)


if __name__ == "__main__":
    main(sys.argv[1:])
