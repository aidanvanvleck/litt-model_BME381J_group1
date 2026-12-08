"""
980 nm vs 1064 nm on the Cao canine protocols (simulation only: every canine
was treated at 1064 nm, so there is no 980 nm MRI to validate against).

Same settings as the baseline 1064 runs (results/cooldown/*__coolant_on.npz):
600 s cooldown with the coolant on, 300k photons, MC update every 10 s.
Per canine:
  yar_static   : 980 nm, Yaroslavsky grey matter native properties, static
  yar_dynamic  : 980 nm, Yaroslavsky native -> coagulated, dynamic
  cao_static   : 980 nm, Cao2023 Table 1 native values (0.9/78/0.95 per cm),
                 static; checks whether Cao's smaller 980 lesions come from
                 the wavelength or from their property choice
Coolant absorption is params.WATER_MU_A[980] in all three.

Usage (from the project root):
    python -m experiments.run_2d_980                 # all six
    python -m experiments.run_2d_980 canine1 canine4
Then:  python -m analysis.plot_2d_980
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
OUT_DIR = Path(__file__).resolve().parents[1] / "results" / "wl980"
CONFIGS = {
    "yar_static": dict(dynamic=False, native=None),
    "yar_dynamic": dict(dynamic=True, native=None),
    "cao_static": dict(dynamic=False, native=params.to_si(params.CAO2023_980_NATIVE)),
}


def main(ids):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cases = [c for c in params.CANINE_CASES if not ids or c["id"] in ids]
    for case in cases:
        cid = case["id"]
        out = OUT_DIR / f"{cid}.npz"
        if out.exists():
            continue
        grid = Grid(r_c=case["catheter_diameter"] / 2)
        mri, cao1064, cao980 = params.CANINE_DIAMETERS_MM[cid]
        data = {"id": cid, "cooldown_s": COOLDOWN_S}
        for name, cfg in CONFIGS.items():
            t0 = time.time()
            res = simulate(grid, 980, case["power_W"], case["time_s"],
                           diffuser_length=case["diffuser_length"],
                           n_photons=N_PHOTONS, seed=SEED,
                           mc_update_interval=MC_INTERVAL,
                           cooldown_s=COOLDOWN_S, cooldown_coolant=True, **cfg)
            print(f"{cid} {name:11s} {time.time() - t0:5.0f} s | diameter "
                  f"{res.lesion['diameter_mm']:5.2f} mm | coolant abs "
                  f"{res.mc_frac_coolant[0]:.3f} (Cao 980 model {cao980})", flush=True)
            data.update(to_dict(res, prefix=f"{name}__"))
        np.savez_compressed(out, **data)


if __name__ == "__main__":
    main(sys.argv[1:])
