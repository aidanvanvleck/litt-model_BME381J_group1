"""
The hypothesis test on Cao's canine experiments: static vs dynamic, 1064 nm.

For each canine (Cao 2023 Table 2 settings), run the 2D model twice:
  - static  : native grey-matter properties throughout
  - dynamic : properties mix toward Yaroslavsky's coagulated grey matter as
              damage accumulates; Monte Carlo re-run every 10 s
Compare both lesion diameters with the MRI diameters (Fig. 6A, digitized).

Hypothesis: the static model over-predicts the ablation (dynamic < static).

Usage (from the project root):
    python -m experiments.run_2d_dynamic_canines              # all six
    python -m experiments.run_2d_dynamic_canines canine1 canine4
Each dynamic run takes several minutes (coagulated tissue scatters ~3x more,
so every Monte Carlo run is slower).
"""
import sys
import time
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.simulate import simulate, to_dict

N_PHOTONS = 300_000
MC_INTERVAL = 10.0  # s, from the 1D convergence study
SEED = 1
OUT_DIR = Path(__file__).resolve().parents[1] / "results"


def main(ids):
    cases = [c for c in params.CANINE_CASES if not ids or c["id"] in ids]
    for case in cases:
        cid = case["id"]
        grid = Grid(r_c=case["catheter_diameter"] / 2)
        data = {"id": cid}
        mri = params.CANINE_DIAMETERS_MM[cid][0]
        for mode in ("static", "dynamic"):
            t0 = time.time()
            res = simulate(grid, 1064, case["power_W"], case["time_s"],
                           diffuser_length=case["diffuser_length"],
                           dynamic=(mode == "dynamic"),
                           n_photons=N_PHOTONS, seed=SEED,
                           mc_update_interval=MC_INTERVAL)
            print(f"{cid} {mode:7s} {time.time() - t0:6.0f} s | diameter "
                  f"{res.lesion['diameter_mm']:5.2f} mm (MRI {mri}) | peak "
                  f"{res.T_peak.max():5.1f} C | MC runs {res.n_mc_runs}", flush=True)
            data.update(to_dict(res, prefix=f"{mode}__"))
        out = OUT_DIR / f"dynamic_2d_{cid}.npz"
        np.savez_compressed(out, **data)
        print(f"saved {out}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
