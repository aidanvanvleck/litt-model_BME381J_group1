"""
2D static validation against Cao et al. 2023 canine experiments.

For each of the six canines (Table 2: power, time, diffuser length, catheter
diameter), run the static 2D model at 1064 nm, and also at 980 nm to compare
with Cao's own 980 nm simulations. The 980 nm runs use Cao's Table 1 values
(params.CAO2023_980_NATIVE), not Yaroslavsky's, so they reproduce Cao. Record:
  - lesion diameter at the diffuser midplane (compare to Fig. 6A)
  - temperature vs time at 5.6, 7.0, 8.4 mm from the fiber center (Fig. 4)

Measured temperature curves are only published as plots. Once digitized,
save one file per probe as results/validation/<canine id>_<radius>mm.csv
(e.g. canine4_5.6mm.csv; two columns: time_s, T_C, the WebPlotDigitizer
default export) and analysis/plot_2d_validation.py will overlay them.

Run from the project root:   python -m experiments.run_2d_validation
"""
import time
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.simulate import simulate, to_dict

N_PHOTONS = 300_000
SEED = 1
OUT = Path(__file__).resolve().parents[1] / "results" / "validation_2d.npz"


def main():
    data = {"ids": np.array([c["id"] for c in params.CANINE_CASES])}
    for case in params.CANINE_CASES:
        grid = Grid(r_c=case["catheter_diameter"] / 2, r_max=30e-3, z_max=30e-3)
        for wl in (1064, 980):
            t0 = time.time()
            native = params.to_si(params.CAO2023_980_NATIVE) if wl == 980 else None
            res = simulate(grid, wl, case["power_W"], case["time_s"],
                           diffuser_length=case["diffuser_length"], native=native,
                           n_photons=N_PHOTONS, seed=SEED)
            meas = params.CANINE_DIAMETERS_MM[case["id"]][0]
            print(f"{case['id']} {wl} nm: {time.time() - t0:5.1f} s | "
                  f"diameter {res.lesion['diameter_mm']:.2f} mm "
                  f"(MRI ~{meas}) | peak {res.T_peak.max():.1f} C"
                  f"{' | >100 C' if res.exceeded_100C else ''}")
            data.update(to_dict(res, prefix=f"{case['id']}_{wl}__"))
    OUT.parent.mkdir(exist_ok=True)
    np.savez_compressed(OUT, **data)
    print(f"saved {OUT}")


if __name__ == "__main__":
    main()
