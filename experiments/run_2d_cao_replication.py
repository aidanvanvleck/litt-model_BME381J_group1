"""
Can our STATIC model reproduce Cao2023's own (static, P1) model diameters?

Background (experiments/run_2d_scattering_diagnostic.py): Cao's Fig. 2A
fluence falls off far faster with distance than their Table 1 properties
allow (mu_eff 3.05 per cm). Setting g = 0 (scattering used without the
(1 - g) reduction, mu_eff 9.3 per cm) gives a decay close to Fig. 2A. This
script runs all six canines static with Table 1 properties and with g = 0,
at laser-off and after the 600 s cooldown (coolant on), and compares with
Cao's model diameters and the MRI.

Usage (from the project root):
    python -m experiments.run_2d_cao_replication
"""
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.simulate import simulate

OUT = Path(__file__).resolve().parents[1] / "results" / "cao_replication.npz"


def main():
    nat = params.optical_props(1064)
    variants = {"table1": nat, "g0": dict(nat, g=0.0)}
    rows = {}
    print(f"{'canine':8s} {'MRI':>6s} {'Cao P1':>7s} | {'Table 1 off':>11s} {'+cool':>6s} | "
          f"{'g=0 off':>8s} {'+cool':>6s}")
    for case in params.CANINE_CASES:
        cid = case["id"]
        grid = Grid(r_c=case["catheter_diameter"] / 2)
        mri, cao, _ = params.CANINE_DIAMETERS_MM[cid]
        out = {}
        for name, p in variants.items():
            r = simulate(grid, 1064, case["power_W"], case["time_s"],
                         diffuser_length=case["diffuser_length"], native=p,
                         n_photons=300_000, seed=1, cooldown_s=600.0)
            i = int(np.searchsorted(r.t, case["time_s"]))
            out[name] = (2e3 * float(r.lesion_radius_t[i]), r.lesion["diameter_mm"])
        rows[cid] = (mri, cao, *out["table1"], *out["g0"])
        print(f"{cid:8s} {mri:6.2f} {cao:7.2f} | {out['table1'][0]:11.2f} {out['table1'][1]:6.2f} | "
              f"{out['g0'][0]:8.2f} {out['g0'][1]:6.2f}", flush=True)
    a = np.array(list(rows.values()))
    mri, cao = a[:, 0], a[:, 1]
    print("\nmean |error| vs MRI (mm):  Cao P1 {:.2f} | Table 1 static: laser-off {:.2f}, cooled {:.2f}"
          " | g = 0 static: laser-off {:.2f}, cooled {:.2f}".format(
              *[np.mean(np.abs(a[:, k] - mri)) for k in (1, 2, 3, 4, 5)]))
    print("mean |difference| from Cao's P1 diameters (mm): Table 1 laser-off {:.2f} | "
          "g = 0 laser-off {:.2f}, cooled {:.2f}".format(
              *[np.mean(np.abs(a[:, k] - cao)) for k in (2, 4, 5)]))
    np.savez_compressed(OUT, ids=list(rows), data=a,
                        cols=["mri", "cao_p1", "table1_off", "table1_cool", "g0_off", "g0_cool"])


if __name__ == "__main__":
    main()
