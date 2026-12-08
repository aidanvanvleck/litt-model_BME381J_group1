"""
Sensitivity sweep for the 2D hypothesis test (1064 nm, Cao canines).

Question: do the two conclusions survive plausible changes in the inputs that
the hypothesis depends on?
  (1) dynamic < static diameter in every distinct canine setting
  (2) dynamic is closer to MRI than static

One-at-a-time sweep around the baseline (params.py values, seed 1):
  coag_*   coagulated grey-matter mu_a, mu_s, g at +/-1 SD   (dynamic only;
           static never sees coagulated values)
  native_* native grey-matter mu_a, mu_s, g at +/-1 SD      (static AND dynamic;
           asks whether a plausible native set lets static match MRI)
  kin_*    optical-change kinetics: A_opt x {0.01, 0.1, 10, 100}, Ea fixed.
           x10 ~ the optics change about 3.4 C cooler than cell death
           (dT = R T^2 ln(k) / Ea at ~60 C); x0.1 ~ 3.4 C hotter.
  seed_*   baseline with other Monte Carlo seeds: the noise floor.

SD RANGES ARE PROVISIONAL (read by eye from Yar2002 Fig. 3 error bars).
Replace them with digitized error-bar values; results are cached per case
name, and the name includes the value, so only changed cases re-run.

Canine 5 is skipped: identical settings to canine 4 (5 distinct conditions).

Usage (from the project root):
    python -m experiments.run_sensitivity                 # everything
    python -m experiments.run_sensitivity kin seed        # only these groups
Then:  python -m analysis.plot_sensitivity
"""
import sys
import time
from pathlib import Path

import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.simulate import simulate, to_dict

N_PHOTONS = 300_000      # same as run_2d_dynamic_canines
MC_INTERVAL = 10.0
SEED = 1
CANINES = ["canine1", "canine2", "canine3", "canine4", "canine6"]
OUT_DIR = Path(__file__).resolve().parents[1] / "results" / "sensitivity"

# --- +/-1 SD ranges at 1064 nm, as multiplicative factors (g: absolute) ----
# PROVISIONAL: replace with digitized Yar2002 Fig. 3 error bars.
COAG_SD = {"mu_a": 0.15, "mu_s": 0.10, "g": 0.03}
NATIVE_SD = {"mu_a": 0.40, "mu_s": 0.10, "g": 0.02}
KINETIC_FACTORS = [0.01, 0.1, 10.0, 100.0]
EXTRA_SEEDS = [2, 3]


def perturb(props, key, sign, sd):
    """Copy of an SI property dict with one property moved by +/-1 SD."""
    p = dict(props)
    if key == "g":
        p["g"] = props["g"] + sign * sd
    else:
        p[key] = props[key] * (1.0 + sign * sd)
    return p


def label(p, key):
    """Value for the case name, in the params.py units (cm^-1 for mu)."""
    return f"{p[key]:.3g}" if key == "g" else f"{p[key] / 100:.4g}"


def build_cases():
    """List of (name, group, modes, simulate-kwargs)."""
    nat = params.optical_props(1064, "native")
    coag = params.optical_props(1064, "coagulated")
    cases = [("baseline", "baseline", ("static", "dynamic"), {})]
    for key, sd in COAG_SD.items():
        for sign, tag in ((-1, "lo"), (1, "hi")):
            p = perturb(coag, key, sign, sd)
            cases.append((f"coag_{key}_{tag}_{label(p, key)}", "coag", ("dynamic",),
                          {"coag": p}))
    for key, sd in NATIVE_SD.items():
        for sign, tag in ((-1, "lo"), (1, "hi")):
            p = perturb(nat, key, sign, sd)
            cases.append((f"native_{key}_{tag}_{label(p, key)}", "native",
                          ("static", "dynamic"), {"native": p, "coag": coag}))
    A0 = params.ARRHENIUS_OPTICAL
    for k in KINETIC_FACTORS:
        cases.append((f"kin_A_x{k:g}", "kin", ("dynamic",),
                      {"arrhenius_opt": {"A": A0["A"] * k, "Ea": A0["Ea"]}}))
    for s in EXTRA_SEEDS:
        cases.append((f"seed_{s}", "seed", ("static", "dynamic"), {"seed": s}))
    return cases


def main(groups):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cases = [c for c in build_cases() if not groups or c[1] in groups]
    t_start = time.time()
    for name, group, modes, kw in cases:
        for cid in CANINES:
            out = OUT_DIR / f"{cid}__{name}.npz"
            if out.exists():
                continue
            case = next(c for c in params.CANINE_CASES if c["id"] == cid)
            grid = Grid(r_c=case["catheter_diameter"] / 2)
            data = {"id": cid, "case": name, "group": group}
            for mode in modes:
                t0 = time.time()
                kw_mode = dict(kw)
                if mode == "static":
                    kw_mode.pop("coag", None)
                    kw_mode.pop("arrhenius_opt", None)
                res = simulate(grid, 1064, case["power_W"], case["time_s"],
                               diffuser_length=case["diffuser_length"],
                               dynamic=(mode == "dynamic"),
                               n_photons=N_PHOTONS,
                               mc_update_interval=MC_INTERVAL,
                               **{"seed": SEED, **kw_mode})
                print(f"{name:28s} {cid} {mode:7s} {time.time() - t0:5.0f} s | "
                      f"diameter {res.lesion['diameter_mm']:5.2f} mm", flush=True)
                data.update(to_dict(res, prefix=f"{mode}__"))
            np.savez_compressed(out, **data)
    print(f"done in {(time.time() - t_start) / 60:.1f} min -> {OUT_DIR}")


if __name__ == "__main__":
    main(sys.argv[1:])
