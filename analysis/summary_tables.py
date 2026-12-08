"""
Report tables built straight from saved results (no hand-copied numbers).

  1. Robustness: every model variant run on the Cao canines, with static and
     dynamic mean |error| vs MRI, dynamic bias, the static - dynamic gap, and
     how many canines have dynamic < static.
     Canines 4 and 5 share settings: counts are over the 6 canines (5
     distinct settings); the sensitivity sweep used the 5 distinct ones.
  2. Proposed experiment: the predicted fluence rate at the virtual detector
     (midplane, 10 mm from the axis) during each dynamic ablation, relative
     to its value at laser-on (the static model keeps it constant).

Writes results/summary_robustness.csv and results/summary_detector.csv.
Run from the project root:   python -m analysis.summary_tables
"""
import csv
from pathlib import Path

import numpy as np

from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
CIDS = [c["id"] for c in params.CANINE_CASES]
MRI = {c: params.CANINE_DIAMETERS_MM[c][0] for c in CIDS}


def _d(d, mode):
    return float(d[f"{mode}__lesion_diameter_mm"])


def stats(pairs):
    """pairs: {cid: (static, dynamic)} -> row values."""
    cids = list(pairs)
    s = np.array([pairs[c][0] for c in cids])
    y = np.array([pairs[c][1] for c in cids])
    m = np.array([MRI[c] for c in cids])
    return dict(n=len(cids), static_mae=np.mean(np.abs(s - m)),
                dyn_mae=np.mean(np.abs(y - m)), dyn_bias=np.mean(y - m),
                gap=np.mean(s - y), gap_min=np.min(s - y), n_lt=int(np.sum(y < s)))


def load_set(pattern, s_key="static", d_key="dynamic"):
    pairs = {}
    for c in CIDS:
        f = RES / pattern.format(cid=c)
        if f.exists():
            d = dict(np.load(f))
            pairs[c] = (_d(d, s_key), _d(d, d_key))
    return pairs


def robustness():
    rows = [
        ("Baseline, at laser-off", "Fixed 25 C wall, no cooldown",
         load_set("dynamic_2d_{cid}.npz")),
        ("HEADLINE: 10 min cooldown, coolant on", "Fixed 25 C wall",
         load_set("cooldown/{cid}__coolant_on.npz")),
        ("10 min cooldown, coolant off", "Insulated wall after laser-off",
         load_set("cooldown/{cid}__coolant_off.npz")),
    ]
    for h in (3400, 1700, 850, 250):
        rows.append((f"Convective wall h = {h} W/m2K", "Polycarbonate + coolant, cooldown on"
                     + (" (ruled out by probes)" if h <= 850 else ""),
                     load_set(f"wall/{{cid}}__h{h}.npz")))
    rows.append(("Vaporization, fixed wall", "Latent heat at 100 C, cooldown on",
                 load_set("vapor/{cid}__fixed.npz")))
    rows.append(("Vaporization, h = 1700", "Latent heat + convective wall",
                 load_set("vapor/{cid}__h1700.npz")))
    out = [(lab, note, stats(p)) for lab, note, p in rows if p]

    # Sensitivity sweep (laser-off, 5 distinct canines): each case's static is
    # the baseline static unless the case changes native properties or seed.
    sens = {}
    for f in sorted((RES / "sensitivity").glob("*__*.npz")):
        cid, case = f.stem.split("__", 1)
        sens.setdefault(case, {})[cid] = dict(np.load(f))
    if sens:
        base = sens["baseline"]
        per_case = []
        for case, by in sens.items():
            pairs = {}
            for c, d in by.items():
                s = _d(d, "static") if "static__lesion_diameter_mm" in d else _d(base[c], "static")
                pairs[c] = (s, _d(d, "dynamic"))
            per_case.append((case, stats(pairs)))
        k = lambda key: [st[key] for _, st in per_case]
        out.append(("Sensitivity sweep (baseline + 18 cases)", "Optical properties +/-1 SD (provisional), "
                    "A_opt x0.01-x100, MC seed; laser-off",
                    dict(n=per_case[0][1]["n"], static_mae=(min(k("static_mae")), max(k("static_mae"))),
                         dyn_mae=(min(k("dyn_mae")), max(k("dyn_mae"))),
                         dyn_bias=(min(k("dyn_bias")), max(k("dyn_bias"))),
                         gap=(min(k("gap")), max(k("gap"))), gap_min=min(k("gap_min")),
                         n_lt=f"{min(k('n_lt'))}/{per_case[0][1]['n']} in all {len(per_case)} runs")))

    # 980 nm: no MRI at 980 nm, so only the gap and the count.
    p980 = load_set("wl980/{cid}.npz", "yar_static", "yar_dynamic")
    if p980:
        st = stats(p980)
        st.update(static_mae=None, dyn_mae=None, dyn_bias=None)
        out.append(("980 nm (simulation only)", "Cooldown on; no 980 nm MRI exists", st))

    fmt = lambda v: "-" if v is None else (f"{v[0]:.2f} to {v[1]:.2f}" if isinstance(v, tuple)
                                          else f"{v:.2f}")
    hdr = ["Variant", "Notes", "Static MAE (mm)", "Dynamic MAE (mm)", "Dynamic bias (mm)",
           "Static - dynamic gap (mm)", "Smallest gap (mm)", "Dynamic < static"]
    lines = []
    for lab, note, st in out:
        n_lt = st["n_lt"] if isinstance(st["n_lt"], str) else f"{st['n_lt']}/{st['n']}"
        lines.append([lab, note, fmt(st["static_mae"]), fmt(st["dyn_mae"]), fmt(st["dyn_bias"]),
                      fmt(st["gap"]), fmt(st["gap_min"]), n_lt])
    with open(RES / "summary_robustness.csv", "w", newline="", encoding="utf-8") as f:
        csv.writer(f).writerows([hdr] + lines)
    print("| " + " | ".join(hdr) + " |")
    print("|" + "---|" * len(hdr))
    for l in lines:
        print("| " + " | ".join(l) + " |")


def detector():
    print("\nPredicted fluence rate at the detector (coolant-on cooldown runs):")
    rows = [["canine", "detector radius (mm)", "power (W)", "static (W/cm2)",
             "dynamic at laser-on (W/cm2)", "dynamic at laser-off (W/cm2)", "ratio off/on",
             "time to -50% (s)"]]
    seen = set()
    for c in params.CANINE_CASES:
        cid = c["id"]
        f = RES / "cooldown" / f"{cid}__coolant_on.npz"
        if not f.exists():
            continue
        d = dict(np.load(f))
        t, F = d["dynamic__mc_t"], d["dynamic__mc_detector_fluence"]
        on = t <= float(d["dynamic__time_s"])
        t, F = t[on], F[on]
        F0, F1 = F[0], F[-1]
        below = np.nonzero(F <= 0.5 * F0)[0]
        t50 = f"{t[below[0]]:.0f}" if len(below) else "never"
        Fs = float(d["static__mc_detector_fluence"][0])
        r_det = float(d["dynamic__detector_radius"]) * 1e3
        rows.append([cid, f"{r_det:.2f}", f"{c['power_W']:.0f}", f"{Fs / 1e4:.3f}",
                     f"{F0 / 1e4:.3f}", f"{F1 / 1e4:.3f}", f"{F1 / F0:.2f}", t50])
        key = (c["power_W"], c["time_s"], c["diffuser_length"], c["catheter_diameter"])
        dup = " (same settings as an earlier canine)" if key in seen else ""
        seen.add(key)
        print(f"  {cid}: r = {r_det:.2f} mm, static {Fs / 1e4:.3f} W/cm2 constant; dynamic "
              f"{F0 / 1e4:.3f} -> {F1 / 1e4:.3f} W/cm2 at laser-off (x{F1 / F0:.2f}); "
              f"half at {t50} s{dup}")
    with open(RES / "summary_detector.csv", "w", newline="", encoding="utf-8") as f:
        csv.writer(f).writerows(rows)


if __name__ == "__main__":
    robustness()
    detector()
