"""
Table and figure for the catheter-wall sweep (results/wall/), with the fixed
25 C wall (h = inf) taken from results/cooldown/*__coolant_on.npz.

  fig_2d_wall.png   left: mean |predicted - MRI| diameter vs h;
                    right: RMS probe-temperature error at 5.6 mm vs h
                    (the probe nearest the wall, the independent check)

Run from the project root:   python -m analysis.plot_2d_wall
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from analysis.plot_2d_validation import load_measured
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
WALL = ROOT / "results" / "wall"
FIGS = ROOT / "results" / "figures"
H_INF_PLOT = 10000.0   # where "fixed 25 C" is drawn on the log axis
MODES = (("static", S.NEUTRAL), ("dynamic", S.BLUE))


def load():
    """{h: {canine: npz dict}}, h = np.inf for the fixed wall."""
    runs = {}
    for f in sorted(WALL.glob("*__h*.npz")):
        cid, tag = f.stem.split("__")
        runs.setdefault(float(tag[1:]), {})[cid] = dict(np.load(f))
    for c in params.CANINE_CASES:
        f = ROOT / "results" / "cooldown" / f"{c['id']}__coolant_on.npz"
        if f.exists():
            runs.setdefault(np.inf, {})[c["id"]] = dict(np.load(f))
    return runs


def probe_rms(d, mode, cid, k_only=None):
    errs = []
    for k, r in enumerate(params.THERMOMETRY_RADII):
        if k_only is not None and k != k_only:
            continue
        meas = load_measured(cid, r)
        if meas is not None:
            pred = np.interp(meas[:, 0], d[f"{mode}__t"], d[f"{mode}__probe_T"][:, k])
            errs.append(pred - meas[:, 1])
    return float(np.sqrt(np.mean(np.concatenate(errs) ** 2))) if errs else np.nan


def summarize(runs):
    rows = []
    for h in sorted(runs):
        by = runs[h]
        ids = [c["id"] for c in params.CANINE_CASES if c["id"] in by]
        row = {"h": h, "n": len(ids)}
        for m, _ in MODES:
            e = np.array([float(by[c][f"{m}__lesion_diameter_mm"]) -
                          params.CANINE_DIAMETERS_MM[c][0] for c in ids])
            row[f"{m}_mae"] = np.mean(np.abs(e))
            row[f"{m}_bias"] = np.mean(e)
            row[f"{m}_rms_all"] = np.nanmean([probe_rms(by[c], m, c) for c in ids])
            row[f"{m}_rms_56"] = np.nanmean([probe_rms(by[c], m, c, k_only=0) for c in ids])
            row[f"{m}_peak"] = max(float(by[c][f"{m}__T_peak"].max()) for c in ids)
        row["dyn_lt_stat"] = sum(float(by[c]["dynamic__lesion_diameter_mm"]) <
                                 float(by[c]["static__lesion_diameter_mm"]) for c in ids)
        rows.append(row)
    return rows


def figure(rows):
    hx = [H_INF_PLOT if np.isinf(r["h"]) else r["h"] for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    panels = [("mae", "Mean |predicted − MRI| diameter (mm)"),
              ("rms_56", "RMS probe error at 5.6 mm (°C)")]
    for ax, (key, lab) in zip(axes, panels):
        for m, c in MODES:
            ax.plot(hx, [r[f"{m}_{key}"] for r in rows], "o-", color=c, ms=7,
                    mec=S.SURFACE, mew=1.5, label=m.capitalize())
        ax.set_xscale("log")
        ax.set_xticks(hx)
        ax.set_xticklabels(["fixed\n25 °C" if np.isinf(r["h"]) else f"{r['h']:g}"
                            for r in rows])
        ax.minorticks_off()
        ax.set_xlabel("Catheter wall heat-transfer coefficient h (W/m²·K)")
        ax.set_ylabel(lab)
        ax.set_ylim(bottom=0)
    axes[0].legend(loc="center right", fontsize=9)
    fig.suptitle("Catheter cooling: weaker wall cooling (left on each axis) vs the "
                 "fixed 25 °C wall (right); six canines, 10 min after laser-off",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_2d_wall.png", dpi=200)
    plt.close(fig)


def main():
    runs = load()
    if not runs:
        print("no results yet; run experiments.run_2d_wall")
        return
    rows = summarize(runs)
    print(f"{'h':>7s} {'n':>2s} | {'diam MAE st/dy':>15s} {'bias st/dy':>13s} | "
          f"{'T RMS all st/dy':>16s} {'T RMS 5.6 st/dy':>16s} | {'peak st/dy':>11s} | dy<st")
    for r in rows:
        h = "inf" if np.isinf(r["h"]) else f"{r['h']:g}"
        print(f"{h:>7s} {r['n']:2d} | {r['static_mae']:7.2f}/{r['dynamic_mae']:<7.2f}"
              f" {r['static_bias']:+6.2f}/{r['dynamic_bias']:<+6.2f} | "
              f"{r['static_rms_all']:7.1f}/{r['dynamic_rms_all']:<8.1f}"
              f" {r['static_rms_56']:7.1f}/{r['dynamic_rms_56']:<8.1f} | "
              f"{r['static_peak']:4.0f}/{r['dynamic_peak']:<4.0f}  | {r['dyn_lt_stat']}/{r['n']}")
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    figure([r for r in rows if r["n"] == len(params.CANINE_CASES)])
    print(f"figure -> {FIGS / 'fig_2d_wall.png'}")


if __name__ == "__main__":
    main()
