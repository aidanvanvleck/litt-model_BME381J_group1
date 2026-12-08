"""
Summary table and figure for the sensitivity sweep (results/sensitivity/).

For every case, over the 5 distinct canine settings:
  dyn MAE    mean |dynamic - MRI| diameter (mm)
  stat MAE   mean |static - MRI| (static changes only in native_* and seed_*)
  gap        mean static - dynamic diameter (mm); min gap over canines
  n dyn<stat number of canines with dynamic < static (hypothesis: 5/5)
  T RMS      dynamic probe-temperature RMS error vs Cao Fig. 4 (C)

  fig_sensitivity.png   left: diameter error; right: static - dynamic gap.
                        One row per swept parameter, low and high joined.

Run from the project root:   python -m analysis.plot_sensitivity
"""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from analysis.plot_2d_validation import load_measured
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
SENS = ROOT / "results" / "sensitivity"
FIGS = ROOT / "results" / "figures"

ROW_LABELS = {
    "coag_mu_a": "Coagulated μa", "coag_mu_s": "Coagulated μs", "coag_g": "Coagulated g",
    "native_mu_a": "Native μa", "native_mu_s": "Native μs", "native_g": "Native g",
    "kin_A": "Optical-change rate A_opt\n(×0.01 … ×100)", "seed": "Monte Carlo seed",
}


def temp_rms(d, mode, cid):
    errs = []
    for k, r in enumerate(params.THERMOMETRY_RADII):
        meas = load_measured(cid, r)
        if meas is not None:
            pred = np.interp(meas[:, 0], d[f"{mode}__t"], d[f"{mode}__probe_T"][:, k])
            errs.append(pred - meas[:, 1])
    return float(np.sqrt(np.mean(np.concatenate(errs) ** 2))) if errs else np.nan


def load():
    """{case: {canine: npz dict}}"""
    out = {}
    for f in sorted(SENS.glob("*__*.npz")):
        cid, case = f.stem.split("__", 1)
        out.setdefault(case, {})[cid] = dict(np.load(f))
    return out


def summarize(runs):
    base = runs["baseline"]
    rows = []
    for case, by_cid in runs.items():
        cids = [c for c in base if c in by_cid]
        st, dy, mri, rms = [], [], [], []
        for cid in cids:
            d = by_cid[cid]
            src = d if "static__lesion_diameter_mm" in d else base[cid]
            st.append(float(src["static__lesion_diameter_mm"]))
            dy.append(float(d["dynamic__lesion_diameter_mm"]))
            mri.append(params.CANINE_DIAMETERS_MM[cid][0])
            rms.append(temp_rms(d, "dynamic", cid))
        st, dy, mri = map(np.array, (st, dy, mri))
        rows.append({
            "case": case, "n": len(cids),
            "dyn_mae": np.mean(np.abs(dy - mri)), "stat_mae": np.mean(np.abs(st - mri)),
            "gap_mean": np.mean(st - dy), "gap_min": np.min(st - dy),
            "n_dyn_lt_stat": int(np.sum(dy < st)), "dyn_T_rms": np.nanmean(rms),
        })
    return rows


def row_key(case):
    if case.startswith("seed") or case == "baseline":
        return "seed"
    if case.startswith("kin_A"):
        return "kin_A"
    return case.rsplit("_", 2)[0]          # e.g. coag_mu_a_lo_1.139 -> coag_mu_a


def figure(rows):
    by = {r["case"]: r for r in rows}
    b = by["baseline"]
    keys = [k for k in ROW_LABELS if any(row_key(c) == k for c in by)]
    fig, axes = plt.subplots(1, 2, figsize=(11, 0.55 * len(keys) + 1.8),
                             sharey=True, constrained_layout=True)
    panels = [("dyn_mae", "Mean |dynamic − MRI| diameter (mm)", b["stat_mae"],
               "static baseline"),
              ("gap_min", "Smallest static − dynamic gap over canines (mm)", 0.0,
               "no difference")]
    for ax, (metric, xlabel, ref, ref_lab) in zip(axes, panels):
        for y, k in enumerate(keys):
            vals = [by[c][metric] for c in by if row_key(c) == k]
            ax.plot([min(vals), max(vals)], [y, y], color=S.BLUE, lw=2,
                    solid_capstyle="round")
            ax.plot(vals, [y] * len(vals), "o", ms=8, color=S.BLUE, mec=S.SURFACE,
                    mew=2)
            if metric == "dyn_mae" and k.startswith("native"):
                sv = [by[c]["stat_mae"] for c in by if row_key(c) == k]
                ax.plot(sv, [y] * len(sv), "o", ms=8, color=S.NEUTRAL, mec=S.SURFACE,
                        mew=2)
        ax.axvline(b[metric], color=S.INK_2, lw=1, ls=":")
        ax.axvline(ref, color=S.NEUTRAL, lw=1.5, ls="--")
        ax.text(ref, len(keys) - 0.4, f" {ref_lab}", color=S.INK_2, fontsize=9,
                va="bottom")
        ax.set_xlabel(xlabel)
        ax.grid(axis="y", visible=False)
        ax.set_xlim(left=min(0, ax.get_xlim()[0]))
    axes[0].set_yticks(range(len(keys)))
    axes[0].set_yticklabels([ROW_LABELS[k] for k in keys])
    axes[0].set_ylim(-0.6, len(keys) - 0.1)
    axes[0].invert_yaxis()
    axes[0].plot([], [], "o", color=S.BLUE, label="Dynamic model")
    axes[0].plot([], [], "o", color=S.NEUTRAL, label="Static model (native rows)")
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.55, 1.0), fontsize=9)
    fig.suptitle("Sensitivity of the 1064 nm result (5 canine settings; dotted = baseline)",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_sensitivity.png", dpi=200)
    plt.close(fig)


def main():
    runs = load()
    if "baseline" not in runs:
        print("no results/sensitivity/*__baseline.npz yet; run experiments.run_sensitivity")
        return
    rows = summarize(runs)
    hdr = f"{'case':30s} {'n':>2s} {'dynMAE':>7s} {'statMAE':>8s} {'gap':>6s} {'minGap':>7s} {'dyn<st':>6s} {'T RMS':>6s}"
    print(hdr)
    for r in rows:
        print(f"{r['case']:30s} {r['n']:2d} {r['dyn_mae']:7.2f} {r['stat_mae']:8.2f} "
              f"{r['gap_mean']:6.2f} {r['gap_min']:7.2f} {r['n_dyn_lt_stat']:4d}/{r['n']} "
              f"{r['dyn_T_rms']:6.1f}")
    with open(SENS / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    figure(rows)
    print(f"table -> {SENS / 'summary.csv'}\nfigure -> {FIGS / 'fig_sensitivity.png'}")


if __name__ == "__main__":
    main()
