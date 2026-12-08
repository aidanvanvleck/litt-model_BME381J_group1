"""
Figures for the 2D hypothesis test (results/dynamic_2d_<canine>.npz).

  fig_2d_dynamic_diameters.png   static vs dynamic vs MRI, per canine run
  fig_2d_dynamic_probes.png      probe temperatures, static vs dynamic
                                 (overlays digitized MRT points if present)

Run from the project root:   python -m analysis.plot_2d_dynamic
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from analysis.plot_2d_validation import load_measured
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"


def load_runs():
    runs = {}
    for c in params.CANINE_CASES:
        f = ROOT / "results" / f"dynamic_2d_{c['id']}.npz"
        if f.exists():
            runs[c["id"]] = dict(np.load(f))
    return runs


def diameters(runs):
    ids = list(runs)
    st = [float(runs[c]["static__lesion_diameter_mm"]) for c in ids]
    dy = [float(runs[c]["dynamic__lesion_diameter_mm"]) for c in ids]
    mri = [params.CANINE_DIAMETERS_MM[c][0] for c in ids]
    x = np.arange(len(ids))
    w = 0.26
    fig, ax = plt.subplots(figsize=(max(7.5, 1.6 + 1.9 * len(ids)), 4.6),
                           constrained_layout=True)
    series = [(st, "Static model", S.NEUTRAL, -w - 0.01),
              (dy, "Dynamic model", S.BLUE, 0.0),
              (mri, "MRI measured (Cao)", S.ORANGE, w + 0.01)]
    for vals, lab, c, off in series:
        bars = ax.bar(x + off, vals, w, color=c, label=lab)
        for b in bars:
            ax.annotate(f"{b.get_height():.1f}", (b.get_x() + b.get_width() / 2,
                        b.get_height()), xytext=(0, 3), textcoords="offset points",
                        ha="center", color=S.INK_2, fontsize=9)
    ax.set_xticks(x)
    labels = []
    for c in ids:
        case = next(k for k in params.CANINE_CASES if k["id"] == c)
        labels.append(f"{c.replace('canine', 'Canine ')}\n{case['power_W']:g} W · "
                      f"{case['time_s']:g} s\n{case['diffuser_length'] * 1e3:g} mm tip")
    ax.set_xticklabels(labels)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel("Lesion diameter (mm)")
    ax.set_ylim(0, max(st + dy + mri) * 1.28)
    ax.legend(loc="upper left", ncol=3, fontsize=10)
    ax.set_title("1064 nm: static vs dynamic optical properties")
    fig.savefig(FIGS / "fig_2d_dynamic_diameters.png", dpi=200)
    plt.close(fig)


def probes(runs):
    ids = list(runs)
    fig, axes = plt.subplots(1, len(ids), figsize=(5.2 * len(ids), 4.2),
                             sharey=True, constrained_layout=True, squeeze=False)
    radii = params.THERMOMETRY_RADII
    for ax, cid in zip(axes[0], ids):
        d = runs[cid]
        for k, (r, c, mk) in enumerate(zip(radii, S.ORDINAL_BLUE, ("s", "o", "^"))):
            ax.plot(d["static__t"], d["static__probe_T"][:, k], color=c, ls="--", lw=1.5)
            ax.plot(d["dynamic__t"], d["dynamic__probe_T"][:, k], color=c,
                    label=f"{r * 1e3:.1f} mm")
            m = load_measured(cid, r)
            if m is not None:
                ax.plot(m[:, 0], m[:, 1], mk, ms=5, color=c, mec=S.SURFACE)
        ax.set_title(cid)
        ax.set_xlabel("Time (s)")
    axes[0, 0].set_ylabel("Temperature (°C)")
    axes[0, 0].legend(loc="upper left", title="Distance from fiber",
                      title_fontsize=9, fontsize=9)
    fig.suptitle("Probe temperatures: dashed = static, solid = dynamic",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_2d_dynamic_probes.png", dpi=200)
    plt.close(fig)


def main():
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    runs = load_runs()
    if not runs:
        print("no results/dynamic_2d_*.npz files yet")
        return
    for cid, d in runs.items():
        mri = params.CANINE_DIAMETERS_MM[cid][0]
        s, y = float(d["static__lesion_diameter_mm"]), float(d["dynamic__lesion_diameter_mm"])
        rms = {}
        for m in ("static", "dynamic"):
            errs = []
            for k, r in enumerate(params.THERMOMETRY_RADII):
                meas = load_measured(cid, r)
                if meas is not None:
                    pred = np.interp(meas[:, 0], d[f"{m}__t"], d[f"{m}__probe_T"][:, k])
                    errs.append(pred - meas[:, 1])
            rms[m] = float(np.sqrt(np.mean(np.concatenate(errs) ** 2))) if errs else np.nan
        print(f"{cid}: diameter static {s:.2f} ({s - mri:+.2f}) | dynamic {y:.2f} "
              f"({y - mri:+.2f}) | MRI {mri:.2f} || temp RMS error static "
              f"{rms['static']:.1f} C, dynamic {rms['dynamic']:.1f} C || dynamic peak "
              f"{float(d['dynamic__T_max_field'].max()):.0f} C")
    diameters(runs)
    probes(runs)
    print(f"figures in {FIGS}")


if __name__ == "__main__":
    main()
