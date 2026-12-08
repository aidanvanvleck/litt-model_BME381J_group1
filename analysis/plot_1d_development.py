"""
Figures for the 1D development study (results/dev_1d.npz).

  fig_1d_convergence.png   lesion diameter vs Monte Carlo update interval
  fig_1d_controls.png      temperature at 7 mm and lesion growth: static,
                           negative control, positive control
  fig_1d_mechanism.png     absorption moving inward / light outside dropping
  fig_1d_preview_2x2.png   980 vs 1064, static vs dynamic (test properties)

Run from the project root:   python -m analysis.plot_1d_development
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"


def get(d, tag, key):
    return d[f"{tag}__{key}"]


def convergence(d):
    ivals = d["intervals"]
    diam = np.array([float(get(d, f"positive_dt{v:g}", "lesion_diameter_mm")) for v in ivals])
    static = np.array([float(get(d, f"static_seed{s}", "lesion_diameter_mm")) for s in (1, 2, 3)])
    n_runs = [len(get(d, f"positive_dt{v:g}", "mc_t")) for v in ivals]

    fig, ax = plt.subplots(figsize=(6.6, 4.2), constrained_layout=True)
    ax.axhspan(static.min(), static.max(), color=S.GRID, lw=0)
    ax.axhline(static.mean(), color=S.NEUTRAL, lw=1.5, ls="--")
    ax.annotate("Static model (3 seeds overlap)", (ivals.min(), static.mean()),
                xytext=(0, -6), textcoords="offset points", va="top",
                ha="right", color=S.INK_2, fontsize=10)
    ax.plot(ivals, diam, "-o", color=S.BLUE, ms=7, mec=S.SURFACE, mew=1.5,
            label="Dynamic, test properties (scattering ×3)")
    for x, y, n in zip(ivals, diam, n_runs):
        ax.annotate(f"{n} MC", (x, y), xytext=(0, -16), textcoords="offset points",
                    ha="center", color=S.INK_2, fontsize=9)
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_xticks(ivals)
    ax.set_xticklabels([f"{v:g}" for v in ivals])
    ax.minorticks_off()
    ax.set_xlabel("Monte Carlo update interval (s), long → short")
    ax.set_ylabel("Lesion diameter (mm)")
    lo = min(diam.min(), static.min())
    hi = max(diam.max(), static.max())
    pad = 0.15 * (hi - lo)
    ax.set_ylim(lo - 2 * pad, hi + 2 * pad)
    ax.set_title("1D: dynamic lesion size converges as updates get more frequent")
    ax.legend(loc="center right")
    fig.savefig(FIGS / "fig_1d_convergence.png", dpi=200)
    plt.close(fig)


def controls(d, best):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    runs = [("static_seed1", "Static", S.NEUTRAL, "-"),
            ("negative_control", "Negative control", S.BLUE, ":"),
            (best, "Positive control (scattering ×3)", S.ORANGE, "-")]
    ax = axes[0]
    for tag, lab, c, ls in runs:
        t = get(d, tag, "t")
        T = get(d, tag, "probe_T")[:, 1]
        ax.plot(t, T, color=c, ls=ls, lw=2.5 if ls == ":" else 2, label=lab)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Temperature at 7.0 mm (°C)")
    ax.set_title("Temperature 7 mm from the fiber")
    ax.legend(loc="lower right")

    ax = axes[1]
    for tag, lab, c, ls in runs:
        t = get(d, tag, "t")
        R = get(d, tag, "lesion_radius_t") * 2e3
        ax.plot(t, R, color=c, ls=ls, lw=2.5 if ls == ":" else 2, label=lab)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Lesion diameter, Ω = 1 (mm)")
    ax.set_title("Lesion growth")
    ax.annotate("lesion first appears ~3 mm out:\nthe 25 °C catheter keeps\nadjacent tissue below threshold",
                (20, 6), xytext=(28, 1.5), color=S.INK_2, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=S.NEUTRAL, lw=0.8))
    fig.suptitle("1D controls: negative control overlays static exactly",
                 color=S.INK, fontsize=13, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_1d_controls.png", dpi=200)
    plt.close(fig)


def mechanism(d, best):
    t = get(d, best, "mc_t")
    cen = get(d, best, "mc_absorption_centroid") * 1e3
    det = get(d, best, "mc_detector_fluence")
    rdet = float(get(d, best, "detector_radius")) * 1e3
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
    ax = axes[0]
    ax.plot(t, cen, color=S.ORANGE)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Absorption centroid (mm from axis)")
    ax.set_title("Absorbed power moves toward the fiber")
    ax = axes[1]
    ax.plot(t, det / det[0], color=S.ORANGE)
    ax.axhline(1.0, color=S.NEUTRAL, lw=1, ls="--")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Fluence / initial fluence")
    ax.set_title(f"Light reaching a detector at {rdet:.1f} mm")
    fig.suptitle("1D positive control: the coagulated shell traps light",
                 color=S.INK, fontsize=13, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_1d_mechanism.png", dpi=200)
    plt.close(fig)


def preview(d):
    wls = (1064, 980)
    st = [float(get(d, f"preview_{w}_static", "lesion_diameter_mm")) for w in wls]
    dy = [float(get(d, f"preview_{w}_dynamic", "lesion_diameter_mm")) for w in wls]
    x = np.arange(len(wls))
    w = 0.36
    fig, ax = plt.subplots(figsize=(6, 4.2), constrained_layout=True)
    b1 = ax.bar(x - w / 2 - 0.01, st, w, color=S.NEUTRAL, label="Static")
    b2 = ax.bar(x + w / 2 + 0.01, dy, w, color=S.BLUE, label="Dynamic")
    for bars in (b1, b2):
        for b in bars:
            ax.annotate(f"{b.get_height():.1f}", (b.get_x() + b.get_width() / 2,
                        b.get_height()), xytext=(0, 3), textcoords="offset points",
                        ha="center", color=S.INK_2, fontsize=10)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{w} nm" for w in wls])
    ax.set_ylabel("Lesion diameter (mm)")
    ax.set_ylim(0, max(st + dy) * 1.18)
    ax.grid(axis="x", visible=False)
    ax.set_title("1D 2×2 preview (test properties: scattering ×3)")
    ax.legend(loc="upper right", ncol=2)
    fig.savefig(FIGS / "fig_1d_preview_2x2.png", dpi=200)
    plt.close(fig)


def main():
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    d = dict(np.load(ROOT / "results" / "dev_1d.npz"))
    best = f"positive_dt{min(d['intervals']):g}"
    convergence(d)
    controls(d, best)
    mechanism(d, best)
    preview(d)
    print(f"figures in {FIGS}")


if __name__ == "__main__":
    main()
