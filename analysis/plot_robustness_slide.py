"""
Slide figure for robustness: static vs dynamic mean |error| vs MRI under every
model variant (same sources as analysis/summary_tables.py).

  fig_robustness_slide.png   one row per variant: static and dynamic MAE
                             joined; sensitivity sweep shown as ranges;
                             variants ruled out by the probes faded;
                             right column = canines with dynamic < static

Run from the project root:   python -m analysis.plot_robustness_slide
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from analysis.summary_tables import RES, _d, load_set, stats

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"


def sensitivity_ranges():
    sens = {}
    for f in sorted((RES / "sensitivity").glob("*__*.npz")):
        cid, case = f.stem.split("__", 1)
        sens.setdefault(case, {})[cid] = dict(np.load(f))
    base = sens["baseline"]
    out = []
    for case, by in sens.items():
        pairs = {c: (_d(d, "static") if "static__lesion_diameter_mm" in d else _d(base[c], "static"),
                     _d(d, "dynamic")) for c, d in by.items()}
        out.append(stats(pairs))
    k = lambda key: np.array([o[key] for o in out])
    return dict(static=(k("static_mae").min(), k("static_mae").max()),
                dyn=(k("dyn_mae").min(), k("dyn_mae").max()),
                count=f"{min(k('n_lt'))}/{out[0]['n']}, all {len(out)}")


def main():
    rows = [  # label, group, pattern, faded
        ("Headline: 10 min cooldown, coolant on", "Timing", "cooldown/{cid}__coolant_on.npz", False),
        ("At laser-off", "Timing", "dynamic_2d_{cid}.npz", False),
        ("Coolant off after laser-off", "Timing", "cooldown/{cid}__coolant_off.npz", False),
        ("Convective wall, h = 3400", "Catheter cooling", "wall/{cid}__h3400.npz", False),
        ("Convective wall, h = 1700", "Catheter cooling", "wall/{cid}__h1700.npz", False),
        ("Vaporization, fixed wall", "Boiling", "vapor/{cid}__fixed.npz", False),
        ("Vaporization, h = 1700", "Boiling", "vapor/{cid}__h1700.npz", False),
        ("SENS", "Properties", None, False),
        ("Convective wall, h = 850*", "Ruled out", "wall/{cid}__h850.npz", True),
        ("Convective wall, h = 250*", "Ruled out", "wall/{cid}__h250.npz", True),
    ]
    S.apply()
    fig, ax = plt.subplots(figsize=(11, 6.0))
    fig.subplots_adjust(left=0.27, right=0.97, top=0.9, bottom=0.15)
    labels = []
    for i, (lab, grp, pat, faded) in enumerate(rows):
        a = 0.35 if faded else 1.0
        if lab == "SENS":
            sr = sensitivity_ranges()
            labels.append("Optical properties ±, kinetics ×0.01–100\n(18 cases, laser-off)")
            for (lo, hi), c in ((sr["static"], S.NEUTRAL), (sr["dyn"], S.BLUE)):
                ax.plot([lo, hi], [i, i], color=c, lw=7, solid_capstyle="round", alpha=0.9)
            ax.plot([sr["dyn"][1], sr["static"][0]], [i, i], color=S.GRID, lw=2, zorder=0)
            count = sr["count"]
        else:
            st = stats(load_set(pat))
            labels.append(lab)
            ax.plot([st["dyn_mae"], st["static_mae"]], [i, i], color=S.GRID, lw=2, zorder=0)
            ax.plot(st["static_mae"], i, "o", ms=10, color=S.NEUTRAL, alpha=a)
            ax.plot(st["dyn_mae"], i, "o", ms=10, color=S.BLUE, alpha=a)
            count = f"{st['n_lt']}/{st['n']}"
        ax.text(4.55, i, count, va="center", ha="center", fontsize=10,
                color=S.INK_2 if faded else S.INK)
        if i == 0:
            ax.axhspan(-0.5, 0.5, color=S.GRID, alpha=0.45, lw=0, zorder=-1)
    ax.text(4.55, -0.55,"dynamic\n< static", ha="center", va="bottom", fontsize=9,
            color=S.INK_2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=10)
    for t, (_, _, _, faded) in zip(ax.get_yticklabels(), rows):
        if faded:
            t.set_color(S.NEUTRAL)
    ax.set_ylim(len(rows) - 0.5, -1.3)
    ax.set_xlim(0, 4.9)
    ax.set_xticks(np.arange(0, 4.5, 0.5))
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Mean absolute error vs MRI (mm)")
    ax.plot([], [], "o", ms=9, color=S.NEUTRAL, label="Static")
    ax.plot([], [], "o", ms=9, color=S.BLUE, label="Dynamic")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, 1.0), ncol=2)
    ax.set_title("Dynamic < static in every variant; dynamic stays within 1 mm of MRI in "
                 "every plausible one", loc="left")
    fig.text(0.01, 0.015, "* Too little cooling for the measured temperatures: dynamic runs hot at the "
             "probes (+1.9 °C at h = 850, +4.4 °C at h = 250, vs +0.2 °C fixed wall). "
             "h in W/m²K.", fontsize=9, color=S.INK_2)
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "fig_robustness_slide.png", dpi=200)
    plt.close(fig)
    print(f"figure -> {FIGS / 'fig_robustness_slide.png'}")


if __name__ == "__main__":
    main()
