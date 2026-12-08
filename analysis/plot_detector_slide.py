"""
Proposed-experiment figure: predicted fluence rate at an interstitial probe
10 mm from the fiber axis (midplane) during the ablation, static vs dynamic.
Headline runs (results/cooldown/<canine>__coolant_on.npz).

  fig_detector_slide.png   fluence / value at laser-on vs time, canines 1 and 6
                           (smallest and largest dose); static is flat at 1

Run from the project root:   python -m analysis.plot_detector_slide
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"
SHOW = (("canine1", S.ORDINAL_BLUE[2], "Canine 1 (10 W, 90 s)"),
        ("canine6", S.ORDINAL_BLUE[0], "Canine 6 (15 W, 180 s)"))


def main():
    S.apply()
    fig, ax = plt.subplots(figsize=(6.4, 4.0), constrained_layout=True)
    t_max = 0
    for cid, c, lab in SHOW:
        d = dict(np.load(ROOT / "results" / "cooldown" / f"{cid}__coolant_on.npz"))
        t, F = d["dynamic__mc_t"], d["dynamic__mc_detector_fluence"]
        on = t <= float(d["dynamic__time_s"])
        t_end = float(d["dynamic__time_s"])
        tt = np.append(t[on], t_end)
        FF = np.append(F[on], F[on][-1]) / F[0] * 100
        ax.step(tt, FF, where="post", color=c, lw=2.2, label=f"Dynamic, {lab}")
        ax.text(t_end + 3, FF[-1], f"{FF[-1]:.0f}%", va="center", fontsize=9, color=c)
        t_max = max(t_max, t_end)
    ax.plot([0, t_max], [100, 100], color=S.NEUTRAL, lw=2.2, ls="--", label="Static (both)")
    ax.set_xlim(0, t_max * 1.1)
    ax.set_ylim(0, 110)
    ax.set_xlabel("Time after laser-on (s)")
    ax.set_ylabel("Light at probe, % of starting value")
    ax.set_title("Predicted light at a probe 10 mm from the fiber")
    ax.legend(loc="center right", fontsize=9)
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "fig_detector_slide.png", dpi=200)
    plt.close(fig)
    print(f"figure -> {FIGS / 'fig_detector_slide.png'}")


if __name__ == "__main__":
    main()
