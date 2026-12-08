"""
Slide figure for the probe-temperature check (headline runs,
results/cooldown/<canine>__coolant_on.npz; MR thermometry from Cao Fig. 4,
digitized, which covers the laser-on period only).

  fig_probe_slide.png
    A  canine 4: model vs MR thermometry at 5.6, 7.0, 8.4 mm
    B  all six canines: mean temperature error (model - MR thermometry) per
       probe, static vs dynamic; whiskers = range across canines

Run from the project root:   python -m analysis.plot_probe_slide
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from analysis.plot_2d_validation import load_measured
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"
RADII = params.THERMOMETRY_RADII
SHOW = "canine4"


def run(cid):
    return dict(np.load(ROOT / "results" / "cooldown" / f"{cid}__coolant_on.npz"))


def bias(d, mode, cid, k):
    m = load_measured(cid, RADII[k])
    pred = np.interp(m[:, 0], d[f"{mode}__t"], d[f"{mode}__probe_T"][:, k])
    e = pred - m[:, 1]
    return e.mean(), np.sqrt(np.mean(e ** 2))


def main():
    S.apply()
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.5, 4.6), constrained_layout=True,
                                 gridspec_kw={"width_ratios": [1.25, 1]})

    d = run(SHOW)
    t_off = float(d["static__time_s"])
    for k, (r, c, mk) in enumerate(zip(RADII, S.ORDINAL_BLUE, ("s", "o", "^"))):
        on = d["static__t"] <= t_off
        ax.plot(d["static__t"][on], d["static__probe_T"][on, k], color=c, ls="--", lw=1.6)
        ax.plot(d["dynamic__t"][on], d["dynamic__probe_T"][on, k], color=c, lw=2)
        m = load_measured(SHOW, r)
        ax.plot(m[:, 0], m[:, 1], mk, ms=6, color=c, mec=S.SURFACE)
        ax.text(t_off + 2, d["dynamic__probe_T"][on, k][-1], f"{r * 1e3:.1f} mm",
                color=c, va="center", fontsize=9)
    ax.set_xlim(0, t_off * 1.12)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Temperature (°C)")
    ax.set_title("A. Canine 4 (15 W, 120 s)")
    ax.plot([], [], color=S.INK_2, ls="--", label="Static")
    ax.plot([], [], color=S.INK_2, label="Dynamic")
    ax.plot([], [], "o", color=S.INK_2, label="MR thermometry")
    ax.legend(loc="upper left")

    rows = {m: np.array([[bias(run(c["id"]), m, c["id"], k) for k in range(3)]
                         for c in params.CANINE_CASES]) for m in ("static", "dynamic")}
    x = np.arange(3)
    for m, c, off in (("static", S.NEUTRAL, -0.12), ("dynamic", S.BLUE, 0.12)):
        b = rows[m][:, :, 0]
        mean = b.mean(axis=0)
        bx.errorbar(x + off, mean, yerr=[mean - b.min(axis=0), b.max(axis=0) - mean],
                    fmt="o", ms=8, color=c, capsize=4, lw=1.8, label=m.capitalize())
        for xi, v in zip(x + off, mean):
            bx.text(xi + (0.09 if off > 0 else -0.09), v, f"{v:+.1f}", va="center",
                    ha="left" if off > 0 else "right", fontsize=9, color=c)
    bx.axhline(0, color=S.INK_2, lw=1.2)
    bx.set_xticks(x)
    bx.set_xticklabels([f"{r * 1e3:.1f} mm" for r in RADII])
    bx.set_xlim(-0.5, 2.5)
    bx.set_xlabel("Probe distance from fiber")
    bx.set_ylabel("Model − measured temperature (°C)")
    bx.set_title("B. All six canines: mean error (range)")
    bx.grid(axis="x", visible=False)
    bx.legend(loc="upper left")

    fig.suptitle("Probe temperatures: static runs 6 °C hot at 7.0 and 8.4 mm; "
                 "dynamic is within ~1.5 °C there", color=S.INK, fontsize=12,
                 x=0.01, ha="left")
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "fig_probe_slide.png", dpi=200)
    plt.close(fig)
    print(f"figure -> {FIGS / 'fig_probe_slide.png'}")
    for m in ("static", "dynamic"):
        b, s = rows[m][:, :, 0], rows[m][:, :, 1]
        print(m, "mean bias per probe", np.round(b.mean(axis=0), 2),
              "| mean RMS per probe", np.round(s.mean(axis=0), 2))


if __name__ == "__main__":
    main()
