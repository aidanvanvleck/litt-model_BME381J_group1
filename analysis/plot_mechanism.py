"""
Mechanism figure for the presentation: why the dynamic lesion is smaller.
Canine 4 (15 W, 120 s), headline runs (results/cooldown/canine4__coolant_on.npz).

  fig_mechanism.png
    A  absorbed laser power vs radius at the midplane, static vs dynamic
       (dynamic = last Monte Carlo update before laser-off), coagulated
       zone shaded
    B  absorption centroid vs time: static constant, dynamic moving inward
    C  maximum temperature reached vs radius, with each lesion edge marked

Run from the project root:   python -m analysis.plot_mechanism
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"
CID = "canine4"


def main():
    d = dict(np.load(ROOT / "results" / "cooldown" / f"{CID}__coolant_on.npz"))
    r = d["static__r_centers"] * 1e3
    iz = int(np.argmin(np.abs(d["static__z_centers"])))
    t_off = float(d["static__time_s"])
    S.apply()
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3), constrained_layout=True)

    # A: where the light is absorbed
    ax = axes[0]
    mus_n = d["static__mu_s_final"][0, iz]
    coag = d["dynamic__mu_s_final"][:, iz] > 0.5 * (mus_n + d["dynamic__mu_s_final"].max())
    if coag.any():
        ax.axvspan(r[0], r[coag].max(), color=S.GRID, lw=0)
        ax.text(r[coag].max() / 2 + r[0] / 2, 0.02, "coagulated\nshell", ha="center",
                va="bottom", fontsize=9, color=S.INK_2, transform=ax.get_xaxis_transform())
    for m, c, lab in (("static", S.NEUTRAL, "Static"), ("dynamic", S.BLUE, "Dynamic")):
        ax.plot(r, d[f"{m}__Q_final"][:, iz] / 1e6, color=c, label=lab)
    ax.set_yscale("log")
    ax.set_xlim(0, 15)
    ax.set_ylim(bottom=1e-2)
    ax.set_xlabel("Radius from fiber axis (mm)")
    ax.set_ylabel("Absorbed laser power (W/cm³)")
    ax.set_title("A. Coagulated shell traps the light")
    ax.legend(loc="upper right")

    # B: absorption centroid over time
    ax = axes[1]
    t, c = d["dynamic__mc_t"], d["dynamic__mc_absorption_centroid"] * 1e3
    on = t <= t_off
    c0 = float(d["static__mc_absorption_centroid"][0]) * 1e3
    ax.plot([0, t_off], [c0, c0], color=S.NEUTRAL, label="Static")
    ax.step(t[on], c[on], where="post", color=S.BLUE, label="Dynamic")
    ax.text(t_off, c0, f" {c0:.1f} mm", va="center", fontsize=9, color=S.INK_2)
    ax.text(t[on][-1], c[on][-1], f" {c[on][-1]:.1f} mm", va="center", fontsize=9, color=S.INK_2)
    ax.set_xlim(0, t_off * 1.15)
    ax.set_ylim(0, 6.5)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Absorption centroid (mm from axis)")
    ax.set_title("B. Absorption moves toward the catheter")
    ax.legend(loc="center right")

    # C: max temperature and lesion edge
    ax = axes[2]
    for m, c, lab in (("static", S.NEUTRAL, "Static"), ("dynamic", S.BLUE, "Dynamic")):
        ax.plot(r, d[f"{m}__T_max_field"][:, iz], color=c, label=lab)
        R = float(d[f"{m}__lesion_diameter_mm"]) / 2
        ax.axvline(R, color=c, ls="--", lw=1.2)
        left = m == "dynamic"
        ax.text(R, 0.97, f"edge {R:.1f} mm " if left else f" edge {R:.1f} mm", color=c,
                fontsize=9, va="top", ha="right" if left else "left",
                transform=ax.get_xaxis_transform())
    ax.set_xlim(0, 15)
    ax.set_xlabel("Radius from fiber axis (mm)")
    ax.set_ylabel("Maximum temperature reached (°C)")
    ax.set_title("C. Hotter at the wall, cooler at the edge")
    ax.legend(loc="center right")

    fig.suptitle(f"Canine 4 (15 W, 120 s), midplane: the same light absorbed closer "
                 f"to the cooled catheter gives a smaller lesion",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "fig_mechanism.png", dpi=200)
    plt.close(fig)
    print(f"figure -> {FIGS / 'fig_mechanism.png'}")
    for m in ("static", "dynamic"):
        T = d[f"{m}__T_max_field"][:, iz]
        print(f"{m}: peak {T.max():.0f} C, lesion radius "
              f"{float(d[f'{m}__lesion_diameter_mm']) / 2:.2f} mm, T_max at 5 mm "
              f"{np.interp(5, r, T):.0f} C, coolant {d[f'{m}__mc_frac_coolant'][-1]:.3f}")


if __name__ == "__main__":
    main()
