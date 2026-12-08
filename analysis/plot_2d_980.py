"""
Table and figure for the 980 nm runs (results/wl980/), against the 1064 nm
baseline (results/cooldown/<canine>__coolant_on.npz). Same protocol for both:
600 s cooldown, coolant on.

  fig_2d_980.png   left : lesion diameter per canine, 1064 -> 980 nm, static
                          and dynamic, with the MRI (1064 nm treatment)
                   right: 980 - 1064 nm diameter shift: ours (static,
                          dynamic, static with Cao's 980 nm properties) vs
                          Cao2023's own models

Run from the project root:   python -m analysis.plot_2d_980
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"


def load():
    runs = {}
    for c in params.CANINE_CASES:
        cid = c["id"]
        f980 = ROOT / "results" / "wl980" / f"{cid}.npz"
        f1064 = ROOT / "results" / "cooldown" / f"{cid}__coolant_on.npz"
        if f980.exists() and f1064.exists():
            runs[cid] = {"980": dict(np.load(f980)), "1064": dict(np.load(f1064))}
    return runs


def diam(d, key):
    return float(d[f"{key}__lesion_diameter_mm"])


def diam_at_laser_off(d, key):
    t, R = d[f"{key}__t"], d[f"{key}__lesion_radius_t"]
    return 2e3 * float(R[int(np.searchsorted(t, float(d[f"{key}__time_s"])))])


def rows(runs):
    out = {}
    for cid, r in runs.items():
        mri, cao1064, cao980 = params.CANINE_DIAMETERS_MM[cid]
        out[cid] = dict(
            mri=mri, cao1064=cao1064, cao980=cao980,
            s1064=diam(r["1064"], "static"), d1064=diam(r["1064"], "dynamic"),
            s980=diam(r["980"], "yar_static"), d980=diam(r["980"], "yar_dynamic"),
            c980=diam(r["980"], "cao_static"),
            s1064_off=diam_at_laser_off(r["1064"], "static"),
            c980_off=diam_at_laser_off(r["980"], "cao_static"),
            cool1064=float(r["1064"]["static__mc_frac_coolant"][0]),
            cool980=float(r["980"]["yar_static__mc_frac_coolant"][0]),
            cool980_dyn_end=float(r["980"]["yar_dynamic__mc_frac_coolant"][-1]),
            cool1064_dyn_end=float(r["1064"]["dynamic__mc_frac_coolant"][-1]),
        )
    return out


def table(R):
    print(f"{'canine':8s} {'MRI':>6s} | {'static 1064':>11s} {'980':>6s} | "
          f"{'dyn 1064':>8s} {'980':>6s} | {'Cao-props 980':>13s} | "
          f"{'Cao model 1064':>14s} {'980':>6s}")
    for cid, x in R.items():
        print(f"{cid:8s} {x['mri']:6.2f} | {x['s1064']:11.2f} {x['s980']:6.2f} | "
              f"{x['d1064']:8.2f} {x['d980']:6.2f} | {x['c980']:13.2f} | "
              f"{x['cao1064']:14.2f} {x['cao980']:6.2f}")
    a = lambda k: np.array([x[k] for x in R.values()])
    print("\nmean 980 - 1064 nm shift (mm):")
    print(f"  ours static    {np.mean(a('s980') - a('s1064')):+.2f}  "
          f"(range {np.min(a('s980') - a('s1064')):+.2f} to {np.max(a('s980') - a('s1064')):+.2f})")
    print(f"  ours dynamic   {np.mean(a('d980') - a('d1064')):+.2f}  "
          f"(range {np.min(a('d980') - a('d1064')):+.2f} to {np.max(a('d980') - a('d1064')):+.2f})")
    print(f"  ours static, Cao's 980 props {np.mean(a('c980') - a('s1064')):+.2f}  "
          f"(at laser-off {np.mean(a('c980_off') - a('s1064_off')):+.2f})")
    print(f"  Cao2023 models {np.mean(a('cao980') - a('cao1064')):+.2f}")
    print("\nstatic - dynamic gap (mm):  1064 "
          f"{np.mean(a('s1064') - a('d1064')):.2f}   980 {np.mean(a('s980') - a('d980')):.2f}")
    print(f"dynamic < static at 980 nm in {int(np.sum(a('d980') < a('s980')))}/{len(R)}")
    print("hypothetical MAE vs the 1064 nm MRI (same tissue, other wavelength): "
          f"static 980 {np.mean(np.abs(a('s980') - a('mri'))):.2f}, "
          f"dynamic 980 {np.mean(np.abs(a('d980') - a('mri'))):.2f}")
    print(f"\ncoolant absorption at launch: 1064 {a('cool1064').mean():.3f}  "
          f"980 {a('cool980').mean():.3f};  end of dynamic run: 1064 "
          f"{a('cool1064_dyn_end').mean():.3f}  980 {a('cool980_dyn_end').mean():.3f}")


def figure(R):
    ids = list(R)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 0.6 * len(ids) + 2.2),
                                 constrained_layout=True, sharey=True)
    off = {"static": 0.14, "dynamic": -0.14}
    for i, cid in enumerate(ids):
        x = R[cid]
        for m, k in (("static", "s"), ("dynamic", "d")):
            y = i + off[m]
            ax.plot([x[f"{k}1064"], x[f"{k}980"]], [y, y], color=S.GRID, lw=3, zorder=1)
            ax.plot(x[f"{k}1064"], y, "o", ms=8, zorder=2, color=S.WAVELENGTH[1064],
                    mfc=S.WAVELENGTH[1064] if m == "dynamic" else S.SURFACE, mew=2)
            ax.plot(x[f"{k}980"], y, "o", ms=8, zorder=2, color=S.WAVELENGTH[980],
                    mfc=S.WAVELENGTH[980] if m == "dynamic" else S.SURFACE, mew=2)
        ax.plot([x["mri"]] * 2, [i - 0.35, i + 0.35], color=S.INK, lw=2)
        shifts = (("Static", x["s980"] - x["s1064"], S.NEUTRAL, "o"),
                  ("Dynamic", x["d980"] - x["d1064"], S.BLUE, "o"),
                  ("Static, Cao's 980 properties", x["c980"] - x["s1064"], S.ORANGE, "D"),
                  ("Cao2023 models", x["cao980"] - x["cao1064"], S.INK, "s"))
        for j, (lab, v, c, mk) in enumerate(shifts):
            bx.plot(v, i + 0.21 - 0.14 * j, mk, ms=7, color=c,
                    label=lab if i == 0 else None)
    ax.set_yticks(range(len(ids)))
    ax.set_yticklabels([c.replace("canine", "Canine ") for c in ids])
    ax.set_ylim(len(ids) - 0.5, -0.6)
    for a in (ax, bx):
        a.grid(axis="y", visible=False)
    ax.set_xlabel("Lesion diameter (mm)")
    ax.set_title("Lesion diameter: 1064 → 980 nm")
    ax.plot([], [], "o", ms=8, color=S.WAVELENGTH[1064], label="1064 nm")
    ax.plot([], [], "o", ms=8, color=S.WAVELENGTH[980], label="980 nm")
    ax.plot([], [], "o", ms=8, mfc=S.SURFACE, mec=S.INK_2, mew=2, label="Static (open)")
    ax.plot([], [], "o", ms=8, color=S.INK_2, label="Dynamic (filled)")
    ax.plot([], [], color=S.INK, lw=2, label="MRI (1064 nm)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8.5, ncol=3)
    bx.axvline(0, color=S.INK_2, lw=1.2)
    bx.set_xlabel("980 nm minus 1064 nm diameter (mm)")
    bx.set_title("Wavelength shift: ours vs Cao2023")
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8.5, ncol=2)
    fig.savefig(FIGS / "fig_2d_980.png", dpi=200)
    plt.close(fig)


def main():
    runs = load()
    if not runs:
        print("no results/wl980/ runs yet; run experiments.run_2d_980")
        return
    R = rows(runs)
    table(R)
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    figure(R)
    print(f"figure -> {FIGS / 'fig_2d_980.png'}")


if __name__ == "__main__":
    main()
