"""
Table and figure for the vaporization runs (results/vapor/), each compared
with the matching run without vaporization.

  fig_2d_vapor.png   predicted - MRI diameter per canine, without (open) and
                     with (filled) vaporization; one panel per catheter wall

Run from the project root:   python -m analysis.plot_2d_vapor
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from analysis.plot_2d_wall import probe_rms
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
VAP = ROOT / "results" / "vapor"
FIGS = ROOT / "results" / "figures"
MODES = (("static", S.NEUTRAL), ("dynamic", S.BLUE))
WALLS = {
    "fixed": ("Fixed 25 °C wall", lambda cid: ROOT / "results" / "cooldown" / f"{cid}__coolant_on.npz"),
    "h1700": ("Wall h = 1700 W/m²·K", lambda cid: ROOT / "results" / "wall" / f"{cid}__h1700.npz"),
}


def load():
    """{wall: {canine: {'no_vap': npz, 'vap': npz}}}"""
    runs = {}
    for wall, (_, base) in WALLS.items():
        for c in params.CANINE_CASES:
            f_v, f_b = VAP / f"{c['id']}__{wall}.npz", base(c["id"])
            if f_v.exists() and f_b.exists():
                runs.setdefault(wall, {})[c["id"]] = {"no_vap": dict(np.load(f_b)),
                                                      "vap": dict(np.load(f_v))}
    return runs


def err(d, m, cid):
    return float(d[f"{m}__lesion_diameter_mm"]) - params.CANINE_DIAMETERS_MM[cid][0]


def table(runs):
    for wall, by in runs.items():
        ids = list(by)
        print(f"\n== {WALLS[wall][0]} ({len(ids)} canines)")
        print(f"{'':8s} {'MAE':>12s} {'bias':>14s} {'probe RMS':>12s} {'probe 5.6':>12s}"
              f" {'peak C':>10s}   (no vapor -> vapor)")
        for m, _ in MODES:
            out = []
            for key in ("no_vap", "vap"):
                e = np.array([err(by[c][key], m, c) for c in ids])
                out.append((np.mean(np.abs(e)), np.mean(e),
                            np.nanmean([probe_rms(by[c][key], m, c) for c in ids]),
                            np.nanmean([probe_rms(by[c][key], m, c, k_only=0) for c in ids]),
                            max(float(by[c][key][f"{m}__T_peak"].max()) for c in ids)))
            (a0, b0, r0, p0, t0), (a1, b1, r1, p1, t1) = out
            print(f"{m:8s} {a0:5.2f}->{a1:<5.2f} {b0:+6.2f}->{b1:<+6.2f} {r0:5.1f}->{r1:<5.1f}"
                  f" {p0:5.1f}->{p1:<5.1f} {t0:4.0f}->{t1:<4.0f}")
        n_lt = sum(err(by[c]["vap"], "dynamic", c) < err(by[c]["vap"], "static", c) for c in ids)
        print(f"dynamic < static with vaporization: {n_lt}/{len(ids)}")
        print(f"{'canine':8s} {'mode':8s} {'diam no->vap':>14s} {'boiled J (% of E)':>18s} {'dried mm3':>10s}")
        for c in ids:
            case = next(k for k in params.CANINE_CASES if k["id"] == c)
            E = case["power_W"] * case["time_s"]
            for m, _ in MODES:
                v = by[c]["vap"]
                print(f"{c:8s} {m:8s} {float(by[c]['no_vap'][f'{m}__lesion_diameter_mm']):6.2f}->"
                      f"{float(v[f'{m}__lesion_diameter_mm']):<6.2f} "
                      f"{float(v[f'{m}__vapor_energy_J']):7.0f} ({100 * float(v[f'{m}__vapor_energy_J']) / E:4.1f}%)"
                      f" {float(v[f'{m}__dried_volume_mm3']):10.1f}")


def figure(runs):
    walls = [w for w in WALLS if w in runs]
    ids = list(runs[walls[0]])
    fig, axes = plt.subplots(1, len(walls), figsize=(6.2 * len(walls), 0.55 * len(ids) + 2.0),
                             sharey=True, constrained_layout=True, squeeze=False)
    off = {"static": 0.12, "dynamic": -0.12}
    for ax, wall in zip(axes[0], walls):
        by = runs[wall]
        for i, cid in enumerate(ids):
            for m, c in MODES:
                y = i + off[m]
                e0, e1 = err(by[cid]["no_vap"], m, cid), err(by[cid]["vap"], m, cid)
                ax.annotate("", xy=(e1, y), xytext=(e0, y),
                            arrowprops=dict(arrowstyle="-|>", color=c, lw=1.5))
                ax.plot(e0, y, "o", ms=8, mfc=S.SURFACE, mec=c, mew=2)
                ax.plot(e1, y, "o", ms=8, color=c, mec=S.SURFACE, mew=1.5)
        ax.axvline(0, color=S.INK_2, lw=1.2)
        ax.set_title(WALLS[wall][0])
        ax.set_xlabel("Predicted minus MRI lesion diameter (mm)")
        ax.grid(axis="y", visible=False)
    axes[0, 0].set_yticks(range(len(ids)))
    axes[0, 0].set_yticklabels([c.replace("canine", "Canine ") for c in ids])
    axes[0, 0].set_ylim(len(ids) - 0.4, -0.6)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=8, mfc=S.SURFACE, mec=S.INK_2, mew=2,
                          label="Without vaporization"),
               plt.Line2D([], [], marker="o", ls="", ms=8, color=S.INK_2, label="With vaporization"),
               plt.Line2D([], [], marker="s", ls="", color=S.BLUE, label="Dynamic"),
               plt.Line2D([], [], marker="s", ls="", color=S.NEUTRAL, label="Static")]
    fig.legend(handles=handles, loc="outside lower center", ncol=4, fontsize=9, frameon=False)
    fig.suptitle("Effect of tissue-water vaporization on lesion diameter (10 min after laser-off)",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_2d_vapor.png", dpi=200)
    plt.close(fig)


def main():
    runs = load()
    if not runs:
        print("no results/vapor/ runs yet; run experiments.run_2d_vapor")
        return
    table(runs)
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    figure(runs)
    print(f"\nfigure -> {FIGS / 'fig_2d_vapor.png'}")


if __name__ == "__main__":
    main()
