"""
Figures and table for the cooldown runs (results/cooldown/), compared with
the laser-off runs (results/dynamic_2d_<canine>.npz).

  fig_2d_cooldown_errors.png   predicted - MRI diameter per canine: laser-off
                               (open) and after 10 min cooldown, coolant on
                               to coolant off (filled range)
  fig_2d_cooldown_growth.png   lesion diameter vs time around laser-off

Run from the project root:   python -m analysis.plot_2d_cooldown
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
COOL = ROOT / "results" / "cooldown"
FIGS = ROOT / "results" / "figures"
MODES = (("static", S.NEUTRAL), ("dynamic", S.BLUE))


def load():
    runs = {}
    for c in params.CANINE_CASES:
        cid = c["id"]
        files = {k: COOL / f"{cid}__coolant_{k}.npz" for k in ("on", "off")}
        base = ROOT / "results" / f"dynamic_2d_{cid}.npz"
        if all(f.exists() for f in files.values()) and base.exists():
            runs[cid] = {"laser_off": dict(np.load(base)),
                         **{k: dict(np.load(f)) for k, f in files.items()}}
    return runs


def diam(d, mode):
    return float(d[f"{mode}__lesion_diameter_mm"])


def settle_time(d, mode, frac=0.95):
    """Seconds after laser-off until the lesion has done `frac` of its
    post-laser growth."""
    t, R = d[f"{mode}__t"], d[f"{mode}__lesion_radius_t"]
    t_off = float(d[f"{mode}__time_s"])
    i0 = int(np.searchsorted(t, t_off))
    grow = R[-1] - R[i0]
    if grow <= 0:
        return 0.0
    k = int(np.argmax(R[i0:] >= R[i0] + frac * grow))
    return float(t[i0 + k] - t_off)


def table(runs):
    print(f"{'canine':8s} {'mode':8s} {'laser-off':>9s} {'cool on':>8s} {'cool off':>9s}"
          f" {'MRI':>6s} {'t95 on/off (s)':>15s}")
    errs = {(m, k): [] for m, _ in MODES for k in ("laser_off", "on", "off")}
    for cid, r in runs.items():
        mri = params.CANINE_DIAMETERS_MM[cid][0]
        for m, _ in MODES:
            v = {k: diam(r[k], m) for k in ("laser_off", "on", "off")}
            for k in v:
                errs[(m, k)].append(v[k] - mri)
            print(f"{cid:8s} {m:8s} {v['laser_off']:9.2f} {v['on']:8.2f} {v['off']:9.2f}"
                  f" {mri:6.2f} {settle_time(r['on'], m):7.0f}/{settle_time(r['off'], m):.0f}")
    print("\nmean |error| vs MRI (mm), all six canines:")
    for k, lab in (("laser_off", "laser-off"), ("on", "10 min, coolant on"),
                   ("off", "10 min, coolant off")):
        s, d = np.abs(errs[("static", k)]), np.abs(errs[("dynamic", k)])
        n_lt = sum(dy < st for dy, st in zip(errs[("dynamic", k)], errs[("static", k)]))
        print(f"  {lab:22s} static {s.mean():.2f}  dynamic {d.mean():.2f}  "
              f"(dynamic < static in {n_lt}/{len(s)})")


def fig_errors(runs):
    ids = list(runs)
    fig, ax = plt.subplots(figsize=(8.5, 0.55 * len(ids) + 1.8), constrained_layout=True)
    off = {"static": 0.12, "dynamic": -0.12}
    for i, cid in enumerate(ids):
        r, mri = runs[cid], params.CANINE_DIAMETERS_MM[cid][0]
        for m, c in MODES:
            y = i + off[m]
            e0 = diam(r["laser_off"], m) - mri
            e_on, e_off = diam(r["on"], m) - mri, diam(r["off"], m) - mri
            ax.plot([e_on, e_off], [y, y], color=c, lw=5, solid_capstyle="round",
                    alpha=0.9)
            ax.plot(e0, y, "o", ms=8, mfc=S.SURFACE, mec=c, mew=2)
    ax.axvline(0, color=S.INK_2, lw=1.2)
    ax.text(0, -0.75, " MRI", color=S.INK_2, fontsize=9, va="center")
    ax.set_yticks(range(len(ids)))
    ax.set_yticklabels([c.replace("canine", "Canine ") for c in ids])
    ax.set_ylim(len(ids) - 0.4, -1.0)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Predicted minus MRI lesion diameter (mm)")
    ax.plot([], [], "o", ms=8, mfc=S.SURFACE, mec=S.INK_2, mew=2, label="At laser-off")
    ax.plot([], [], color=S.INK_2, lw=5, label="After 10 min: coolant on → off")
    ax.plot([], [], "s", color=S.BLUE, label="Dynamic")
    ax.plot([], [], "s", color=S.NEUTRAL, label="Static")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=9, ncol=4)
    ax.set_title("Lesion diameter error at laser-off and after 10 min of cooldown")
    fig.savefig(FIGS / "fig_2d_cooldown_errors.png", dpi=200)
    plt.close(fig)


def fig_growth(runs):
    ids = list(runs)
    ncol = 3
    nrow = int(np.ceil(len(ids) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.3 * nrow),
                             constrained_layout=True, squeeze=False)
    for ax, cid in zip(axes.flat, ids):
        r = runs[cid]
        t_off = float(r["on"]["static__time_s"])
        for m, c in MODES:
            for k, ls in (("on", "-"), ("off", "--")):
                d = r[k]
                ax.plot(d[f"{m}__t"], 2e3 * d[f"{m}__lesion_radius_t"], color=c, ls=ls,
                        lw=1.8)
        ax.axvline(t_off, color=S.INK_2, lw=1, ls=":")
        ax.axhline(params.CANINE_DIAMETERS_MM[cid][0], color=S.ORANGE, lw=1.2)
        ax.set_xlim(0, t_off + 120)
        ax.set_title(cid.replace("canine", "Canine "))
        ax.set_xlabel("Time (s)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Lesion diameter (mm)")
    for ax in list(axes.flat)[len(ids):]:
        ax.set_visible(False)
    a = axes[0, 0]
    a.plot([], [], color=S.BLUE, label="Dynamic")
    a.plot([], [], color=S.NEUTRAL, label="Static")
    a.plot([], [], color=S.INK_2, ls="-", label="Coolant on")
    a.plot([], [], color=S.INK_2, ls="--", label="Coolant off")
    a.plot([], [], color=S.ORANGE, label="MRI")
    a.legend(loc="lower right", fontsize=8)
    fig.suptitle("Lesion growth after laser-off (dotted); runs continue to 10 min, "
                 "shown to laser-off + 2 min", color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_2d_cooldown_growth.png", dpi=200)
    plt.close(fig)


def main():
    runs = load()
    if not runs:
        print("no complete results/cooldown/ runs yet; run experiments.run_2d_cooldown")
        return
    table(runs)
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    fig_errors(runs)
    fig_growth(runs)
    print(f"figures in {FIGS}")


if __name__ == "__main__":
    main()
