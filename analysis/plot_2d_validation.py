"""
Figures for the 2D static validation (results/validation_2d.npz).

  fig_2d_diameters.png       our predicted diameters vs MRI and vs Cao's model
  fig_2d_probe_temps.png     temperature at 5.6 / 7.0 / 8.4 mm for six canines
                             (overlays measured points if digitized CSVs exist:
                             results/validation/<canine>_<radius>mm.csv, e.g.
                             canine4_5.6mm.csv, two columns time_s,T_C, as
                             exported by WebPlotDigitizer; a header row is ok)
  fig_2d_canine4_map.png     temperature field and lesion contour, canine 4

Also prints a validation table.

Run from the project root:   python -m analysis.plot_2d_validation
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S
from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"
VALID = ROOT / "results" / "validation"


def load_measured(cid, radius_m):
    """Digitized MRT points for one probe, or None. Accepts an optional
    header row and either comma or semicolon separators."""
    f = VALID / f"{cid}_{radius_m * 1e3:.1f}mm.csv"
    if not f.exists():
        return None
    rows = []
    for line in f.read_text().splitlines():
        parts = line.replace(";", ",").split(",")
        try:
            rows.append([float(parts[0]), float(parts[1])])
        except (ValueError, IndexError):
            continue  # header or blank line
    return np.array(sorted(rows)) if rows else None


def get(d, cid, wl, key):
    return d[f"{cid}_{wl}__{key}"]


def table(d, ids):
    print(f"{'case':8s} {'MRI':>6s} {'ours1064':>9s} {'Cao1064':>8s} {'err':>6s} "
          f"{'ours980':>8s} {'Cao980':>7s}")
    errs = []
    for cid in ids:
        mri, c1064, c980 = params.CANINE_DIAMETERS_MM[cid]
        o1064 = float(get(d, cid, 1064, "lesion_diameter_mm"))
        o980 = float(get(d, cid, 980, "lesion_diameter_mm"))
        errs.append(o1064 - mri)
        print(f"{cid:8s} {mri:6.1f} {o1064:9.2f} {c1064:8.1f} {o1064 - mri:+6.2f} "
              f"{o980:8.2f} {c980:7.1f}")
    errs = np.array(errs)
    print(f"ours 1064 - MRI: mean {errs.mean():+.2f} mm, range "
          f"{errs.min():+.2f} to {errs.max():+.2f} mm (MRI digitized from Fig. 6A)")


def diameters(d, ids):
    mri = np.array([params.CANINE_DIAMETERS_MM[c][0] for c in ids])
    cao1064 = np.array([params.CANINE_DIAMETERS_MM[c][1] for c in ids])
    cao980 = np.array([params.CANINE_DIAMETERS_MM[c][2] for c in ids])
    o1064 = np.array([float(get(d, c, 1064, "lesion_diameter_mm")) for c in ids])
    o980 = np.array([float(get(d, c, 980, "lesion_diameter_mm")) for c in ids])

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), constrained_layout=True)
    lo = min(mri.min(), o1064.min(), o980.min(), cao980.min()) - 1.5
    hi = max(mri.max(), o1064.max(), cao1064.max()) + 1.5

    ax = axes[0]
    ax.plot([lo, hi], [lo, hi], color=S.NEUTRAL, lw=1, ls="--")
    ax.plot(mri, cao1064, "s", color=S.NEUTRAL, ms=8, mec=S.SURFACE, mew=1.5,
            label="Cao model (P1)")
    ax.plot(mri, o1064, "o", color=S.BLUE, ms=9, mec=S.SURFACE, mew=1.5,
            label="Our model (Monte Carlo)")
    for x, y, c in zip(mri, o1064, ids):
        left = c in ("canine5", "canine6")
        ax.annotate(c.replace("canine", "C"), (x, y), xytext=(-8 if left else 8, -3),
                    textcoords="offset points", ha="right" if left else "left",
                    color=S.INK_2, fontsize=9)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("MRI-measured diameter (mm, digitized from Fig. 6A)")
    ax.set_ylabel("Predicted diameter (mm)")
    ax.set_title("1064 nm vs measured lesions")
    ax.legend(loc="lower right")

    ax = axes[1]
    ax.plot([lo, hi], [lo, hi], color=S.NEUTRAL, lw=1, ls="--")
    ax.plot(cao1064, o1064, "o", color=S.BLUE, ms=9, mec=S.SURFACE, mew=1.5,
            label="1064 nm")
    ax.plot(cao980, o980, "D", color=S.ORANGE, ms=8, mec=S.SURFACE, mew=1.5,
            label="980 nm")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("Cao model diameter (mm)")
    ax.set_ylabel("Our model diameter (mm)")
    ax.set_title("Our model vs Cao's model")
    ax.legend(loc="lower right")
    fig.suptitle("2D static validation, six canines (Cao et al. 2023)",
                 color=S.INK, fontsize=13, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_2d_diameters.png", dpi=200)
    plt.close(fig)


def probe_temps(d, ids):
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.6), sharey=True,
                             constrained_layout=True)
    radii = params.THERMOMETRY_RADII
    any_meas = False
    for ax, cid in zip(axes.flat, ids):
        case = next(c for c in params.CANINE_CASES if c["id"] == cid)
        t = get(d, cid, 1064, "t")
        T = get(d, cid, 1064, "probe_T")
        for k, (r, c) in enumerate(zip(radii, S.ORDINAL_BLUE)):
            ax.plot(t, T[:, k], color=c, label=f"{r * 1e3:.1f} mm")
        for r, c, mk in zip(radii, S.ORDINAL_BLUE, ("s", "o", "^")):
            m = load_measured(cid, r)
            if m is not None:
                any_meas = True
                ax.plot(m[:, 0], m[:, 1], mk, ms=5, color=c, mec=S.SURFACE)
        ax.set_title(f"{cid}: {case['power_W']:g} W, "
                     f"{case['diffuser_length'] * 1e3:g} mm tip", fontsize=11)
        ax.set_xlabel("Time (s)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Temperature (°C)")
    axes[0, 0].legend(loc="upper left", title="Distance from fiber",
                      title_fontsize=9, fontsize=9)
    note = "lines = our model, points = digitized MRT" if any_meas else \
        "model only; add digitized Fig. 4 data in results/validation/"
    fig.suptitle(f"2D static model, 1064 nm: probe temperatures ({note})",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_2d_probe_temps.png", dpi=200)
    plt.close(fig)


def canine4_map(d):
    cid = "canine4"
    r = get(d, cid, 1064, "r_centers") * 1e3
    z = get(d, cid, 1064, "z_centers") * 1e3
    Tm = get(d, cid, 1064, "T_max_field")
    om = get(d, cid, 1064, "omega_d")
    fig, ax = plt.subplots(figsize=(5.0, 6.2), constrained_layout=True)
    im = ax.pcolormesh(r, z, Tm.T, cmap=S.SEQ_ORANGE, vmin=37, shading="nearest",
                       rasterized=True)
    ax.contour(r, z, om.T, levels=[1.0], colors=[S.INK], linewidths=1.8)
    ax.axvspan(0, r[0] - (r[1] - r[0]) / 2, color=S.GRID, lw=0)
    ax.set_xlim(0, 15)
    ax.set_ylim(-15, 15)
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_xlabel("Radius from fiber axis (mm)")
    ax.set_ylabel("Axial position z (mm)")
    ax.set_title("Canine 4, 15 W for 120 s\nline = lesion boundary (Ω = 1)")
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cb.set_label("Maximum temperature reached (°C)", color=S.INK_2)
    cb.outline.set_visible(False)
    fig.savefig(FIGS / "fig_2d_canine4_map.png", dpi=200)
    plt.close(fig)


def main():
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    d = dict(np.load(ROOT / "results" / "validation_2d.npz"))
    ids = [str(x) for x in d["ids"]]
    table(d, ids)
    diameters(d, ids)
    probe_temps(d, ids)
    canine4_map(d)
    print(f"figures in {FIGS}")


if __name__ == "__main__":
    main()
