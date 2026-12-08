"""
Figures for the static Monte Carlo demo.

  fig_absorbed_power_maps.png   log10 absorbed power, 1064 vs 980 nm
  fig_midplane_profiles.png     absorbed power vs radius at the tip midplane
  fig_mc_vs_diffusion.png       verification: MC fluence vs diffusion theory

Run from the project root:   python -m analysis.plot_static_mc_demo
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.special import k0

from litt_model import params

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "static_mc_demo.npz"
FIGS = ROOT / "results" / "figures"

# Colors: categorical slot 1 / 2 (validated pair), one-hue blue sequential ramp.
C = {1064: "#2a78d6", 980: "#eb6834"}
INK = "#1f1f1e"
INK_2 = "#5f5e5a"
GRID = "#e4e3de"
SURFACE = "#fcfcfb"
SEQ = LinearSegmentedColormap.from_list(
    "blue_seq", ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5",
                 "#256abf", "#184f95", "#0d366b"])

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK_2,
    "xtick.color": INK_2, "ytick.color": INK_2, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "font.size": 11, "axes.titlesize": 12, "axes.titleweight": "regular",
    "lines.linewidth": 2,
})


def absorbed_power_maps(d):
    r_mm, z_mm = d["r"] * 1e3, d["z"] * 1e3
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 6.0), sharey=True,
                             constrained_layout=True)
    win = (r_mm[:, None] <= 10) & (np.abs(z_mm)[None, :] <= 12)
    vis = np.concatenate([d["Q_1064"][win], d["Q_980"][win]]) * 1e-6
    vmax = np.log10(vis.max())
    vmin = np.log10(np.percentile(vis[vis > 0], 1))
    for ax, wl in zip(axes, (1064, 980)):
        Q = d[f"Q_{wl}"] * 1e-6  # W/m^3 -> W/cm^3
        with np.errstate(divide="ignore"):
            logQ = np.log10(Q)
        im = ax.pcolormesh(r_mm, z_mm, logQ.T, cmap=SEQ, vmin=vmin, vmax=vmax,
                           shading="nearest", rasterized=True)
        ax.axvspan(0, d["r_c"] * 1e3, color=GRID, lw=0)
        half = d["diffuser_length"] * 1e3 / 2
        ax.plot([0, 0], [-half, half], color=INK, lw=3, solid_capstyle="butt")
        ax.set_xlim(0, 10)
        ax.set_ylim(-12, 12)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_title(f"{wl} nm", color=INK)
        ax.set_xlabel("Radius from fiber axis (mm)")
    axes[0].set_ylabel("Axial position z (mm)")
    cb = fig.colorbar(im, ax=axes, shrink=0.85, pad=0.02)
    cb.set_label("log$_{10}$ absorbed power (W/cm³ per W launched)", color=INK_2)
    cb.outline.set_visible(False)
    fig.suptitle("Absorbed power, native brain (static model)",
                 color=INK, fontsize=13)
    fig.savefig(FIGS / "fig_absorbed_power_maps.png", dpi=200)
    plt.close(fig)


def midplane_profiles(d):
    r_mm = d["r"] * 1e3
    iz = int(np.argmin(np.abs(d["z"])))
    fig, ax = plt.subplots(figsize=(6.5, 4.2), constrained_layout=True)
    for wl in (1064, 980):
        q = d[f"Q_{wl}"][:, iz] * 1e-6
        ax.semilogy(r_mm, q, color=C[wl], label=f"{wl} nm")
    ax.set_xlim(r_mm[0], 10.5)
    vis = r_mm <= 10.5
    qs = np.concatenate([d[f"Q_{w}"][vis, iz] for w in (1064, 980)]) * 1e-6
    ax.set_ylim(qs.min() * 0.6, qs.max() * 1.6)
    ax.set_xlabel("Radius from fiber axis (mm)")
    ax.set_ylabel("Absorbed power (W/cm³ per W)")
    ax.set_title("Absorbed power at the diffuser midplane", color=INK, loc="left")
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(FIGS / "fig_midplane_profiles.png", dpi=200)
    plt.close(fig)


def mc_vs_diffusion(d):
    p = params.optical_props(1064)
    r = d["verif_r"]
    mus_p = params.reduced_scattering(p)
    D = 1.0 / (3.0 * (p["mu_a"] + mus_p))
    mueff = np.sqrt(p["mu_a"] / D)
    phi_dt = (1.0 / d["verif_L"]) * k0(mueff * r) / (2 * np.pi * D)

    window = (r > 4e-3) & (r < 12e-3)
    err = np.abs(d["verif_fluence"][window] - phi_dt[window]) / phi_dt[window]
    print(f"MC vs diffusion, 4-12 mm: median rel. error {np.median(err):.3f}, "
          f"max {err.max():.3f}")

    r_mm = r * 1e3
    fig, ax = plt.subplots(figsize=(6.5, 4.2), constrained_layout=True)
    ax.axvspan(4, 12, color=GRID, alpha=0.6, lw=0)
    ax.text(8, 1.3e-4, "comparison window", ha="center", va="bottom",
            color=INK_2, fontsize=10)
    ax.semilogy(r_mm, phi_dt * 1e-4, color=INK_2, lw=2,
                label="Diffusion theory (analytic)")
    step = 4
    ax.semilogy(r_mm[::step], d["verif_fluence"][::step] * 1e-4, "o",
                ms=5, mfc=C[1064], mec=SURFACE, mew=1.2,
                label="Monte Carlo")
    ax.set_xlim(0, 20)
    ax.set_ylim(1e-4, 10)
    ax.set_xlabel("Radius from line source (mm)")
    ax.set_ylabel("Fluence rate (W/cm² per W)")
    ax.set_title(f"Verification, 1064 nm: median error {np.median(err)*100:.1f}% "
                 "in window", color=INK, loc="left")
    ax.legend(frameon=False)
    fig.savefig(FIGS / "fig_mc_vs_diffusion.png", dpi=200)
    plt.close(fig)


def main():
    FIGS.mkdir(parents=True, exist_ok=True)
    d = dict(np.load(DATA))
    absorbed_power_maps(d)
    midplane_profiles(d)
    mc_vs_diffusion(d)
    print(f"figures in {FIGS}")


if __name__ == "__main__":
    main()
