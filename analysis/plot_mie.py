"""
Figure for the Mie analysis (results/mie/mie_fits.npz).

  fig_mie.png   left: mu_s(lambda), right: g(lambda). Digitized Yaroslavsky
                data (native, coagulated) with the two-population Mie fits
                (scatterer index 1.46) and the four coagulation hypotheses.

Run from the project root:   python -m analysis.plot_mie
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analysis import style as S

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "results" / "figures"
TAG = "n1.46"
HYP_STYLE = {"free": ("-", "Coagulated fit: free refit"),
             "amount": ("--", "Coagulated: amount only"),
             "index": (":", "Coagulated: index only"),
             "size": ("-.", "Coagulated: size only")}


def main():
    f = ROOT / "results" / "mie" / "mie_fits.npz"
    if not f.exists():
        print("no results/mie/mie_fits.npz; run experiments.run_mie_fit")
        return
    d = dict(np.load(f))
    lam = d["lam"]
    S.apply()
    FIGS.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
    for ax, key, lab in ((axes[0], "mu_s", "Scattering coefficient μs (cm⁻¹)"),
                         (axes[1], "g", "Anisotropy g")):
        obs = {"mu_s": (d["mu_n"], d["mu_c"]), "g": (d["g_n"], d["g_c"])}[key]
        ax.plot(lam, obs[0], "o", ms=5, color=S.NEUTRAL, mec=S.SURFACE, label="Native (data)")
        ax.plot(lam, obs[1], "o", ms=5, color=S.BLUE, mec=S.SURFACE, label="Coagulated (data)")
        ax.plot(lam, d[f"{TAG}__native__{key}"], "-", color=S.NEUTRAL, lw=1.8,
                label="Native fit")
        for h, (ls, hl) in HYP_STYLE.items():
            ax.plot(lam, d[f"{TAG}__{h}__{key}"], ls=ls, color=S.BLUE, lw=1.8,
                    alpha=1.0 if h in ("free", "amount") else 0.55, label=hl)
        ax.set_xlabel("Wavelength (nm)")
        ax.set_ylabel(lab)
    axes[0].set_yscale("log")
    axes[1].set_ylim(0.84, 0.92)
    axes[1].legend(loc="lower right", fontsize=8.5)
    fig.suptitle("Mie fit: coagulation adds scattering structure (~3.5×) with "
                 "little size change; size or index change alone cannot fit",
                 color=S.INK, fontsize=12, x=0.01, ha="left")
    fig.savefig(FIGS / "fig_mie.png", dpi=200)
    plt.close(fig)
    print(f"figure -> {FIGS / 'fig_mie.png'}")


if __name__ == "__main__":
    main()
