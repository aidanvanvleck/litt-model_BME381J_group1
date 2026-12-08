"""
Mie analysis of native vs coagulated grey matter (course method: Mie theory).

Fits a two-population sphere model to the digitized Yaroslavsky Fig. 3 spectra
(500-1100 nm), then tests which single change reproduces coagulation: size,
index, amount, or a free refit. Repeats the whole fit for three assumed
scatterer indices to show which conclusions depend on that assumption.
Also prints the Fresnel numbers for the catheter (source_optics).

Usage (from the project root):
    python -m experiments.run_mie_fit
Then:  python -m analysis.plot_mie
"""
from pathlib import Path

import numpy as np

from litt_model import mie, source_optics

LAM = np.arange(500.0, 1101.0, 20.0)
N_SPHERES = [1.42, 1.46, 1.50]
HYPOTHESES = ["size", "index", "amount", "free"]
OUT = Path(__file__).resolve().parents[1] / "results" / "mie"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mu_n, g_n = mie.load_yaroslavsky("native", LAM)
    mu_c, g_c = mie.load_yaroslavsky("coagulated", LAM)
    i = int(np.argmin(np.abs(LAM - 1060)))
    data = {"lam": LAM, "mu_n": mu_n, "g_n": g_n, "mu_c": mu_c, "g_c": g_c}
    print(f"data at {LAM[i]:.0f} nm: native mu_s {mu_n[i]:.0f} /cm g {g_n[i]:.3f} | "
          f"coagulated mu_s {mu_c[i]:.0f} /cm g {g_c[i]:.3f}")
    for n_s in N_SPHERES:
        nat = mie.fit_native(LAM, mu_n, g_n, n_s=n_s)
        e = mie.rms_errors(nat, mu_n, g_n)
        print(f"\nn_s = {n_s}: NATIVE f_s {nat['f_s']:.4f} d_s {nat['d_s']:.3f} um, "
              f"f_L {nat['f_L']:.4f} d_L {nat['d_L']:.2f} um | rms mu_s {e[0]:.1f}% "
              f"g {e[1]:.4f}")
        tag = f"n{n_s:.2f}"
        for k in ("mu_s", "g"):
            data[f"{tag}__native__{k}"] = nat[k]
        data[f"{tag}__native__params"] = np.array([nat["f_s"], nat["d_s"], nat["f_L"], nat["d_L"]])
        for h in HYPOTHESES:
            r = mie.fit_coag(LAM, mu_c, g_c, nat, h)
            e = mie.rms_errors(r, mu_c, g_c)
            if h == "size":
                extra = f"diameters x{r['factor']:.2f}"
            elif h == "index":
                extra = f"n_s {nat['n_s']:.2f} -> {r['n_s']:.3f}"
            elif h == "amount":
                extra = f"volume fractions x{r['factor']:.2f}"
            else:
                extra = (f"f_s x{r['f_s'] / nat['f_s']:.2f}, d_s x{r['d_s'] / nat['d_s']:.2f}, "
                         f"f_L x{r['f_L'] / nat['f_L']:.2f}, d_L x{r['d_L'] / nat['d_L']:.2f}")
            print(f"   COAG {h:6s}: rms mu_s {e[0]:5.1f}% g {e[1]:.4f} | at {LAM[i]:.0f} nm "
                  f"mu_s {r['mu_s'][i]:4.0f} g {r['g'][i]:.3f} | {extra}")
            for k in ("mu_s", "g"):
                data[f"{tag}__{h}__{k}"] = r[k]
            data[f"{tag}__{h}__rms"] = np.array(e)

    R_avg, R_norm = source_optics.catheter_reflectance()
    print(f"\nFresnel, coolant -> polycarbonate -> tissue: R normal {100 * R_norm:.2f}%, "
          f"isotropic average {100 * R_avg:.2f}%; net power loss with 2.4-4.6% "
          f"coolant absorption per pass: {100 * (1 - source_optics.net_power_factor(0.024)):.2f}-"
          f"{100 * (1 - source_optics.net_power_factor(0.046)):.2f}%")
    np.savez_compressed(OUT / "mie_fits.npz", **data)
    print(f"saved {OUT / 'mie_fits.npz'}")


if __name__ == "__main__":
    main()
