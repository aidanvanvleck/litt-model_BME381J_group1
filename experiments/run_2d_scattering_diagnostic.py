"""
Diagnostic: why does the static 2D model over-predict Cao's canine lesions?

Our static model, using Cao's own Table 1 optical properties, matches their
5.6 mm probe temperatures but runs 5-11 C hot at 7.0 and 8.4 mm, and
over-predicts lesion diameters by ~2.4 mm. That pattern means our heat source
reaches farther out than theirs. Cao's Fig. 2A also shows light falling off
much faster than diffusion theory predicts from their Table 1 values.

This script tests one candidate explanation: that Cao's solver effectively
used the scattering coefficient without the (1 - g) reduction. Setting g = 0
does exactly that (mu_s' = mu_s).

It prints:
  - mu_eff with and without the reduction
  - fluence vs distance from the catheter edge (compare to Cao Fig. 2A)
  - canine 1 and 4 diameters, probe temperatures and peak temperature

Run from the project root:   python -m experiments.run_2d_scattering_diagnostic
"""
import numpy as np

from litt_model import params
from litt_model.grid import Grid
from litt_model.monte_carlo import run_mc
from litt_model.simulate import simulate


def main():
    nat = params.optical_props(1064)
    iso = dict(nat, g=0.0)
    print(f"mu_eff (cm^-1): Table 1 {params.mu_eff(nat) / 100:.2f}, "
          f"g = 0 {params.mu_eff(iso) / 100:.2f}")

    grid = Grid(r_c=1.55e-3 / 2)
    iz = grid.midplane_index()
    x = grid.r_centers - grid.r_c
    print("\nFluence (1e7 W/m^2) at 0.1, 1, 2, 4 mm from the catheter edge, 10 W, 4 mm tip")
    for lab, p in (("Table 1", nat), ("g = 0", iso)):
        res = run_mc(grid, p["mu_a"], p["mu_s"], p["g"], params.water_mu_a(1064),
                     10.0, 4e-3, n_photons=300_000, seed=4)
        v = [np.interp(d, x, res.fluence[:, iz]) / 1e7 for d in (0.1e-3, 1e-3, 2e-3, 4e-3)]
        print(f"  {lab:8s}", np.round(v, 3))
    print("  Cao Fig 2A (by eye): ~1.4, ~0.35, ~0.12, ~0.03")

    print("\nLesion diameter (mm), probe temperatures (C), peak (C)")
    for cid, t_read in (("canine1", 80), ("canine4", 120)):
        case = next(c for c in params.CANINE_CASES if c["id"] == cid)
        g2 = Grid(r_c=case["catheter_diameter"] / 2)
        mri, cao, _ = params.CANINE_DIAMETERS_MM[cid]
        for lab, p in (("Table 1", nat), ("g = 0", iso)):
            r = simulate(g2, 1064, case["power_W"], case["time_s"],
                         diffuser_length=case["diffuser_length"], native=p,
                         n_photons=300_000, seed=1)
            i = int(np.argmin(np.abs(r.t - t_read)))
            print(f"  {cid} {lab:8s}: {r.lesion['diameter_mm']:5.2f} (MRI ~{mri}, Cao {cao}) "
                  f"| probes @ {t_read} s {np.round(r.probe_T[i], 1)} | peak {r.T_peak.max():.0f}")


if __name__ == "__main__":
    main()
