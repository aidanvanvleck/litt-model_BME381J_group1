"""
Mie theory: an effective-scatterer interpretation of native vs coagulated grey
matter. NOT used inside the simulation (which takes measured properties from
Yaroslavsky 2002); this is an independent consistency check that asks what
physical change could turn the native spectrum into the coagulated one.

Model
-----
Two populations of spheres (index n_s) in a medium (index n_m ~1.35):
  small : narrow log-normal around d_s (sigma 0.1), volume fraction f_s
  large : log-normal around d_L (sigma 0.4), volume fraction f_L
One population cannot fit the data: grey-matter g rises slightly with
wavelength (0.88 -> 0.905, 500-1100 nm), while a single Mie population gives g
falling with wavelength. Small scatterers pull g down at short wavelengths,
the usual two-component picture of tissue scattering.

For a population with number weights w(d):
    mu_s = f * 1.5 * <Q_sca d^2> / <d^3>,    g = <g Q_sca d^2> / <Q_sca d^2>
(per sphere: cross-section Q_sca pi d^2 / 4, volume pi d^3 / 6.)

Coagulation hypotheses, each fit to the coagulated spectrum from the native fit:
  size   : all scatterers grow by a common factor (aggregation)
  index  : scatterer index n_s rises (denaturation raises index contrast)
  amount : volume fractions rise by a common factor (more scattering structure)
  free   : f_s, d_s, f_L, d_L all refit
For small spheres mu_s ~ f (n_s - n_m)^2, so 'index' and 'amount' would look
alike; but the large population (~2-5 um) is past that regime: its Q_sca
saturates, so raising n_s barely raises mu_s while g collapses. The two
hypotheses are therefore distinguishable here.
Sizes and indices are EFFECTIVE parameters, not measured organelle sizes.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import miepython

FIG_DIR = Path(__file__).resolve().parents[1] / "YaroslavskyFigures"
FIG_FILES = {
    "native": "Fig3a__GreyBrainMatterNative__AbsorptionAndScattering_vs_Wavelength.csv",
    "coagulated": "Fig3b__GreyBrainMatterCoagulated__AbsorptionAndScattering_vs_Wavelength.csv",
}
N_MEDIUM = 1.35          # approximate cytoplasm / interstitial-fluid index
N_SPHERE = 1.46          # approximate effective scatterer index (lipid/protein)
SIGMA_SMALL, SIGMA_LARGE = 0.1, 0.4
D_GRID_UM = np.geomspace(0.02, 12.0, 260)
G_WEIGHT = 20.0          # residual weight on g relative to log(mu_s)


# --------------------------------------------------------------------------
def load_yaroslavsky(state, lam_nm):
    """Digitized Yar2002 Fig. 3 (grey matter) interpolated onto lam_nm.
    Returns mu_s (cm^-1) and g. The figure's axes are mm^-1."""
    rows = list(csv.reader(open(FIG_DIR / FIG_FILES[state])))[2:]
    d = np.array([[float(x) if x else np.nan for x in r] for r in rows])
    out = []
    for col in (2, 4):                          # mu_s pair, g pair
        a, b = d[:, col], d[:, col + 1]
        w, v = (a, b) if np.nanmean(a) > 300 else (b, a)
        o = np.argsort(w)
        out.append(np.interp(lam_nm, w[o], v[o]))
    return out[0] * 10.0, out[1]


def lognormal_weights(d, d_med, sigma):
    """Number distribution on the (log-spaced) grid d, normalized."""
    w = np.exp(-0.5 * (np.log(d / d_med) / sigma) ** 2)
    return w / w.sum()


def mie_table(n_s, lam_nm, d_um=D_GRID_UM, n_m=N_MEDIUM):
    """Q_sca and g for every (wavelength, diameter): arrays (n_lam, n_d)."""
    Q = np.empty((len(lam_nm), len(d_um)))
    G = np.empty_like(Q)
    for i, lam in enumerate(lam_nm):
        _, qs, _, gg = miepython.efficiencies(n_s, d_um, lam / 1000.0, n_env=n_m)
        Q[i], G[i] = qs, gg
    return Q, G


def population(Q, G, d_med, sigma, f, d_um=D_GRID_UM):
    """mu_s (cm^-1) and g of one log-normal population, per wavelength."""
    w = lognormal_weights(d_um, d_med, sigma)
    qd2 = (Q * d_um ** 2) @ w
    mu_s = f * 1.5 * qd2 / ((d_um ** 3) @ w) * 1e4          # 1/um -> 1/cm
    g = ((G * Q * d_um ** 2) @ w) / qd2
    return mu_s, g


def two_pop(Q, G, f_s, d_s, f_L, d_L):
    """Total mu_s (cm^-1) and scattering-weighted g of both populations."""
    m1, g1 = population(Q, G, d_s, SIGMA_SMALL, f_s)
    m2, g2 = population(Q, G, d_L, SIGMA_LARGE, f_L)
    mu = m1 + m2
    return mu, (g1 * m1 + g2 * m2) / mu


def residuals(mu, g, mu_obs, g_obs):
    return np.concatenate([np.log(mu / mu_obs), G_WEIGHT * (g - g_obs)])


def rms_errors(fit, mu_obs, g_obs):
    """RMS relative error in mu_s (%) and RMS absolute error in g."""
    return (100 * float(np.sqrt(np.mean(np.log(fit["mu_s"] / mu_obs) ** 2))),
            float(np.sqrt(np.mean((fit["g"] - g_obs) ** 2))))


# --------------------------------------------------------------------------
_LO = np.log([1e-6, 0.02, 1e-5, 0.3])
_HI = np.log([0.6, 0.6, 0.6, 10.0])


def fit_native(lam_nm, mu_obs, g_obs, n_s=N_SPHERE):
    """Fit f_s, d_s, f_L, d_L to a spectrum (multi-start). Returns dict."""
    Q, G = mie_table(n_s, lam_nm)
    res = lambda p: residuals(*two_pop(Q, G, *np.exp(p)), mu_obs, g_obs)
    best = None
    for fs in (1e-3, 1e-2):
        for ds in (0.08, 0.25):
            for dL in (1.0, 3.0, 6.0):
                sol = least_squares(res, np.log([fs, ds, 0.02, dL]), bounds=(_LO, _HI))
                if best is None or sol.cost < best.cost:
                    best = sol
    f_s, d_s, f_L, d_L = np.exp(best.x)
    mu, g = two_pop(Q, G, f_s, d_s, f_L, d_L)
    return dict(f_s=f_s, d_s=d_s, f_L=f_L, d_L=d_L, n_s=n_s, mu_s=mu, g=g)


def fit_coag(lam_nm, mu_obs, g_obs, nat, hypothesis):
    """Refit the coagulated spectrum from the native fit `nat`, changing only
    what `hypothesis` allows. Returns dict with the fitted parameters."""
    base = (nat["f_s"], nat["d_s"], nat["f_L"], nat["d_L"])
    Q0, G0 = mie_table(nat["n_s"], lam_nm)

    if hypothesis == "size":
        p0, lo, hi = [0.0], [np.log(0.2)], [np.log(5.0)]
        def model(p):
            s = np.exp(p[0])
            return two_pop(Q0, G0, base[0], base[1] * s, base[2], base[3] * s), nat["n_s"], s
    elif hypothesis == "index":
        p0, lo, hi = [nat["n_s"]], [N_MEDIUM + 0.01], [1.75]
        def model(p):
            Q, G = mie_table(p[0], lam_nm)
            return two_pop(Q, G, *base), p[0], 1.0
    elif hypothesis == "amount":
        p0, lo, hi = [0.0], [np.log(0.1)], [np.log(20.0)]
        def model(p):
            k = np.exp(p[0])
            return two_pop(Q0, G0, base[0] * k, base[1], base[2] * k, base[3]), nat["n_s"], k
    elif hypothesis == "free":
        p0, lo, hi = np.log(base), _LO, _HI
        def model(p):
            return two_pop(Q0, G0, *np.exp(p)), nat["n_s"], None
    else:
        raise ValueError(hypothesis)

    sol = least_squares(lambda p: residuals(*model(p)[0], mu_obs, g_obs), p0,
                        bounds=(lo, hi))
    (mu, g), n_s, factor = model(sol.x)
    out = dict(hypothesis=hypothesis, n_s=n_s, factor=factor, mu_s=mu, g=g)
    if hypothesis == "free":
        out.update(zip(("f_s", "d_s", "f_L", "d_L"), np.exp(sol.x)))
    return out
