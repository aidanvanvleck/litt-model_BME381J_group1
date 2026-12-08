"""
Damage-dependent optical properties (the feedback rule).

    F    = 1 - exp(-Omega_opt)                         coagulated fraction
    mu_a = (1 - F) mu_a,native + F mu_a,coag
    mu_s = (1 - F) mu_s,native + F mu_s,coag
    g    = [(1 - F) mu_s,n g_n + F mu_s,c g_c] / mu_s  (scattering-weighted)

g is weighted by scattering, not averaged directly: in a voxel that is part
native and part coagulated, the mean scattering cosine is the average over all
scattering events, and the coagulated part contributes more of those events
when it scatters more.
"""
import numpy as np


def mix(F, native, coag):
    """Optical property arrays for a coagulated fraction F (array in [0, 1]).

    native, coag : dicts with 'mu_a', 'mu_s' (m^-1) and 'g'.
    Returns (mu_a, mu_s, g) arrays with the shape of F.
    """
    F = np.clip(np.asarray(F, dtype=float), 0.0, 1.0)
    mu_a = (1.0 - F) * native["mu_a"] + F * coag["mu_a"]
    w_n = (1.0 - F) * native["mu_s"]
    w_c = F * coag["mu_s"]
    mu_s = w_n + w_c
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.where(mu_s > 0, (w_n * native["g"] + w_c * coag["g"]) / mu_s,
                     native["g"])
    return mu_a, mu_s, g


def exaggerated_coag(native, mu_s_factor=3.0, mu_a_factor=1.0, g=None):
    """Artificial coagulated properties for the positive control.

    By default triples scattering and leaves absorption and anisotropy alone,
    which should produce an unmistakable change in light distribution.
    """
    return {
        "mu_a": native["mu_a"] * mu_a_factor,
        "mu_s": native["mu_s"] * mu_s_factor,
        "g": native["g"] if g is None else g,
    }
