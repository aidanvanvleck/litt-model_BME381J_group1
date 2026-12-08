"""
Source optics (geometric/wave optics): Fresnel reflection at the catheter.

Light leaves the diffuser into the coolant (water, n = 1.33), then crosses the
polycarbonate wall (1.58) into tissue (1.37) [indices: approximate textbook
values near 1 um]. The Monte Carlo treats all indices as matched. This module
asks how much that assumption costs.

Geometry
--------
Photons are launched from the fiber axis (monte_carlo.py), so every ray is
meridional: it hits each coaxial interface with the SAME angle of incidence,
measured from the radial normal, and n sin(alpha) is conserved across the
interfaces exactly as for a planar stack. A ray leaving the axis at polar angle
theta (from the z axis) has cos(alpha) = sin(theta); isotropic emission weights
theta by sin(theta).

Why reflection is (almost) not a loss
-------------------------------------
Light reflected at the catheter wall stays inside the catheter, crosses the
coolant again and hits the wall elsewhere. It is lost only if the coolant
absorbs it on that extra pass. So the net loss is about
    R_avg * p_coolant
where p_coolant is the coolant absorption per pass (the Monte Carlo's
frac_coolant, ~2-4% at 1064 nm). The fiber-to-water interface is not counted:
light that does not leave the silica stays in the diffuser and is scattered
out further along it.
"""
import numpy as np

N_WATER = 1.33
N_POLYCARBONATE = 1.58
N_TISSUE = 1.37
N_SILICA = 1.45


def fresnel_normal(n1, n2):
    """Fresnel reflectance at normal incidence between indices n1 and n2."""
    return ((n1 - n2) / (n1 + n2)) ** 2


def fresnel(n1, n2, cos_i):
    """Unpolarized Fresnel reflectance, n1 -> n2, for cos(incidence angle).
    Total internal reflection returns 1. Works on arrays."""
    cos_i = np.clip(np.asarray(cos_i, dtype=float), 0.0, 1.0)
    sin_t2 = (n1 / n2) ** 2 * (1.0 - cos_i ** 2)
    R = np.ones_like(cos_i)
    ok = sin_t2 < 1.0
    ci = cos_i[ok]
    ct = np.sqrt(1.0 - sin_t2[ok])
    rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct)
    rp = (n1 * ct - n2 * ci) / (n1 * ct + n2 * ci)
    R[ok] = 0.5 * (rs ** 2 + rp ** 2)
    return R


def stack_transmission(indices, cos_i):
    """Single-pass transmission through planar (or, for meridional rays,
    coaxial) interfaces indices[0] -> indices[1] -> ..., ignoring multiple
    reflections between them. cos_i is the incidence cosine in indices[0]."""
    cos_i = np.asarray(cos_i, dtype=float)
    T = np.ones_like(cos_i)
    sin_i = np.sqrt(np.clip(1.0 - cos_i ** 2, 0.0, 1.0))
    for n1, n2 in zip(indices[:-1], indices[1:]):
        c1 = np.sqrt(np.clip(1.0 - (indices[0] * sin_i / n1) ** 2, 0.0, 1.0))
        T = T * (1.0 - fresnel(n1, n2, c1))
    return T


def isotropic_average(f, n=20001):
    """Average of f(cos_alpha) over isotropic emission from the axis, where
    cos_alpha = sin(theta) and theta has weight sin(theta)."""
    theta = np.linspace(0.0, np.pi, n)
    w = np.sin(theta)
    return float(np.trapezoid(f(np.sin(theta)) * w, theta) / np.trapezoid(w, theta))


def catheter_reflectance(indices=(N_WATER, N_POLYCARBONATE, N_TISSUE)):
    """Single-pass reflectance of the catheter wall, averaged over isotropic
    emission, and the same at normal incidence."""
    R_avg = 1.0 - isotropic_average(lambda c: stack_transmission(indices, c))
    R_norm = 1.0 - float(stack_transmission(indices, np.array([1.0]))[0])
    return R_avg, R_norm


def net_power_factor(p_coolant, indices=(N_WATER, N_POLYCARBONATE, N_TISSUE)):
    """Fraction of launched power the matched-index Monte Carlo should keep,
    once wall reflections are recycled through the coolant: 1 - R_avg * p.
    (Geometric series: each reflected photon returns to the wall after one
    more coolant pass; repeated reflections are second order.)"""
    R_avg, _ = catheter_reflectance(indices)
    return 1.0 - R_avg * p_coolant
