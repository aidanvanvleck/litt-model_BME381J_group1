"""
Arrhenius thermal damage.

    Omega(t) = integral A exp(-Ea / (R T(t))) dt,   T in KELVIN
    F = 1 - exp(-Omega)   (fraction of tissue damaged)

Two integrals are tracked by the driver:
    Omega_d   : cell death; the lesion boundary is the Omega_d = 1 contour
    Omega_opt : optical-property change; drives the feedback loop

The rate is evaluated as exp(ln A - Ea/RT) so the huge pre-exponential factor
(~1e98) never overflows.
"""
import numpy as np

from .params import R_GAS

KELVIN = 273.15


def rate(T_celsius, A, Ea):
    """Damage rate dOmega/dt (1/s) at temperature T (deg C)."""
    T_K = np.asarray(T_celsius, dtype=float) + KELVIN
    return np.exp(np.log(A) - Ea / (R_GAS * T_K))


def update(omega, T_old, T_new, dt, A, Ea):
    """Advance Omega by one time step using the mid-step temperature."""
    return omega + dt * rate(0.5 * (T_old + T_new), A, Ea)


def time_to_omega1(T_celsius, A, Ea):
    """Exposure time (s) at constant temperature that gives Omega = 1."""
    return 1.0 / rate(T_celsius, A, Ea)


def fraction_damaged(omega):
    """F = 1 - exp(-Omega)."""
    return 1.0 - np.exp(-np.asarray(omega))
