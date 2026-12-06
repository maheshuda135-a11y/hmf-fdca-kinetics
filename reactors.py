"""Reactor comparison, temperature optimisation and uncertainty propagation."""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from .model import SPECIES, batch_profile, cstr_cascade_outlet

iFDCA = SPECIES.index("FDCA")


def pfr_yield(tau, T, k_ref, Ea, C0):
    return batch_profile(np.array([0.0, tau]), T, k_ref, Ea, C0)[-1, iFDCA] / C0[0]


def cascade_yield(tau, n, T, k_ref, Ea, C0):
    return cascade_outlet(tau, n, T, k_ref, Ea, C0)[iFDCA] / C0[0]


def cascade_outlet(tau, n, T, k_ref, Ea, C0):
    return cstr_cascade_outlet(tau, n, T, k_ref, Ea, C0)


def max_pfr_yield(T, k_ref, Ea, C0, t_max=1e5):
    """Asymptotic FDCA yield (t -> infinity) = 1 - humin selectivity."""
    return pfr_yield(t_max, T, k_ref, Ea, C0)


def tau_for_yield(target, reactor, T, k_ref, Ea, C0, n=1, tau_hi=1e5):
    """Residence time [min] needed to reach a target FDCA yield; nan if unreachable."""
    f = (lambda tau: pfr_yield(tau, T, k_ref, Ea, C0) - target) if reactor == "PFR" else \
        (lambda tau: cascade_yield(tau, n, T, k_ref, Ea, C0) - target)
    if f(tau_hi) < 0:
        return np.nan
    return brentq(f, 1e-6, tau_hi, xtol=1e-6)


def optimal_temperature(tau, reactor, k_ref, Ea, C0, n=1, T_bounds=(313.15, 433.15)):
    """Temperature that maximises FDCA yield for a fixed residence time."""
    g = (lambda T: -pfr_yield(tau, T, k_ref, Ea, C0)) if reactor == "PFR" else \
        (lambda T: -cascade_yield(tau, n, T, k_ref, Ea, C0))
    r = minimize_scalar(g, bounds=T_bounds, method="bounded", options={"xatol": 0.01})
    return r.x, -r.fun


def monte_carlo(theta, cov, func, n_samples=300, seed=1):
    """Propagate parameter uncertainty: sample theta ~ N(theta, cov) and evaluate func(k_ref, Ea)."""
    rng = np.random.default_rng(seed)
    n = len(theta) // 2
    out = []
    for th in rng.multivariate_normal(theta, cov, size=n_samples):
        out.append(func(np.exp(th[:n]), th[n:] * 1e4))
    return np.array(out)
