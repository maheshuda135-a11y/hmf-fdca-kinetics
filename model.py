"""Reaction network, Arrhenius kinetics and batch/PFR balances.

Network (aqueous, base, supported noble-metal catalyst, O2 in excess):

    r1  HMF   -> HMFCA     (aldehyde oxidation, fast)
    r2  HMF   -> DFF       (alcohol oxidation, minor route)
    r3  HMFCA -> FFCA      (alcohol oxidation, usually rate limiting)
    r4  DFF   -> FFCA
    r5  FFCA  -> FDCA
    r6  HMF   -> HUM       (base-induced degradation to humins, lumped)

All steps are treated as pseudo-first order in the organic species, which is a
common simplification when O2 and base are in excess.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

R = 8.314  # J/(mol K)
T_REF = 353.15  # K, reference temperature for the Arrhenius re-parametrisation

SPECIES = ["HMF", "HMFCA", "DFF", "FFCA", "FDCA", "HUM"]
REACTIONS = ["HMF->HMFCA", "HMF->DFF", "HMFCA->FFCA", "DFF->FFCA", "FFCA->FDCA", "HMF->HUM"]

# Stoichiometric matrix S[species, reaction]
S = np.array([
    # r1  r2  r3  r4  r5  r6
    [-1, -1,  0,  0,  0, -1],  # HMF
    [ 1,  0, -1,  0,  0,  0],  # HMFCA
    [ 0,  1,  0, -1,  0,  0],  # DFF
    [ 0,  0,  1,  1, -1,  0],  # FFCA
    [ 0,  0,  0,  0,  1,  0],  # FDCA
    [ 0,  0,  0,  0,  0,  1],  # HUM
], dtype=float)

# Reactant index of each first-order step
REACTANT = np.array([0, 0, 1, 2, 3, 0])


def rate_constants(T, k_ref, Ea):
    """Arrhenius, centred at T_REF: k(T) = k_ref * exp(-Ea/R * (1/T - 1/T_REF)). Units of k_ref: 1/min."""
    k_ref = np.asarray(k_ref, float)
    Ea = np.asarray(Ea, float)
    return k_ref * np.exp(-Ea / R * (1.0 / T - 1.0 / T_REF))


def rate_matrix(k):
    """Linear operator A with dC/dt = A @ C (valid because every step is first order)."""
    A = np.zeros((len(SPECIES), len(SPECIES)))
    for j, kj in enumerate(k):
        A[:, REACTANT[j]] += S[:, j] * kj
    return A


def batch_profile(t_eval, T, k_ref, Ea, C0):
    """Concentrations [mol/L] at times t_eval [min] for an isothermal batch reactor
    (identical to an ideal PFR with residence time t)."""
    A = rate_matrix(rate_constants(T, k_ref, Ea))
    sol = solve_ivp(lambda t, c: A @ c, (0.0, float(np.max(t_eval))), C0,
                    t_eval=t_eval, method="LSODA", rtol=1e-9, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y.T  # shape (n_times, n_species)


def cstr_cascade_outlet(tau_total, n_tanks, T, k_ref, Ea, C0):
    """Outlet of n equal isothermal CSTRs in series with total residence time tau_total [min].
    Each tank: 0 = (C_in - C)/tau + A C  ->  C = (I - tau A)^-1 C_in (exact for first-order kinetics)."""
    A = rate_matrix(rate_constants(T, k_ref, Ea))
    tau = tau_total / n_tanks
    M = np.eye(len(SPECIES)) - tau * A
    C = np.asarray(C0, float)
    for _ in range(n_tanks):
        C = np.linalg.solve(M, C)
    return C


# "True" parameters used to generate the synthetic dataset (see data.py).
# They are illustrative values chosen to reproduce the qualitative behaviour reported
# in the literature (fast aldehyde oxidation, slow HMFCA->FFCA step, degradation with a
# high activation energy). They are NOT taken from one specific paper.
K_REF_TRUE = np.array([0.20, 0.020, 0.015, 0.30, 0.080, 0.010])  # 1/min at 80 °C
EA_TRUE = np.array([45e3, 55e3, 70e3, 40e3, 50e3, 95e3])           # J/mol
