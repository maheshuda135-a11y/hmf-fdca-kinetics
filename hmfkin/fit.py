"""Global (all temperatures at once) non-linear least-squares estimation of k_ref and Ea."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student_t

from .model import SPECIES, batch_profile


@dataclass
class FitResult:
    k_ref: np.ndarray
    Ea: np.ndarray
    k_ref_ci: np.ndarray   # 95 % half-width
    Ea_ci: np.ndarray      # 95 % half-width
    cov_theta: np.ndarray  # covariance of theta = [ln k_ref..., Ea/1e4 ...]
    theta: np.ndarray
    residuals: np.ndarray
    r2: np.ndarray         # per measured species
    dof: int


def _group(rows):
    """Group long-format rows into {T_C: (times, {species: values})}."""
    out = {}
    for r in rows:
        out.setdefault(r["T_C"], {}).setdefault(r["species"], []).append((r["t_min"], r["C_molL"]))
    grouped = {}
    for T, d in out.items():
        times = np.array(sorted({t for v in d.values() for t, _ in v}))
        vals = {s: np.array([c for _, c in sorted(v)]) for s, v in d.items()}
        grouped[T] = (times, vals)
    return grouped


def unpack(theta):
    n = len(theta) // 2
    return np.exp(theta[:n]), theta[n:] * 1e4


def residual_fn(theta, grouped, C0, sigma_rel=0.03, sigma_abs=5e-4):
    k_ref, Ea = unpack(theta)
    res = []
    for Tc, (times, vals) in grouped.items():
        C = batch_profile(times, Tc + 273.15, k_ref, Ea, C0)
        for s, y in vals.items():
            yhat = C[:, SPECIES.index(s)]
            w = np.sqrt((sigma_rel * yhat) ** 2 + sigma_abs ** 2)  # weighted by expected HPLC error
            res.append((yhat - y) / w)
    return np.concatenate(res)


def fit(rows, C0, k_guess, Ea_guess):
    grouped = _group(rows)
    theta0 = np.concatenate([np.log(k_guess), np.asarray(Ea_guess) / 1e4])
    sol = least_squares(residual_fn, theta0, args=(grouped, C0), method="trf", x_scale="jac",
                        bounds=(np.r_[np.full(6, -12.0), np.full(6, 0.5)],
                                np.r_[np.full(6, 3.0), np.full(6, 20.0)]))
    J = sol.jac
    dof = len(sol.fun) - len(theta0)
    s2 = (sol.fun @ sol.fun) / dof
    cov = s2 * np.linalg.pinv(J.T @ J)
    se = np.sqrt(np.diag(cov))
    tq = student_t.ppf(0.975, dof)
    k_ref, Ea = unpack(sol.x)
    n = len(k_ref)
    # delta method: d k_ref = k_ref * d ln k_ref
    k_ci = tq * k_ref * se[:n]
    Ea_ci = tq * se[n:] * 1e4

    # R² per species (unweighted, on concentrations)
    r2 = {}
    for s in ["HMF", "HMFCA", "DFF", "FFCA", "FDCA"]:
        y_all, yh_all = [], []
        for Tc, (times, vals) in grouped.items():
            if s in vals:
                C = batch_profile(times, Tc + 273.15, k_ref, Ea, C0)
                y_all.append(vals[s]); yh_all.append(C[:, SPECIES.index(s)])
        y, yh = np.concatenate(y_all), np.concatenate(yh_all)
        r2[s] = 1 - np.sum((y - yh) ** 2) / np.sum((y - y.mean()) ** 2)
    return FitResult(k_ref, Ea, k_ci, Ea_ci, cov, sol.x, sol.fun, r2, dof)
