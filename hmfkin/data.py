"""Synthetic 'HPLC' dataset for the fitting workflow.

IMPORTANT: this data is generated from the model with known parameters plus noise.
It exists so the estimation workflow can be tested against a known answer. Replace
data/batch_runs.csv with real GC/HPLC measurements to use the workflow on real data.
"""
from __future__ import annotations

import csv
import numpy as np

from .model import SPECIES, batch_profile, K_REF_TRUE, EA_TRUE

MEASURED = ["HMF", "HMFCA", "DFF", "FFCA", "FDCA"]  # humins are not measurable by HPLC
TEMPS_C = [60.0, 80.0, 100.0]
TIMES_MIN = np.array([0, 5, 10, 20, 30, 45, 60, 90, 120, 180, 240, 300], float)
C_HMF0 = 0.10  # mol/L


def generate(seed=42, rel_noise=0.03, abs_noise=5e-4):
    rng = np.random.default_rng(seed)
    rows = []
    C0 = np.array([C_HMF0, 0, 0, 0, 0, 0])
    for Tc in TEMPS_C:
        C = batch_profile(TIMES_MIN, Tc + 273.15, K_REF_TRUE, EA_TRUE, C0)
        for i, t in enumerate(TIMES_MIN):
            for name in MEASURED:
                true = C[i, SPECIES.index(name)]
                meas = true * (1 + rel_noise * rng.standard_normal()) + abs_noise * rng.standard_normal()
                rows.append({"T_C": Tc, "t_min": t, "species": name, "C_molL": max(meas, 0.0)})
    return rows


def save(rows, path):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["T_C", "t_min", "species", "C_molL"])
        w.writeheader()
        w.writerows(rows)


def load(path):
    with open(path) as f:
        return [{"T_C": float(r["T_C"]), "t_min": float(r["t_min"]), "species": r["species"],
                 "C_molL": float(r["C_molL"])} for r in csv.DictReader(f)]
