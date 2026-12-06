"""Run the full study: data -> parameter estimation -> reactor design -> figures and tables.

    python run_all.py            # uses data/batch_runs.csv, generating it first if missing
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from hmfkin import data, fit, reactors, style
from hmfkin.model import SPECIES, REACTIONS, K_REF_TRUE, EA_TRUE, batch_profile, rate_constants, T_REF

ROOT = Path(__file__).parent
RES = ROOT / "results"
RES.mkdir(exist_ok=True)
style.apply()
C0 = np.array([data.C_HMF0, 0, 0, 0, 0, 0])

# Design basis for the continuous reactor (lab/pilot scale)
Q_M3_H = 1.0          # feed flow, m3/h of 0.10 M HMF in water
TARGET_YIELD = 0.90   # FDCA yield
T_DESIGN_C = 85.0


def main():
    # ---------------------------------------------------------------- 1. data
    csv_path = ROOT / "data" / "batch_runs.csv"
    if not csv_path.exists():
        data.save(data.generate(), csv_path)
    rows = data.load(csv_path)

    # ---------------------------------------------------------------- 2. fit
    k_guess = np.full(6, 0.05)           # deliberately uninformed start
    Ea_guess = np.full(6, 60e3)
    res = fit.fit(rows, C0, k_guess, Ea_guess)

    table = []
    for j, rxn in enumerate(REACTIONS):
        table.append({"reaction": rxn,
                      "k_ref_fit_1_per_min": res.k_ref[j], "k_ref_ci95": res.k_ref_ci[j],
                      "k_ref_true": K_REF_TRUE[j],
                      "Ea_fit_kJ_mol": res.Ea[j] / 1e3, "Ea_ci95_kJ_mol": res.Ea_ci[j] / 1e3,
                      "Ea_true_kJ_mol": EA_TRUE[j] / 1e3})
    with open(RES / "parameters.csv", "w") as f:
        f.write(",".join(table[0]) + "\n")
        for r in table:
            f.write(",".join(str(v) if isinstance(v, str) else f"{v:.5g}" for v in r.values()) + "\n")

    # Figure 1: fitted profiles
    grouped = fit._group(rows)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    tfine = np.linspace(0, 300, 301)
    for ax, (Tc, (times, vals)) in zip(axes, sorted(grouped.items())):
        C = batch_profile(tfine, Tc + 273.15, res.k_ref, res.Ea, C0)
        for s in data.MEASURED:
            c = style.SPECIES_COLOR[s]
            ax.plot(tfine, C[:, SPECIES.index(s)] * 1e3, color=c, label=s)
            ax.plot(times, vals[s] * 1e3, "o", color=c, mec="white", mew=0.8, ms=5)
        ax.set_title(f"{Tc:.0f} °C", color=style.INK)
        ax.set_xlabel("time / min")
    axes[0].set_ylabel("concentration / mM")
    axes[-1].legend(loc="center right")
    fig.suptitle("Batch runs: synthetic data (points) vs. fitted model (lines)", x=0.01, y=1.04, ha="left",
                 color=style.INK)
    fig.savefig(RES / "fig1_fit_profiles.png"); plt.close(fig)

    # Figure 2: parity
    fig, ax = plt.subplots(figsize=(3.6, 3.6))
    for Tc, (times, vals) in grouped.items():
        C = batch_profile(times, Tc + 273.15, res.k_ref, res.Ea, C0)
        for s in data.MEASURED:
            ax.plot(vals[s] * 1e3, C[:, SPECIES.index(s)] * 1e3, "o", color=style.SPECIES_COLOR[s],
                    mec="white", mew=0.6, ms=5, label=s if Tc == 60.0 else None)
    ax.plot([0, 100], [0, 100], color=style.INK2, lw=1)
    ax.set_xlabel("measured / mM"); ax.set_ylabel("model / mM")
    ax.set_title("Parity plot (all temperatures)", loc="left", color=style.INK)
    ax.legend(loc="upper left")
    fig.savefig(RES / "fig2_parity.png"); plt.close(fig)

    # Figure 3: Arrhenius
    fig, ax = plt.subplots(figsize=(5, 3.4))
    invT = np.linspace(1 / 383.15, 1 / 323.15, 50)
    for j, rxn in enumerate(REACTIONS):
        k = rate_constants(1 / invT, res.k_ref[j], res.Ea[j])
        ax.plot(1e3 * invT, np.log(k), color=style.SERIES[j], label=f"{rxn} ({res.Ea[j]/1e3:.0f} kJ/mol)")
    ax.set_xlabel("1000 / T  [1/K]"); ax.set_ylabel("ln k  [k in 1/min]")
    ax.set_title("Fitted Arrhenius lines", loc="left", color=style.INK)
    ax.legend(fontsize=7, loc="lower left")
    fig.savefig(RES / "fig3_arrhenius.png"); plt.close(fig)

    # ---------------------------------------------------------------- 3. reactor design
    T = T_DESIGN_C + 273.15
    kf, Ef = res.k_ref, res.Ea
    taus = np.linspace(1, 600, 240)
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    configs = [("PFR", None), ("CSTR", 1), ("3 CSTRs in series", 3), ("6 CSTRs in series", 6)]
    for i, (name, n) in enumerate(configs):
        y = [reactors.pfr_yield(t, T, kf, Ef, C0) if n is None else reactors.cascade_yield(t, n, T, kf, Ef, C0)
             for t in taus]
        ax.plot(taus, np.array(y) * 100, color=style.SERIES[i], label=name)
    ax.axhline(TARGET_YIELD * 100, color=style.INK2, lw=1, ls="--")
    ax.set_xlabel("residence time τ / min"); ax.set_ylabel("FDCA yield / %")
    ax.set_title(f"FDCA yield vs. residence time at {T_DESIGN_C:.0f} °C", loc="left", color=style.INK)
    ax.legend(loc="lower right")
    fig.savefig(RES / "fig4_yield_vs_tau.png"); plt.close(fig)

    q_l_min = Q_M3_H * 1000 / 60
    design = {}
    tau_pfr = reactors.tau_for_yield(TARGET_YIELD, "PFR", T, kf, Ef, C0)
    design["PFR"] = {"tau_min": tau_pfr, "V_m3": tau_pfr * q_l_min / 1000}
    ns = [1, 2, 3, 4, 6, 8, 10, 15, 20]
    vols = []
    for n in ns:
        tau_n = reactors.tau_for_yield(TARGET_YIELD, "CSTR", T, kf, Ef, C0, n=n)
        design[f"{n}xCSTR"] = {"tau_min": tau_n, "V_m3": tau_n * q_l_min / 1000}
        vols.append(tau_n * q_l_min / 1000)

    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.plot(ns, vols, "o-", color=style.SERIES[0], mec="white", label="CSTR cascade")
    ax.axhline(design["PFR"]["V_m3"], color=style.SERIES[1], lw=2, label="PFR (limit n → ∞)")
    ax.set_xlabel("number of tanks n"); ax.set_ylabel("total reactor volume / m³")
    ax.set_ylim(bottom=0)
    ax.set_title(f"Volume for {TARGET_YIELD:.0%} FDCA yield, {Q_M3_H:g} m³/h, {T_DESIGN_C:.0f} °C",
                 loc="left", color=style.INK)
    ax.legend()
    fig.savefig(RES / "fig5_volume_vs_tanks.png"); plt.close(fig)

    # Temperature optimisation
    Ts = np.linspace(50, 150, 101) + 273.15
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for i, tau in enumerate([60, 120, 240]):
        y = [reactors.pfr_yield(tau, Tk, kf, Ef, C0) for Tk in Ts]
        ax.plot(Ts - 273.15, np.array(y) * 100, color=style.SERIES[i], label=f"PFR, τ = {tau} min")
    ylim = [reactors.max_pfr_yield(Tk, kf, Ef, C0) for Tk in Ts]
    ax.plot(Ts - 273.15, np.array(ylim) * 100, color=style.INK2, lw=1.2, ls="--",
            label="selectivity limit (τ → ∞)")
    ax.set_xlabel("temperature / °C"); ax.set_ylabel("FDCA yield / %")
    ax.set_title("Temperature trade-off: rate vs. humin formation", loc="left", color=style.INK)
    ax.legend(loc="lower center", fontsize=7)
    fig.savefig(RES / "fig6_temperature.png"); plt.close(fig)

    opt = {}
    for tau in [60, 120, 240]:
        Topt, yopt = reactors.optimal_temperature(tau, "PFR", kf, Ef, C0)
        opt[f"tau_{tau}_min"] = {"T_opt_C": Topt - 273.15, "FDCA_yield": yopt}

    # Required volume vs temperature for each reactor type (target yield fixed)
    Tgrid = np.arange(60, 111, 2.5) + 273.15
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    vol_T = {}
    for i, (name, n) in enumerate([("PFR", None), ("CSTR", 1), ("3 CSTRs in series", 3)]):
        v = []
        for Tk in Tgrid:
            tau = reactors.tau_for_yield(TARGET_YIELD, "PFR" if n is None else "CSTR", Tk, kf, Ef, C0, n=n or 1)
            v.append(tau * q_l_min / 1000)
        v = np.array(v)
        ok = np.isfinite(v)
        j = int(np.nanargmin(v))
        vol_T[name] = {"T_min_volume_C": float(Tgrid[j] - 273.15), "V_min_m3": float(v[j]),
                       "unreachable_above_C": float(Tgrid[~ok][0] - 273.15) if (~ok).any() else None}
        ax.plot(Tgrid[ok] - 273.15, v[ok], color=style.SERIES[i], label=name)
        ax.plot(Tgrid[j] - 273.15, v[j], "o", color=style.SERIES[i], mec="white", ms=8)
    ax.set_yscale("log")
    ax.set_xlabel("temperature / °C"); ax.set_ylabel("reactor volume / m³ (log)")
    ax.set_title(f"Volume for {TARGET_YIELD:.0%} FDCA yield vs. temperature (dot = optimum)", loc="left",
                 color=style.INK, fontsize=8.5)
    ax.legend(loc="upper center")
    fig.savefig(RES / "fig8_volume_vs_temperature.png"); plt.close(fig)

    # ---------------------------------------------------------------- 4. uncertainty
    f = lambda k, E: reactors.tau_for_yield(TARGET_YIELD, "PFR", T, k, E, C0) * q_l_min / 1000
    mc = reactors.monte_carlo(res.theta, res.cov_theta, f, n_samples=300)
    n_mc = len(mc)
    mc = mc[np.isfinite(mc)]
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.hist(mc, bins=30, color=style.SERIES[0], edgecolor="white", linewidth=1)
    ax.axvline(design["PFR"]["V_m3"], color=style.INK, lw=1.2)
    ax.set_xlabel("required PFR volume / m³"); ax.set_ylabel("count")
    ax.set_title("Parameter uncertainty → design uncertainty (300 Monte-Carlo samples)", loc="left",
                 color=style.INK, fontsize=8.5)
    fig.savefig(RES / "fig7_mc_volume.png"); plt.close(fig)

    # Carbon balance check of the fitted model at the end of each run
    closure = {}
    for Tc, (times, vals) in grouped.items():
        meas = sum(vals[s][-1] for s in data.MEASURED)
        closure[f"{Tc:.0f}C"] = {"measured_carbon_balance_at_300min": meas / data.C_HMF0,
                                "model_humin_yield": batch_profile(np.array([0, 300.]), Tc + 273.15, kf, Ef,
                                                                   C0)[-1, SPECIES.index("HUM")] / data.C_HMF0}

    summary = {
        "data": "SYNTHETIC (model + 3 % rel. + 0.5 mM abs. noise, seed 42)",
        "fit": {"dof": res.dof, "R2": res.r2,
                "chi2_per_dof": float(res.residuals @ res.residuals / res.dof)},
        "parameters": table,
        "design_basis": {"Q_m3_h": Q_M3_H, "C_HMF0_molL": data.C_HMF0, "T_C": T_DESIGN_C,
                         "target_FDCA_yield": TARGET_YIELD},
        "reactor_design": design,
        "temperature_optimum_PFR": opt,
        "monte_carlo_PFR_volume_m3": {"median": float(np.median(mc)), "p5": float(np.percentile(mc, 5)),
                                      "p95": float(np.percentile(mc, 95)), "n_valid": int(len(mc)), "n_total": n_mc},
        "volume_vs_temperature": vol_T,
        "carbon_balance": closure,
    }
    (RES / "summary.json").write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
