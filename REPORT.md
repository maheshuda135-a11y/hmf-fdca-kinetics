# Kinetic modelling and reactor design for the catalytic oxidation of HMF to FDCA

*Independent project, Venkata Mahesh Uda, December 2026. Code: this repository; figures in `results/`.*

## 1. Goal

Turn batch kinetic data for HMF oxidation into a defensible continuous reactor design: which reactor type,
how large, at which temperature, and how sure we are about the answer.

## 2. Model

Reaction network on a supported noble-metal catalyst in aqueous base with O₂ in excess:

| # | Step | Role |
|---|---|---|
| r1 | HMF → HMFCA | aldehyde oxidation, fast |
| r2 | HMF → DFF | alcohol oxidation, minor route |
| r3 | HMFCA → FFCA | alcohol oxidation, rate limiting |
| r4 | DFF → FFCA | |
| r5 | FFCA → FDCA | |
| r6 | HMF → humins | base-induced degradation (lumped, not measurable) |

Assumptions: isothermal, pseudo-first order in the organic species (O₂ and base in excess, no mass-transfer
limitation), constant density. Rate constants follow k = k_ref·exp[−Ea/R·(1/T − 1/353 K)]; centring at 80 °C
reduces the strong correlation between k and Ea during fitting. Because every step is first order, a CSTR
in steady state has the exact solution C = (I − τA)⁻¹·C_in, so cascades are computed without iteration.
The batch reactor and the ideal PFR share the same equations (t ↔ τ).

## 3. Data and parameter estimation

Batch runs at 60, 80 and 100 °C, 0.10 M HMF, 12 samples over 300 min, 5 species by "HPLC".
**The data is synthetic** (model + 3 % relative + 0.5 mM absolute noise, fixed seed). This was a deliberate
choice to validate the estimation method against known true values before using real data.

All 12 parameters were fitted at once to all temperatures, starting from an uninformed guess
(k = 0.05 min⁻¹, Ea = 60 kJ/mol for every step). Residuals are weighted by the expected HPLC error;
χ²/dof = 0.67, R² > 0.99 for HMF, HMFCA, FFCA and FDCA (Fig. 1, 2).

| Step | k_ref fit (min⁻¹) | Ea fit (kJ/mol) | Ea true |
|---|---|---|---|
| HMF → HMFCA | 0.201 ± 0.005 | 46.0 ± 1.4 | 45 |
| HMF → DFF | 0.020 ± 0.002 | 53.9 ± 5.2 | 55 |
| HMFCA → FFCA | 0.0151 ± 0.0002 | 69.5 ± 1.1 | 70 |
| DFF → FFCA | 0.29 ± 0.04 | 36.8 ± 10.0 | 40 |
| FFCA → FDCA | 0.080 ± 0.002 | 49.6 ± 1.6 | 50 |
| HMF → humins | 0.012 ± 0.002 | 88 ± 11 | 95 |

(± = 95 % confidence half-width.) What this shows:

- Steps on the main path are identified within a few percent.
- **DFF steps are poorly determined** (R² for DFF only 0.76): DFF never exceeds ~1 mM, close to the noise
  level. A real experiment would need a DFF-spiked run to pin these down.
- **Humin formation is only identifiable through the carbon-balance gap** (measured balance falls from 100 %
  at 60 °C to 89 % at 100 °C). Its Ea has the largest uncertainty, and it is the parameter that matters most for
  the temperature choice. Lesson: measuring the carbon balance (e.g. TOC) is worth as much as more HPLC points.

## 4. Reactor design

Design basis: 1 m³/h of 0.10 M HMF in water (≈ 125 t/a FDCA at full conversion), target 90 % FDCA yield.

**Reactor type (85 °C, Fig. 4, 5).** The series network makes back-mixing expensive: a single CSTR needs
21.2 m³, eight times the PFR (2.7 m³), because it operates at the low outlet HMFCA concentration.
Three CSTRs in series bring this to 4.9 m³, six to 3.6 m³, approaching the PFR limit. A cascade of
3–6 stirred tanks is a practical compromise for a three-phase (gas–liquid–solid catalyst) slurry
system, where a true PFR is harder to realise.

**Temperature (Fig. 6, 8).** Higher temperature speeds up the slow HMFCA → FFCA step, but humin formation
has the highest activation energy, so the maximum reachable yield falls from 97 % at 70 °C to 90 % near
102 °C. Above that, 90 % is impossible in any reactor. The volume-optimal temperatures are 97.5 °C (PFR,
1.8 m³), 92.5 °C (3 CSTRs, 4.1 m³) and 87.5 °C (1 CSTR, 21 m³): the more back-mixed the reactor, the lower its
optimal temperature. The PFR optimum lies right next to the selectivity limit, where a small error in the humin
kinetics makes the target unreachable; 85–90 °C is the robust choice.

**Uncertainty (Fig. 7).** Sampling the parameter covariance (300 Monte-Carlo runs) gives a PFR volume of
2.54–2.84 m³ (5th–95th percentile) at 85 °C, i.e. about ±6 %. Re-running with `T_DESIGN_C = 100`, 43 % of samples could not reach
90 % at all, which confirms why operating close to the selectivity limit is risky.

## 5. Limitations and next steps

- Synthetic data: replace `data/batch_runs.csv` with real GC/HPLC runs (with permission where data belongs to a lab).
- First-order kinetics ignore O₂ partial pressure, base concentration and catalyst loading; a
  Langmuir–Hinshelwood rate law and an O₂ gas–liquid mass-transfer check (k_La) are the natural extension.
- Isothermal: add the energy balance and jacket cooling for the exothermic oxidation.
- Couple the reactor to downstream FDCA crystallisation and compare with an Aspen Plus flowsheet.
