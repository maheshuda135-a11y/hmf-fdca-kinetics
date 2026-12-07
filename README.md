# HMF → FDCA: kinetic modelling and reactor design in Python

Independent project (Dec 2026) by Venkata Mahesh Uda, M.Sc. Chemical Engineering, Universität Ulm.

2,5-Furandicarboxylic acid (FDCA) is a bio-based replacement for terephthalic acid (PEF instead of PET).
It is made by catalytic oxidation of 5-hydroxymethylfurfural (HMF). This project builds the full
engineering workflow from batch kinetic data to a continuous reactor design:

1. **Reaction network** with 6 pseudo-first-order steps (HMF → HMFCA / DFF → FFCA → FDCA, plus humin formation)
   and Arrhenius temperature dependence (centred at 80 °C to decorrelate k and Ea).
2. **Global parameter estimation** of 12 parameters from batch runs at 60/80/100 °C
   (weighted non-linear least squares, `scipy.optimize.least_squares`), with 95 % confidence intervals,
   parity plot and R².
3. **Reactor design** for 1 m³/h of 0.10 M HMF and 90 % FDCA yield: PFR vs. single CSTR vs. CSTR cascades,
   volume vs. number of tanks, and the optimal temperature for each reactor type.
4. **Uncertainty propagation**: Monte-Carlo sampling of the parameter covariance to give a confidence
   band on the reactor volume.

> **About the data.** `data/batch_runs.csv` is *synthetic*: it was generated from the model with known
> parameters plus realistic HPLC noise (3 % relative + 0.5 mM absolute). This makes it possible to check that
> the estimation recovers the true parameters. The workflow is built so that the CSV can be replaced by real
> GC/HPLC measurements without code changes.

## Run it

```bash
pip install -r requirements.txt
python -m pytest -q      # 6 tests: mass balance, analytic CSTR check, cascade → PFR limit, parameter recovery
python run_all.py        # writes results/*.png, parameters.csv, summary.json (~15 s)
```

## Main results (see REPORT.md)

| Reactor (85 °C, 1 m³/h, 90 % FDCA yield) | Residence time | Volume |
|---|---|---|
| PFR | 160 min | 2.7 m³ |
| 1 CSTR | 1270 min | 21.2 m³ |
| 3 CSTRs in series | 295 min | 4.9 m³ |
| 6 CSTRs in series | 215 min | 3.6 m³ |

![Batch fit](results/fig1_fit_profiles.png)

![Reactor volume vs number of tanks](results/fig5_volume_vs_tanks.png)

## Structure

```
hmfkin/model.py     reaction network, Arrhenius, batch/PFR ODEs, exact CSTR-cascade solution
hmfkin/data.py      synthetic data generator, CSV load/save
hmfkin/fit.py       weighted global least-squares fit, confidence intervals, R²
hmfkin/reactors.py  yield vs τ, τ for target yield, temperature optimisation, Monte-Carlo
run_all.py          the whole study, figures and tables
tests/              pytest checks
```
