# Population Dynamics Model: CALABARZON (Region IV-A)

Final Project in Computational Science, De La Salle University – Dasmariñas.

This project models the human population of CALABARZON (Batangas, Cavite,
Laguna, Quezon, Lucena City, and Rizal) with two differential equation models,
checks that the code solves them correctly (verification), compares them with
census data (validation), and uses them for sensitivity analysis and scenario
projections.

> **Status:** code complete and run on real data (census 1970 to 2024, PSA
> births and deaths 2015 to 2024). The method for net migration is Option A
> (below), chosen October 13, 2026; adviser confirmation is recommended.

## The models

| Model | Equation | Relaxes |
|---|---|---|
| V1: birth-death | dN/dt = (b − d) N | (basic model) |
| V2: logistic + net migration | dN/dt = r N (1 − N/K) + M | unlimited resources (K), closed population (M) |

- N: population (persons), t: years since the 1970 census (May 6, 1970)
- V1: one net growth rate r1 = b − d (per year), fitted to the 1970 to 2010 census.
  b and d are not estimated separately, and PSA birth and death rates are not used.
- V2: r (per year), K (persons), and M (persons per year), fitted **together** to the 1970 to 2010 census.
  They are strongly correlated (r with M: −0.998), so they are **descriptive fitted values**:
  K is not a measured carrying capacity and M is not the region's real net migration.
- V2 equilibria: N* = (K/2) [1 + sqrt(1 + 4M/(rK))] is stable. When M < 0 there is also an
  unstable lower equilibrium (K/2) [1 − sqrt(1 + 4M/(rK))] (2,061,265 with the fitted values):
  a population below it keeps declining. 0 is not an equilibrium (dN/dt = M < 0 there); the
  solvers stop values at 0 as a numerical boundary.

All results are solved with Euler's method (dt = 0.1 year). RK4 is used only as a cross-check in the tests.

### V2 set up two independent ways: V2-census and V2-PSA

The same V2 equation is given two independent sets of parameters, and their
projections are compared (RQ5). This cross-check is what makes the project
different from a model that is only fitted to the census.

| Version | Where r, K, M come from | r | K | M per year |
|---|---|---|---|---|
| **V2-census** | fitted to the 1970 to 2010 census (`calibrate_v2`) | 0.08440 | 24,083,970 | −159,076 |
| **V2-PSA** | r and K from PSA births and deaths, M from the balancing equation (`parameters_from_vital_stats`) | 0.06197 | 18,467,152 | +71,383 (2020–2024; second case +212,394) |

V2-PSA uses the fact that, in V2, natural increase per person is
g = r(1 − N/K) = r − (r/K)N, a straight line in N. PSA births minus deaths give
g = 1.061% per year (2015–2020, average N 15.3 million) and 0.639% (2020–2024,
average N 16.6 million); the line through these points gives r and K. Limits:
only two periods, the 2020–2024 period includes the COVID-19 death spike, and
V2-PSA cannot be tested on separate census years because it already uses the
2015–2024 data.

### How net migration is handled (Option A)

Registered births and deaths before 2015 are not available online, so M cannot
be taken from the balancing equation for the 1970 to 2010 calibration period.
Instead, M is fitted from the census together with r and K. The fitted M is
negative (about −159,000 per year), which is not realistic: with PSA births and
deaths, the balancing equation M = (population change) − (births − deaths) gives

| Period | Observed net migration (PSA data) |
|---|---|
| 2015–2020 | +212,394 persons per year |
| 2020–2024 | +71,383 persons per year |

So the fitted M is a fitting number, not real migration. Why it comes out
negative: in V2 the growth per person is r(1 − N/K) + M/N. If M is 0 or
positive, this can only fall as N grows. The census shows growth per person
rising from 3.03% a year (1970–1975) to 3.96% (1995–2000) before falling, and
only a negative M lets the model copy that rise. Real migration also changes
over time, while the model has one constant M. The observed values are used as
**what-if** migration levels in RQ3 and RQ4 (not calibrated forecasts), and as
a check of the fitted M. Details: `docs/CALABARZON_UPDATED_METHODOLOGY.md`.

## Research questions and main results

All projections are **projections under stated assumptions, not predictions**.

| RQ | Question | Result (real data) | Script |
|---|---|---|---|
| RQ1 | How accurately do V1 and V2 reproduce the 2015 to 2024 census? | Validation MAPE (3 census years): V1 11.97%, V2 0.93% (largest V2 error 1.59%). Robustness: other calibration windows give 3.25% to 22.43%; a straight line through the 2000 and 2010 censuses gives 1.45% | `scripts/rq1_validation.py`, `scripts/rq1_robustness.py` |
| RQ2 | Which parameter (r, K, M) most affects the projected 2050 population? | K: a 1% change in K changes 2050 by 0.88% (r 0.19%, M −0.10%). One-at-a-time ± 2 SE cases are what-ifs, not confidence ranges. Approximate joint parameter range for 2050: 16.2 to 23.8 million | `scripts/rq2_sensitivity.py` |
| RQ3 | How does net migration affect long-term population and equilibrium? | What-if runs with r and K fixed: N* from 22.0 million (fitted M) to 24.1 million (M = 0) to 26.4 million (M = 2015–2020 level) | `scripts/rq3_migration.py` |
| RQ4 | What population does the model project for 2030, 2040, 2050? | 2050: baseline 20.9 million; Lower r (illustrative) 20.5 million; Higher M (what-if, model M still −18,065) 22.7 million | `scripts/rq4_forecast.py` |
| RQ5 | How do projections from V2-census and V2-PSA compare? | 2050: V2-census 20.94 million; V2-PSA 19.06 million with the latest observed M (−9.0%) and 20.76 million with the 2015–2020 M (−0.9%). V2-census assumes natural increase of about 3% per person per year, PSA records show 0.6% to 1.1% | `scripts/rq5_census_vs_psa.py` |

Tables (CSV) and graphs (PNG) are in `results/`.

**Growth at the jump-off:** at the 2024 census the model grows 265,241 persons a
year, while the census grew 177,166 a year in 2020–2024 (1.5 times faster), so
the early projection years start from faster growth than recently observed.

## How it works

```
data/calabarzon_census.csv ──► load_census ──► fit V1 (r) and V2 (r, K, M)
                                               on census 1970–2010 (curve_fit, Euler)
                                                        │
data/calabarzon_vital_stats.csv ──► balancing equation  │
   (births, deaths 2015–2024)       observed M per period
                                         │              │
                     ┌───────────────┬───┴───────────┬──┴────────────┐
                     ▼               ▼               ▼               ▼
                    RQ1             RQ2             RQ3             RQ4
              (validation)    (sensitivity)    (migration)     (scenarios)
                     └──────── tables (CSV) and graphs (PNG) in results/ ┘
```

## Project structure

```
calabarzon_model.py  the whole model in one file (for the paper listings and the .py submission)
src/
  models.py        rate_v1, rate_v2 (the equations)
  solvers.py       make_time_grid, euler_solve, rk4_solve, solve_at_times
  exact.py         exact_v1, exact_logistic, equilibrium_v2 (stable), equilibrium_v2_lower (unstable)
  data_loader.py   load_census, load_vital_stats (with data checks)
  migration.py     events_between, net_migration_by_period
  calibration.py   sse, rmse, mape, calibrate_v1, calibrate_v2 (values, standard errors, correlations),
                   parameters_from_vital_stats (V2-PSA: r and K from PSA births and deaths)
  baseline.py      shared setup: fit V1 and V2, observed migration, projections
  plot_style.py    shared graph colors and styling
scripts/
  rq1_validation.py, rq1_robustness.py (calibration windows, benchmarks, growth check),
  rq2_sensitivity.py, rq3_migration.py, rq4_forecast.py, rq5_census_vs_psa.py (V2-census vs V2-PSA),
  net_migration.py (check of the fitted M), run_all.py
  test_run.py, plot_verification.py (early TEST VALUES demos)
tests/
  verify.py               17 verification tests of the solvers and equilibria
  check_data_loader.py    census loader checks
  check_migration.py      vital statistics and net migration checks
  check_calibration.py    error measure and calibration checks
  check_single_file.py    calabarzon_model.py gives the same numbers as the full project
  make_test_data.py       makes the TEST VALUES files in tests/data/
data/
  calabarzon_census.csv, calabarzon_vital_stats.csv, README.md (entry rules), sources/
results/                  tables (CSV) and graphs (PNG)
```

## Setup (Windows)

Requires **Python 3.13** (tested with 3.13.7, including a clean install from
`requirements.txt`).

```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

Libraries: NumPy, Pandas, Matplotlib, and SciPy (calibration only).

## Running

Run everything from the project folder.

```
python -m tests.verify               # verification tests
python -m tests.check_data_loader    # census loader checks
python -m tests.check_migration      # net migration checks
python -m tests.check_calibration    # calibration checks
python -m tests.check_single_file    # single file = full project

python -m scripts.run_all            # all results, real data
python -m scripts.run_all --test     # all results, TEST VALUES files
```

Each test file prints a PASS/FAIL table and exits with code 1 if any test
fails (0 if all pass).

### Single-file version (for the paper and the .py submission)

```
python calabarzon_model.py               # whole model in one file
python -m tests.check_single_file        # 6 checks: same numbers as the full project
```

`calabarzon_model.py` (293 lines, every line at most 70 characters so
listings fit an ACM page) contains the data loading, V1 and V2, Euler
(RK4 as a check), V2-census calibration, V2-PSA, and the main results
(RQ1 validation, equilibria, RQ4/RQ5 projections). It prints the tables and
saves two column-width graphs (`results/acm_validation.png`,
`results/acm_census_vs_psa.png`). Its numbered blocks (Listing 1 to 6) can
be copied directly into the paper. `tests/check_single_file.py` confirms it
gives exactly the same numbers as the full project. The full project
(`src/`, `scripts/`) stays the reference for the robustness checks, RQ2
sensitivity, RQ3 long runs and the tests.
Each results script can also run alone, e.g. `python -m scripts.rq1_validation`.
With `--test`, scripts use the TEST VALUES files in `tests/data/`, and their
outputs are named `results/TEST_*` (ignored by Git). TEST VALUES outputs are not
CALABARZON results.

## Assumptions and limitations

- r, K, and M are constant over time; one population for the whole region (no age groups).
- Calibration uses census years 1970 to 2010; 2015, 2020, and 2024 are kept for validation.
- Projections start from the 2024 census count.
- r, K and M are fitted together and strongly correlated; they change with the calibration
  window (`results/rq1_robustness.csv`), so they are descriptive, not measured rates.
- The fitted M is negative while observed migration is positive (see above).
- Only 3 validation census years (2015, 2020, 2024).
- Births and deaths are registered counts, not adjusted for under-registration.
- RQ2 one-at-a-time ± 2 SE cases are what-ifs (the sets do not fit the census); the joint range
  is approximate and covers parameter uncertainty only.
- RQ3 and RQ4 positive-migration cases are what-ifs, not calibrated migration forecasts.
- The RQ4 "Lower r" size (10%) is illustrative and still needs a cited source.

## Data sources

Philippine Statistics Authority (PSA). The exact table and link for every row
are in the `source` column of `data/calabarzon_census.csv` and
`data/calabarzon_vital_stats.csv`. Census files are in `data/sources/`. Entry
rules and pitfalls (Lucena City, Aurora, Rizal boundaries) are in `data/README.md`.
