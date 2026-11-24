# CALABARZON Population Model: Updated Methodology

**Date:** 2026-11-23 (after the technical audit and corrections; see `docs/CALABARZON_CORRECTION_LOG.md`); updated 2026-11-24 with V2-PSA and RQ5 (section 5.1).
This document describes the method exactly as the code now runs it. Every number comes from a file in `results/`, produced by `python -m scripts.run_all`. Future values are **projections under stated assumptions, not predictions**.

---

## 1. Models

| Symbol | Meaning | Unit |
|---|---|---|
| t | years since the 1970 census (May 6, 1970) | years |
| N(t) | population of CALABARZON (Batangas, Cavite, Laguna, Quezon, Lucena City, Rizal; 2007 boundaries) | persons |
| r1 = b - d | V1 net growth rate (fitted) | per year |
| r | V2 growth-rate parameter (fitted) | per year |
| K | V2 limit parameter (fitted) | persons |
| M | V2 constant net-flow parameter (fitted) | persons per year |

**V1 (basic model):** dN/dt = (b - d) N.
Only the net rate r1 = b - d is estimated, by fitting the census; b and d are not estimated separately and PSA birth and death rates are not used (births and deaths before 2015 are not available online). In the code the fitted r1 is passed as b with d = 0 (`src/calibration.py`, `calibrate_v1`). V1 is therefore a one-parameter exponential model: N(t) = N0 e^(r1 t).

**V2 (improved model):** dN/dt = r N (1 - N/K) + M.
It relaxes two V1 assumptions: unlimited resources (K) and a closed population (M). r, K and M are fitted **together** to the census (`calibrate_v2`).

**Interpretation of the V2 parameters.** The three fitted values are strongly correlated (`results/calibration_parameters.csv`):

| | r | K | M |
|---|---|---|---|
| r | 1 | -0.978 | -0.998 |
| K | -0.978 | 1 | +0.962 |
| M | -0.998 | +0.962 | 1 |

A correlation of -0.998 means the census determines the combination of r and M, not each one separately: raising r and lowering M fits almost equally well. The values also change strongly with the calibration years (section 3.3). So r, K and M are **descriptive fitted values that together reproduce the census curve**. K is not a measured carrying capacity, M is not the region's real net migration, and r is not a fertility or birth rate.

**Why the fitted M is negative.** Dividing V2 by N gives the growth per person:

    g(N) = r (1 - N/K) + M / N,        dg/dN = -r/K - M / N^2

If M >= 0, dg/dN is negative for every N: growth per person can only fall as the population grows. The census shows growth per person **rising** from 3.03% a year (1970-1975) to 3.96% (1995-2000) and then falling to 1.07% (2020-2024) (`results/rq1_growth_check.csv`). Only a negative M lets V2 produce the early rise (growth per person peaks where N = sqrt(-M K / r), about 6.7 million with the fitted values). The least-squares fit therefore chooses M < 0. Fixing M at 0 makes the best V2 fit identical to V1 (K becomes unlimited); fixing M at the observed positive values gives a much worse fit (audit report, Part F).

Observed net migration from PSA births and deaths (balancing equation, rule D1, `results/net_migration_check.csv`): +212,394 per year (2015-2020) and +71,383 per year (2020-2024). These are real-data values; the fitted M (-159,076 per year) is not.

## 2. Equilibria (`src/exact.py`)

Setting dN/dt = 0: N = (K/2) [1 ± sqrt(1 + 4M/(rK))], real only if M >= -rK/4.

- **Upper root N\*** (`equilibrium_v2`): stable, because the slope of dN/dt there, r(1 - 2N\*/K), is negative. The population settles here.
- **Lower root N_low** (`equilibrium_v2_lower`): a positive population only when M < 0. With the fitted values N\* = 22,022,705 and N_low = 2,061,265 (`results/rq3_migration_equilibrium.csv`). Three different things must be kept separate:
  1. **The unstable equilibrium.** At N_low, dN/dt = 0, and the slope of dN/dt, r(1 - 2N_low/K), is positive, so any small departure grows.
  2. **The declining trajectory below it.** dN/dt is a downward parabola in N with roots N_low and N\*, so dN/dt < 0 for every N between 0 and N_low. A population that starts below N_low declines at every step. At N = 0, dN/dt = M < 0, so **0 is not an equilibrium**: the exact solution would reach 0 in finite time and then become negative, which has no meaning for a population.
  3. **The solvers' stopping boundary at 0.** `euler_solve` and `rk4_solve` replace any value below 0 with 0 (`src/solvers.py`). This is a numerical rule added by the program, not a property of the equation.
- M < -rK/4 (-508,155 per year with the fitted r, K): no equilibrium at all; dN/dt < 0 for every N, so the population declines without stopping until the solvers' boundary stops it at 0.
- None of this affects the results: every projection starts at 16,933,234, far above N_low.

## 3. Calibration and validation

### 3.1 Numerical solution
All results use Euler's method with dt = 0.1 year (`euler_solve`, `solve_at_times`); census dates between grid points are read by straight-line interpolation. RK4 is used only in the verification tests. With the fitted values, the Euler error at the 2024 census is about 0.085% for V2 (audit Part E), far smaller than the model's validation error. The fitted values are the Euler values; with an exact solver they differ by 0.3% or less.

### 3.2 Calibration
- Data: 8 census counts, 1970 to 2010 (1970, 1975, 1980, 1990, 1995, 2000, 2007, 2010), starting from the 1970 count.
- Why 1970 (confirmed by the group): from 1970 the census was taken at regular intervals, giving eight counts for calibration and three for validation (2015 to 2024), and the period covers the region's fast industrial and residential growth. Earlier censuses (1903, 1918, 1939, 1948, 1960) are far apart. The calibration period was fixed before fitting. Later starting years give larger validation errors (3.25% to 8.03%, section 3.3), so the validation result depends on this choice.
- Method: `scipy.optimize.curve_fit` minimizes the sum of squared errors between the Euler solution and the census. V2 bounds: r > 0, K > 0; M is free. Different starting guesses reach the same optimum (audit Part F).
- Fitted values (`results/calibration_parameters.csv`): r1 = 0.03342 (SE 0.00017); r = 0.08440 (SE 0.01464); K = 24,083,970 (SE 2,899,553); M = -159,076 (SE 44,737).
- Standard errors are the usual linearized curve_fit errors with 5 degrees of freedom. With correlations near 1 they are rough, and fitted ± 2 SE is not a 95% interval.

### 3.3 Validation
- Test data: the 3 census counts after 2010 (2015, 2020, 2024), never used in fitting.
- Results (`results/rq1_error_measures.csv`): V1 RMSE 2,269,882, MAPE 11.97%, largest error 20.73%; V2 RMSE 177,623, MAPE 0.93%, largest error 1.59% (2020).
- Robustness (`scripts/rq1_robustness.py`):
  - Calibration window (`results/rq1_robustness.csv`): V2's test MAPE is 0.93% for 1970-2010, but 4.01% (1970-2007), 3.25% (1975-2010), 6.57% (1980-2010), 8.03% (1990-2010) and 22.43% (1970-2000, where K has no limit).
  - Benchmarks (`results/rq1_benchmark.csv`): a straight line through the 2000 and 2010 censuses gives 1.45%; through 2007 and 2010, 1.54%; a least-squares line 1970-2010, 10.28%.
  - Growth (`results/rq1_growth_check.csv`): from 2020 to 2024 the census grew 177,166 per year and V2 278,542 per year (1.57 times faster).
- **What the validation supports:** on 2015, 2020 and 2024, V2 calibrated on 1970-2010 reproduced the census with an average error of 0.93% (largest 1.59%), much better than V1, and slightly better than a simple straight-line trend. The result depends on the calibration window and rests on 3 points, so V2 should not be called "validated" in general.

## 4. Sensitivity analysis (RQ2, `scripts/rq2_sensitivity.py`)

1. **Local sensitivity (main answer).** Elasticity of the 2050 population, (% change in N2050) / (% change in the parameter), by central difference (±0.1%) around the fitted values (`results/rq2_elasticity.csv`): **K +0.884, r +0.190, M -0.102**. K has the largest effect per percent change. (M is negative, so a 1% larger M, more negative, lowers the projection.)
2. **One-at-a-time what-if cases.** Each parameter at fitted ± 2 SE, the others fixed (`results/rq2_sensitivity.csv`): 2050 swings K 42.65%, r 13.72%, M 11.54%. Because the parameters are correlated, these sets fit the 1970-2010 census badly (calibration MAPE 8.5% to 47.4%, vs 0.94% for the fitted set), so they are illustrative what-ifs, not confidence ranges. The M range (-248,550 to -69,602) never includes observed positive migration.
3. **Approximate joint parameter uncertainty.** r, K, M drawn together from the curve_fit covariance (5,000 draws, seed 2026, correlations kept) and projected to 2050 (`results/rq2_joint_uncertainty.csv`): 2.5% to 97.5% of draws **16,161,073 to 23,831,297**, median 20,919,239. This is approximate (linear approximation near the best fit, 8 data points) and covers parameter uncertainty only, not errors in the model's form (for example a constant M). It is not a prediction interval.

This is local and one-at-a-time sensitivity plus a linearized joint range; no global sensitivity analysis was done.

## 5. Scenario methodology

All projections use V2 and start from the 2024 census count (16,933,234 on July 1, 2024), not from the model's 2024 value. A calendar year Y means January 1 of Y.

**RQ3 (what-if runs, `scripts/rq3_migration.py`):** r and K fixed at the fitted values; M = fitted (-159,076), 0, and the observed 71,383 and 212,394. N\* = 22.02, 24.08, 24.90 and 26.38 million. Because r and K were fitted together with the negative M, and the census cannot be fitted with a positive constant M, the M = 0 and observed-M runs are hypothetical. What they show reliably is a property of the equation: a larger M gives a higher equilibrium.

**RQ4 (`scripts/rq4_forecast.py`, `results/rq4_scenarios.csv`):**

| Scenario | Change | 2030 | 2040 | 2050 |
|---|---|---|---|---|
| Baseline | fitted r, K, M | 18,254,447 | 19,957,273 | 20,942,304 |
| Lower r (illustrative) | r 10% lower; no cited source; r is not a fertility or death rate | 18,055,328 | 19,566,897 | 20,512,203 |
| Higher M (what-if) | fitted M + 141,011 (the drop in observed migration from 2015-2020 to 2020-2024, added back); model M stays -18,065; not a migration forecast | 18,948,012 | 21,440,230 | 22,746,233 |

**Growth at the jump-off.** At the 2024 census the model grows 265,241 persons a year, while the census grew 177,166 a year in 2020-2024 (ratio 1.50, `results/rq1_growth_check.csv`). All scenarios therefore start with faster growth than recently observed; if the 2020-2024 slowdown continues, the early projection years would be too high. Whether it continues (for example, whether it was partly a COVID-19 effect) has not been tested.

### 5.1 V2-census vs V2-PSA (RQ5, `scripts/rq5_census_vs_psa.py`, added 2026-11-24)

The same V2 equation is given a second, independent set of parameters built from PSA records instead of the census curve (`parameters_from_vital_stats` in `src/calibration.py`):

- In V2, natural increase per person is g = r(1 - N/K) = r - (r/K) N, a straight line in N with intercept r and slope -r/K.
- For each census period with births and deaths, g = (births - deaths) / (years x average population): **1.061%** per year at average N 15,304,908 (2015-2020) and **0.639%** at 16,564,138 (2020-2024) (`results/rq5_natural_increase.csv`).
- The straight line through these points gives **r = 0.06197** per year and **K = 18,467,152** (`results/rq5_parameters.csv`).
- M is the observed net migration: **71,383** per year (latest period, main case) and **212,394** (2015-2020, second case).

Results (`results/rq5_projections.csv`, `results/rq5_census_vs_psa.png`), projections from the 2024 census:

| Case | r | K | M | N* | 2030 | 2040 | 2050 | vs V2-census |
|---|---|---|---|---|---|---|---|---|
| V2-census | 0.08440 | 24,083,970 | -159,076 | 22,022,705 | 18,254,447 | 19,957,273 | 20,942,304 | 0% |
| V2-PSA (main) | 0.06197 | 18,467,152 | 71,383 | 19,554,925 | 17,690,848 | 18,580,375 | 19,056,763 | -9.00% |
| V2-PSA (higher M) | 0.06197 | 18,467,152 | 212,394 | 21,421,668 | 18,358,906 | 19,971,800 | 20,761,831 | -0.86% |

Interpretation: V2-census assumes natural increase of about 3% per person per year at today's population, while PSA births and deaths show 0.6% to 1.1%; V2-census compensates with its negative M. The two independent set-ups agree only if migration returns to its 2015-2020 level; with the latest observed migration, the record-based set-up projects a 2050 population about 9% lower. This cross-check is the project's distinctive contribution: the model is built two independent ways and compared, instead of being fitted to the census only.

Limits of V2-PSA: r and K come from only two periods (the line passes exactly through both points); the 2020-2024 period includes the COVID-19 death spike (138,298 registered deaths in 2021); registered counts are not adjusted for missed registrations; and V2-PSA cannot be validated on separate census years, because it already uses the 2015-2024 data.

## 6. Verification (code correctness)

39 automated checks, all PASS (`python -m tests.verify` 17, `tests.check_data_loader` 7, `tests.check_migration` 5, `tests.check_calibration` 10, including three V2-PSA checks: recovery of a known r and K by hand, recovery from the TEST VALUES files, and the full V2-PSA projection of the TEST region within 0.5% of the truth). Each test file exits with code 1 if any check fails. The checks use TEST VALUES and show that the code solves the equations correctly (Euler first-order, RK4 fourth-order, exact solutions, equilibria including the unstable lower one, the balancing equation, calibration recovering known values). They do not show that the model matches CALABARZON; that is the role of validation (section 3.3). The lower-equilibrium test checks the three points of section 2 separately: dN/dt = 0 at N_low, every step below N_low goes down, dN/dt at N = 0 equals M (so 0 is not an equilibrium), and the run ends at 0 only through the solver's boundary.

## 7. Statistical and methodological limitations

1. r, K and M are jointly fitted and not separately identifiable; they change with the calibration window.
2. Constant r, K and M from 1970 to 2050; real migration changed fast (212,394 to 71,383 per year).
3. Only 8 calibration and 3 validation census points.
4. Standard errors are linearized and rough; ± 2 SE is not a 95% interval; the joint range is approximate.
5. Births and deaths are registered counts by usual residence, not adjusted for under-registration; the partial-year rule D1 changes the 2015-2020 observed M by about 6% compared with a whole-year rule (audit diagnostic: 200,022).
6. Method decisions (fitting M from the census, Option A) were made after the 2015-2024 vital statistics were collected; the calibration window (1970-2010) was set before data entry.
7. Calibration MAPE includes 1970, whose error is 0 by construction (0.94%; 1.08% without it).
8. V2-PSA rests on two periods of births and deaths, one of them affected by COVID-19, and has no separate validation years (section 5.1).

## 8. Future work (not implemented)

- Let migration change over time, using the observed 2015-2024 values. (A diagnostic run with a straight-line M(t) fitted to the 1970-2010 census fitted the calibration years better, 0.29%, but the validation years much worse, 11.76%, so it was not adopted.)
- Repeat V2-PSA when more years of births and deaths become available, so r and K rest on more than two periods and can be checked on later censuses.
- Age structure, or province-level models.
- Global sensitivity analysis or profile-likelihood intervals instead of the linearized covariance.
