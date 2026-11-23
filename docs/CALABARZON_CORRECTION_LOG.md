# CALABARZON Correction Log

**Date:** 2026-11-23
**Based on:** `docs/CALABARZON_DEEP_TECHNICAL_AUDIT_REPORT.md` (findings F-01 to F-21)
**Baseline before corrections:** commit `c3548e5` (branch `moose-wolf`; CALABARZON files identical to `main`). The original result files are preserved there (`git show c3548e5:results/<file>`).
**Not changed:** the equations, the census and vital statistics data, the calibration period (1970 to 2010), the validation years (2015, 2020, 2024), the time step, the fitted values (r, K, M, r1), and every original numerical result.
**Not committed or pushed.**

---

## 1. Summary of numerical changes

**There are no numerical changes to any existing result.** Every regenerated CSV was compared column by column with the committed original (`git show HEAD:results/...`): all shared numeric values are identical, no rows were added or removed, no observation was changed. The differences are only:

| File | Change | Original | Now |
|---|---|---|---|
| `results/rq1_error_measures.csv` | 2 new columns | `years, model, RMSE_persons, MAPE_pct` | adds `n_census_years`, `max_APE_pct` |
| `results/rq2_sensitivity.csv` | 3 new columns | (same numbers) | adds `calibration_MAPE_low_set_pct`, `calibration_MAPE_high_set_pct`, `interpretation` |
| `results/rq3_migration_equilibrium.csv` | 1 new column, 3 labels | `no migration`; `observed 2020-2024 (PSA)`; `observed 2015-2020 (PSA)` | adds `unstable_lower_N`; labels `what-if: M = 0`; `what-if: observed 2020-2024 M (PSA)`; `what-if: observed 2015-2020 M (PSA)` |
| `results/rq4_scenarios.csv` | 2 names, 2 descriptions | `Lower growth rate` / "r lower by 10% (lower fertility or higher mortality)"; `High migration` / "migration back to pre-COVID level: M + 141,011 per year (PSA)" | `Lower r (illustrative)` / "ILLUSTRATIVE: r lower by 10% (no cited source; r is a fitted value, not a fertility or death rate)"; `Higher M (what-if)` / "WHAT-IF: fitted M + 141,011 per year (observed PSA migration drop from the highest to the latest period, added back); model M stays -18,065; not a migration forecast" |
| `results/rq2_tornado.png`, `rq3_migration.png`, `rq4_scenarios.png`, `net_migration_check.png` | titles, legends or legend position | | same data |
| `results/rq1_observed_vs_simulated.csv`, `net_migration_check.csv`, `rq1_validation.png` | unchanged | | |

New result files (no original existed): `calibration_parameters.csv`, `rq1_robustness.csv`, `rq1_benchmark.csv`, `rq1_growth_check.csv`, `rq1_growth_check.png`, `rq2_elasticity.csv`, `rq2_joint_uncertainty.csv`.

---

## 2. Findings

### F-01 Parameter identifiability (CRITICAL) - FIXED (documentation and new outputs)

- **Original issue:** r, K, M are correlated at -0.978 to -0.998, but no output showed this, and the documents read K as a carrying capacity and M as migration. The reason for the negative M was not explained.
- **Correction:**
  - `calibrate_v2` now also returns the covariance and correlation matrix (it already computed them; the fitted values are unchanged).
  - `print_baseline` prints the correlations; RQ1 saves `results/calibration_parameters.csv` (values, standard errors, relative SE, correlations).
  - Calibration-window robustness added (`scripts/rq1_robustness.py`, see F-04).
  - Docstrings (`src/calibration.py`, `src/baseline.py`), `README.md` and `CLAUDE.md` now describe r, K, M as jointly fitted descriptive values and explain the negative M (growth per person rose 1970 to 2000, which V2 cannot produce with M >= 0).
  - Alternatives (time-varying M, fitting r from births and deaths, Option B) are listed as future work in `docs/CALABARZON_UPDATED_METHODOLOGY.md`; the model itself is not replaced.
- **Files changed:** `src/calibration.py`, `src/baseline.py`, `scripts/rq1_validation.py`, `README.md`, `CLAUDE.md`; new `scripts/rq1_robustness.py`.
- **Verification:** correlations reproduced: r-K -0.978, r-M -0.998, K-M +0.962 (same as the audit). New calibration check 7 (correlation matrix valid) PASS.
- **Remaining limitation:** the parameters are still not separately identifiable; this is a property of the model and data, now documented, not removed.

### F-02 Sensitivity analysis (CRITICAL) - FIXED

- **Original issue:** one-at-a-time ±2 SE ranges on strongly correlated parameters; tested sets do not fit the census; the script claimed "about a 95% range".
- **Correction (`scripts/rq2_sensitivity.py`):**
  1. The "about 95%" claim is removed.
  2. New main answer: local elasticities of N2050 (central difference, ±0.1%): **K 0.884, r 0.190, M -0.102** -> `results/rq2_elasticity.csv`.
  3. The ±2 SE cases are kept, labeled "illustrative what-if (others fixed); not a confidence range", with how badly each set fits the 1970 to 2010 census (calibration MAPE 8.5% to 47.4%, vs 0.94% for the baseline set).
  4. Joint parameter uncertainty: the covariance from `curve_fit` is available, so r, K, M are drawn together (NumPy, 5,000 draws, seed 2026, correlations kept). 2050 range **16,161,073 to 23,831,297** (2.5% to 97.5% of draws), median 20,919,239 -> `results/rq2_joint_uncertainty.csv`. Labeled **approximate**: linear approximation near the best fit, 8 census points, parameter uncertainty only, not a prediction interval or confidence interval of the population.
  5. Tornado title changed to "What-if cases ... not a confidence range".
- **Verification:** elasticities identical to the audit (0.884, 0.190, -0.102). Joint range 16.16 to 23.83 million vs audit 16.17 to 23.83 million (different seed and number of draws; difference 0.06%). Original swing numbers unchanged.
- **Remaining limitation:** the joint range depends on the linearized covariance, which is questionable when correlations are near 1. It is reported with this caveat, not as a confidence interval.

### F-03 Migration scenarios (CRITICAL) - FIXED (labels and documentation)

- **Original issue:** RQ3 and RQ4 combined r, K fitted with M = -159,076 with positive observed M; "High migration" was described as "back to pre-COVID level" while its M is -18,065.
- **Correction:** RQ3 cases relabeled "what-if"; docstring explains the census cannot be fitted with a positive constant M, so these are hypothetical runs. RQ4 "High migration" renamed **"Higher M (what-if)"** with an accurate description (model M stays -18,065; not a migration forecast). Graph titles and legends updated.
- **Files changed:** `scripts/rq3_migration.py`, `scripts/rq4_forecast.py`, `README.md`.
- **Verification:** all RQ3 and RQ4 numbers identical to the originals.
- **Remaining limitation:** RQ3 and RQ4 still use the Option A design; a calibrated migration scenario would need a different model (future work).

### F-04 Validation robustness (HIGH) - FIXED

- **Correction:** new `scripts/rq1_robustness.py` (added to `run_all`), all recalculated from the project data with the project's `calibrate_v2`:
  - Calibration windows (`results/rq1_robustness.csv`):

    | Window | n fit | r | K | M | test MAPE | max APE | test years |
    |---|---|---|---|---|---|---|---|
    | 1970-2010 | 8 | 0.0844 | 24.08 M | -159,076 | 0.93% | 1.59% | 2015, 2020, 2024 |
    | 1970-2007 | 7 | 0.0713 | 28.89 M | -122,431 | 4.01% | 7.85% | 2010-2024 (4) |
    | 1975-2010 | 7 | 0.1109 | 21.51 M | -255,453 | 3.25% | 4.69% | 2015-2024 (3) |
    | 1980-2010 | 6 | 0.1561 | 20.07 M | -438,592 | 6.57% | 8.64% | 2015-2024 (3) |
    | 1990-2010 | 5 | 0.1929 | 19.85 M | -607,300 | 8.03% | 10.75% | 2015-2024 (3) |
    | 1970-2000 | 6 | 0.0451 | no limit | -57,480 | 22.43% | 48.00% | 2007-2024 (5) |

  - Benchmarks on the 3 validation years (`results/rq1_benchmark.csv`): V2 0.93% (max 1.59%); straight line through the 2000 and 2010 censuses 1.45% (max 1.99%); straight line through 2007 and 2010 1.54% (max 2.99%); least-squares line 1970-2010 10.28%; V1 11.97%.
  - Number of validation years and maximum absolute percentage error added to `results/rq1_error_measures.csv` (V2 validation max APE 1.59%, V1 20.73%).
  - Growth per period (`results/rq1_growth_check.csv`, `.png`): 2020-2024 observed 177,166 per year vs V2 278,542 (ratio 1.57).
  - Printed notes: calibration MAPE includes 1970 (0 error by construction); only 3 validation years.
- **Verification:** all values match the audit's diagnostic numbers. The audit's "naive linear 1.45%" corresponds to the 2000-2010 line; the 2007-2010 line (1.54%) is also reported.
- **Remaining limitation:** only 3 validation observations; this cannot be fixed without new census data.

### F-05 Growth discrepancy (HIGH) - DOCUMENTED

- **Correction:** the jump-off comparison is computed and saved (last row of `results/rq1_growth_check.csv`): V2 growth at the 2024 census **265,241 per year** vs observed 2020-2024 average **177,166 per year** (ratio 1.50). Added to `README.md` and the methodology.
- **Implication:** the first projection years start from faster growth than recently observed; if the 2020-2024 slowdown continues, the projections would be too high early on. Whether it continues is not known.

### F-06 Lower growth scenario (HIGH) - FIXED (label)

- **Correction:** renamed **"Lower r (illustrative)"**; description says no cited source and r is not a fertility or death rate (`scripts/rq4_forecast.py`). `LOWER_R_CHANGE = 0.10` unchanged.
- **Remaining limitation:** still needs a cited source (decision D5) or must stay illustrative.

### F-07 V1 terminology (HIGH) - FIXED

- **Correction:** V1 described as using one fitted net growth rate r1 = b - d (b and d not estimated separately, PSA rates not used) in `README.md`, `data/README.md` (lines 8 and 90 to 95), `src/models.py` (`rate_v1` docstring), `src/calibration.py`, `scripts/rq1_validation.py`. The equation dN/dt = (b - d) N is unchanged everywhere.
- **Not changed:** `docs/LastName_RDA.docx` (the already-submitted Research Day activity) still says "b and d are used in the basic model". Do not reuse that sentence in the paper.

### F-08 Standard errors and AICc (MEDIUM) - DOCUMENTED

- Caveats (linearized, 5 degrees of freedom, correlations) in the methodology and in `scripts/rq2_sensitivity.py`. No method change.

### F-09 Tests did not fail the process (MEDIUM) - FIXED

- **Correction:** each test file ends with `sys.exit(1)` if any row is FAIL.
- **Verification:** a scratch script broke one function in memory for each test file (no file changed): exit codes 1, 1, 1, 1. Normal runs: exit 0.

### F-10 Test gaps (MEDIUM) - PARTLY FIXED

- **Added tests:** RK4 error divided by about 16 when dt is halved (16.11); lower equilibrium is unstable (start 1% below goes to 0, 1% above goes to N*); lower equilibrium exists only for -rK/4 <= M < 0; correlation matrix valid. `verify` 14 -> 17, `check_calibration` 6 -> 7. Total **36, all PASS**.
- **Not added:** tests of the RQ2 to RQ4 scripts themselves and of invalid inputs (scripts are checked by the column-by-column comparison instead).

### F-11 Unstable lower equilibrium (MEDIUM) - FIXED

- **Correction:** new `equilibrium_v2_lower` in `src/exact.py`; `equilibrium_v2` docstring mentions it; RQ3 table has `unstable_lower_N` (2,061,265 for the fitted M); RQ3 no longer crashes if no equilibrium exists (empty cell and a printed note).
- **Clarification (final pre-commit review):** the documentation now separates (1) the unstable lower equilibrium, (2) the declining trajectory below it (dN/dt < 0 for all 0 <= N < N_low; at N = 0, dN/dt = M < 0, so 0 is not an equilibrium), and (3) the solvers' numerical stopping boundary at 0. Updated: `src/exact.py` docstrings, comments in `src/solvers.py` (no code change), `tests/verify.py` (lower-equilibrium test now also checks that every step below N_low declines and that dN/dt(0) = M < 0; collapse-test docstring), the RQ3 printed note, `README.md`, and `docs/CALABARZON_UPDATED_METHODOLOGY.md` section 2. Earlier wording "falls to 0" / "collapses to 0" was replaced.

### F-12 Documentation contradictions (MEDIUM) - FIXED

- "1970 to 2003" -> "1970 to 2014" and "2010 onward" -> "2015 onward" (`src/calibration.py`, `src/baseline.py`, `scripts/net_migration.py`); `data/README.md` V1 text; rubric in `CLAUDE.md` -> 40/40/20; README results table reworded (RQ1 robustness, RQ2 elasticities, RQ3/RQ4 what-ifs).
- **Not changed:** the earlier task guides `docs/CALABARZON_Group_Task_Assignment_and_Writing_Guide.md` and `docs/Task_Assignment_for_Google_Docs.txt` are out of date; the current one is `docs/CALABARZON_Task_Assignment.docx`.

### F-13 Net migration rule sensitivity (MEDIUM) - DOCUMENTED ONLY

- Rule D1 values unchanged (212,394 and 71,383). The audit's alternative (whole calendar years: 200,022 and 72,391) is noted in the methodology as an audit diagnostic; no script was added.

### F-14 Calibration MAPE includes 1970 (LOW) - DOCUMENTED

- A printed note in RQ1; the value is not changed, so it stays comparable with earlier reports.

### F-15 Euler-specific fitted values (LOW) - DOCUMENTED (methodology).

### F-16 2010 Rizal disputed area (LOW) - NOT FIXED (cannot be resolved with available data; note kept in the census file).

### F-17 Reproducibility (MEDIUM) - FIXED

- `README.md` states Python 3.13 (tested 3.13.7).
- **Clean install verified:** the project (src, scripts, tests, data, requirements) was copied to a scratch folder, a new virtual environment was made with Python 3.13.7, `pip install -r requirements.txt` succeeded, all 36 tests passed, `run_all` finished, and all 12 result CSVs were byte-identical to the project's.
- **Not changed:** `docs/` (with the Chapter 14 PDF) is still not in `.gitignore`; decide before any `git add .`.

### F-18 Net migration graph legend (LOW) - FIXED (legend moved to the upper right).

### F-19 Unused `sse()` (LOW) - NOT CHANGED (kept: it documents the objective that `curve_fit` minimizes).

### F-20 Method choices after seeing data (MEDIUM) - DOCUMENTED (methodology, section 7).

### F-21 `project()` accepted past dates (LOW) - FIXED

- `project()` now raises a clear error for dates before the latest census. Verified: `project(..., [2020])` raises ValueError; 2050 baseline still 20,942,304.

---

## 3. Files

**Created:** `scripts/rq1_robustness.py`; `docs/CALABARZON_CORRECTION_LOG.md`; `docs/CALABARZON_UPDATED_METHODOLOGY.md`; results listed in section 1.

**Modified:** `src/calibration.py`, `src/baseline.py`, `src/exact.py`, `src/models.py`; `scripts/rq1_validation.py`, `scripts/rq2_sensitivity.py`, `scripts/rq3_migration.py`, `scripts/rq4_forecast.py`, `scripts/net_migration.py`, `scripts/run_all.py`; `tests/verify.py`, `tests/check_data_loader.py`, `tests/check_migration.py`, `tests/check_calibration.py`; `README.md`, `CLAUDE.md`, `data/README.md`; result files in section 1; `docs/CALABARZON_Task_Assignment.docx` (aligned afterwards).

**Not modified:** `data/calabarzon_census.csv`, `data/calabarzon_vital_stats.csv`, `data/sources/`, `tests/data/`, `src/solvers.py`, `src/data_loader.py`, `src/migration.py`, `requirements.txt`, `docs/LastName_RDA.docx`.

## 4. Verification performed

| Check | Result |
|---|---|
| `python -m tests.verify` | 17 PASS, exit 0 |
| `python -m tests.check_data_loader` | 7 PASS, exit 0 |
| `python -m tests.check_migration` | 5 PASS, exit 0 |
| `python -m tests.check_calibration` | 7 PASS, exit 0 |
| Forced failure in each test file (in memory) | exit 1 for all four |
| `python -m scripts.run_all` | exit 0 |
| `python -m scripts.run_all --test` | exit 0 |
| Regenerated CSVs vs committed originals | all shared numeric values identical |
| Clean install (new venv, Python 3.13.7) | install OK, 36 PASS, outputs byte-identical |
| Graphs inspected | rq1_growth_check, rq2_tornado, rq3_migration, rq4_scenarios, net_migration_check |

## 5. Remaining limitations

- r, K, M remain jointly fitted and not separately identifiable; the fitted M is negative while observed migration is positive.
- Only 3 validation census years; V2's validation result depends on the calibration window.
- The joint uncertainty range is approximate (linearized, parameter uncertainty only).
- RQ3/RQ4 migration cases are what-ifs, not calibrated forecasts; the 10% lower r has no source.
- The model grows faster at the 2024 jump-off than the 2020-2024 census did.
- Open decisions: adviser confirmation of Option A; source for D5; `docs/` in `.gitignore`. (The reason for starting in 1970 was confirmed by the group on 2026-11-23; see `docs/CALABARZON_UPDATED_METHODOLOGY.md` section 3.2.)
