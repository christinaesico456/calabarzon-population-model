# CALABARZON Population Model: Deep Technical Audit Report

**Audit date:** 2026-11-23
**Branch audited:** `moose-wolf` at commit `c3548e5` (the CALABARZON files `src/`, `scripts/`, `tests/`, `data/`, `results/`, `README.md` are identical to `main`: `git diff --stat main moose-wolf` on these paths is empty).
**Python:** 3.13.7, packages exactly as in `requirements.txt` (`pip freeze` matches line for line).

**Audit rules followed.** No project file was modified, deleted or regenerated. No results script was run (they overwrite `results/`). The four test files were run after checking that they only read files. All diagnostic calculations were run from the scratchpad folder, importing the project's own functions read-only. The only new file is this report. Nothing was committed or pushed.

**Labels used.**
- **[VERIFIED]** checked in a file or by running code (file and line given).
- **[REPRODUCED]** recomputed independently during this audit (diagnostic number given).
- **[DIAGNOSTIC]** a new experiment run only for this audit; not an official project result.
- **[ASSUMPTION]** stated by the project, not testable with the available data.
- **[RECOMMENDATION]** a suggestion; nothing was changed.
- **[NOT VERIFIED]** could not be checked.

Diagnostic scripts (kept outside the project): `diag1.py`, `diag2.py`, `diag3.py` in the session scratchpad `audit/` folder. Section numbers below (D1 to D19) refer to their printed sections.

---

## PART A. Executive Summary

### A.1 Overall assessment

The **code is correct**: the equations, the Euler and RK4 solvers, the equilibrium formula, the balancing equation, RMSE and MAPE are implemented exactly as documented, every saved CSV is reproduced to the person by the code, and all 32 tests pass. The **data are well sourced** and traceable.

The **scientific interpretation is the weak point**. The fitted V2 parameters are almost perfectly correlated with each other (r and M: correlation -0.998), so they cannot be read as a real growth rate, a real carrying capacity, or real migration. The audit found a clean mathematical reason why the fitted M must be negative (Section C.2.4), and it has nothing to do with migration. As a consequence, three results are not supported as currently worded:

1. **RQ2** (K "most influential"): the ±2 standard error ranges change one parameter while holding two strongly correlated partners fixed. Every tested combination is rejected by the census itself (calibration MAPE 8.5% to 47%).
2. **RQ3 and RQ4 "high migration"**: they combine r and K that were fitted together with M = -159,076 with observed positive migration that the same model cannot fit. The "high migration" scenario's M is actually -18,065, not the "pre-COVID level".
3. **RQ1's 0.93%** is real but fragile: it depends on the chosen calibration window (4.0% to 8.0% with nearby windows), rests on 3 points whose errors partly cancel, and a naive straight-line trend from 2000 to 2010 gets 1.45%.

None of these require the code to be rewritten. Most require **rewording, extra tables, and honest limitations**. A few need small extra analyses (Part L).

### A.2 Main strengths

- Implementation of V1, V2, Euler, RK4, equilibrium, balancing equation and metrics is correct [VERIFIED, Parts C and E].
- Numerical error of Euler with dt = 0.1 is small (0.085% for V2 at 2024) compared with model error (V2 validation RMSE 177,623) [REPRODUCED, D8].
- Census data: official PSA sources, recorded per row, six-area sum checked against the official total by the loader, consistent 2007 boundaries for 1970 to 2007 [VERIFIED].
- Clean calibration/validation split in the code: no validation year enters the fit [VERIFIED, `src/baseline.py:84`].
- The fit is a unique optimum: five very different starting guesses reach the same r, K, M [DIAGNOSTIC, D3].
- Reproducible: one command (`python -m scripts.run_all`), pinned dependencies, results match the code exactly [REPRODUCED, D6].
- The project already admits the negative M openly (`README.md:33-45`).

### A.3 Main weaknesses

1. Parameters are not individually identifiable; their real-world meaning is not supported (F-01).
2. RQ2 sensitivity method is invalid for correlated parameters, and its "about 95%" claim is wrong (F-02).
3. RQ3 and RQ4 mix incompatible parameter sources; one scenario is mislabeled (F-03).
4. Validation evidence is thin (3 points) and window-dependent; no benchmark model (F-04).
5. At the 2024 jump-off the model grows 1.5 times faster than the latest observed growth (F-05).
6. "V1 birth-death model" does not use births or deaths; several documents say it does (F-07).

### A.4 Most important risks at the defense

- A panelist asks: "Your migration is negative but the region gains migrants. Which number is right, and why should we trust K?" (Part K, Q5 to Q9).
- A panelist asks: "If you change r alone by two standard errors, does the model still fit the census?" (it does not: MAPE 44%).
- A panelist asks: "Would a straight line do as well?" (almost: 1.45% vs 0.93%).

---

## PART B. Project Architecture

### B.1 Structure (CALABARZON only; `isle_royale/` is a separate model, not audited here)

```
data/      calabarzon_census.csv (11 censuses), calabarzon_vital_stats.csv (2015-2024), README.md, sources/ (PSA files)
src/       models.py, solvers.py, exact.py, data_loader.py, migration.py, calibration.py, baseline.py, plot_style.py
scripts/   rq1_validation.py, rq2_sensitivity.py, rq3_migration.py, rq4_forecast.py, net_migration.py, run_all.py,
           test_run.py, plot_verification.py (TEST VALUES demos)
tests/     verify.py (14), check_data_loader.py (7), check_migration.py (5), check_calibration.py (6),
           make_test_data.py (WRITES tests/data/), data/ (TEST VALUES files)
results/   10 real outputs (5 CSV, 5 PNG) tracked by Git; TEST_* outputs ignored
```

### B.2 File-by-file review

| File | Purpose | Main functions | Inputs | Outputs | Depends on | Notes (duplication, unused, consistency) |
|---|---|---|---|---|---|---|
| `src/models.py` | dN/dt functions | `rate_v1` (l.10-32), `rate_v2` (l.36-62) | N, params dict | persons/year | none | Correct. Docstring of `rate_v1` (l.21-22) describes b, d as real birth/death rates with example values; in all real runs b = fitted net rate, d = 0 |
| `src/solvers.py` | time grid and solvers | `make_time_grid` (l.12), `euler_solve` (l.45), `rk4_solve` (l.89), `solve_at_times` (l.144) | rate function, N0, params, t_end or t_points, dt | (t, N) arrays or N at chosen times | NumPy | Correct. `solve_at_times` is Euler-only (l.174); no way to choose RK4 for results |
| `src/exact.py` | exact solutions, equilibrium | `exact_v1`, `exact_logistic`, `equilibrium_v2` (l.72-106) | t, N0, params | arrays / float or None | NumPy | Correct. Returns only the upper (stable) root; the lower unstable root is not mentioned anywhere |
| `src/data_loader.py` | load and check data | `date_to_decimal_year` (l.20), `load_census` (l.45), `load_vital_stats` (l.115) | CSV paths | DataFrames with `total`, `decimal_year`, `t` | Pandas | Good checks (partial rows, area sum vs total). `crude_birth_rate`/`crude_death_rate` columns are never read |
| `src/migration.py` | balancing equation | `calendar_years_in`, `has_vital_stats_for`, `events_between` (l.38), `net_migration_by_period` (l.71) | census, vital stats | per-period M table | NumPy, Pandas | Correct; rule D1 is provisional (l.10-14) |
| `src/calibration.py` | fitting and metrics | `sse` (l.26, **never called**), `rmse`, `mape` (l.36), `calibrate_v1` (l.41), `calibrate_v2` (l.77) | census t and N | fitted values and standard errors | SciPy `curve_fit` | Docstring l.9-11 says births/deaths missing "1970 to 2003" (data say 1970 to 2014). Covariance off-diagonals are discarded (l.118) |
| `src/baseline.py` | shared setup | `choose_mode`, `build_baseline` (l.60), `print_baseline`, `observed_migration`, `project` (l.169) | mode dict | baseline dict | all of src | Docstring l.9-12: "1970 to 2003", "2010 onward" (actually 2015 onward). Refit runs in every script (5 identical fits per `run_all`, harmless) |
| `src/plot_style.py` | colors | `style_axes` | axes | none | Matplotlib | fine |
| `scripts/rq1_validation.py` | RQ1 | top-level | baseline | 2 CSV, 1 PNG | src | Correct |
| `scripts/rq2_sensitivity.py` | RQ2 | top-level | baseline | CSV, PNG | src | Method problem (F-02); l.11 "about a 95% range" incorrect |
| `scripts/rq3_migration.py` | RQ3 | top-level | baseline, vital stats | CSV, PNG | src | Mixes sources (F-03); l.85 would crash (`round(None)`) if an M below -rK/4 were ever added |
| `scripts/rq4_forecast.py` | RQ4 | top-level | baseline, vital stats | CSV, PNG | src | Scenario label problem (F-03); 10% unsourced (l.44) |
| `scripts/net_migration.py` | M check | top-level | baseline, vital stats | CSV, PNG | src | Docstring l.8-9 out of date ("1970 to 2003", "about 2010 onward") |
| `scripts/run_all.py` | run all results | loop over 5 scripts | none | all results | subprocess | Does not run the tests |
| `scripts/test_run.py`, `plot_verification.py` | TEST VALUES demos | top-level | none | `results/TEST_*.png` | src | Not part of the results pipeline |
| `tests/*.py` | verification | top-level scripts | `tests/data/` | printed tables only | src | No `assert` or exit code: a FAIL still exits 0 (F-09). `pass_or_fail` duplicated in 4 files |

### B.3 Execution and data flow [VERIFIED]

```
data/calabarzon_census.csv
  -> load_census: drop empty rows, check 6 areas = total, date -> decimal year, t = 0 at 1970-05-06
  -> build_baseline: keep years <= 2010 (8 points)
       -> calibrate_v1: curve_fit, model = Euler(dt 0.1) of r*N, 1 parameter
       -> calibrate_v2: curve_fit (trf, bounds r>0, K>0), model = Euler(dt 0.1) of rN(1-N/K)+M, 3 parameters
  -> RQ1: Euler from 1970 to every census date; RMSE/MAPE on calibration and validation rows
  -> project(): Euler from the 2024 census COUNT (16,933,234 at 2024.4973) forward
       -> RQ2: r, K, M one at a time at +/- 2 SE -> 2050
       -> RQ3: fitted r, K with M in {fitted, 0, observed 2020-24, observed 2015-20} -> N*, 2050, 2100
       -> RQ4: baseline, r x 0.9, M + (212,394 - 71,383) -> 2030, 2040, 2050
data/calabarzon_vital_stats.csv (2015-2024 only)
  -> load_vital_stats -> net_migration_by_period (rule D1) -> observed M (2 periods)
       -> used in RQ3 and RQ4 and in net_migration.py (check only, never in fitting)
```

**Disconnected or missing steps.** (1) The vital statistics never inform the model's natural increase; they are only used for M. (2) The tests are not part of `run_all`. (3) No step quantifies projection uncertainty jointly. (4) No benchmark model.

---

## PART C. Mathematical Model Audit

### C.1 V1: dN/dt = (b - d) N

| Question | Finding |
|---|---|
| Implemented correctly? | Yes: `(b - d) * N` (`src/models.py:32`) [VERIFIED] |
| What are b and d in the code? | In every real run, **b = the fitted net rate r1 and d = 0** (`src/calibration.py:69`, `scripts/rq1_validation.py:41`). b and d are never estimated separately and never taken from PSA [VERIFIED] |
| Units | r1 per year; (1/year)(persons) = persons/year [VERIFIED] |
| Constant rate? | Yes, for the whole run |
| Unlimited growth? | Yes: N(t) = N0 e^(r1 t), doubling every ln2/0.03342 = 20.7 years |
| Initial condition | N0 = 3,356,327 at t = 0 = 1970-05-06; the 1970 error is exactly 0 by construction [VERIFIED] |
| Results consistent with the equation? | Yes: Euler V1 at 2024 = 20,443,537 vs exact 20,505,290 (Euler error -0.30%, D8) [REPRODUCED] |
| Appropriate for the objectives? | Appropriate only as the **basic reference model**. Its validation bias is entirely positive (+1.96 million on average), as expected for unlimited growth (D6) |

**Is V1 "fitted r" misinterpreted?** Yes, in documents: `data/README.md:8` and `:90-91` say V1 uses b and d from vital statistics; the Research Day document (`docs/LastName_RDA.docx`, Step 5) says "b and d are used in the basic model". In reality V1 is a **one-parameter exponential curve fit**; calling it a "birth-death model" is accurate only for its equation, not for how it is parameterized (F-07).

### C.2 V2: dN/dt = r N (1 - N/K) + M

| Question | Finding |
|---|---|
| Logistic implemented correctly? | Yes (`src/models.py:60`) [VERIFIED] |
| Migration sign | Added with + (`:62`); M > 0 adds people [VERIFIED] |
| Units | rN(1-N/K): (1/yr)(persons)(1) = persons/yr; M: persons/yr. Consistent [VERIFIED] |
| M constant? | Yes, one number for 1970 to 2200 |
| K fixed? | Yes |
| N < K | natural increase > 0, slowing as N grows (test `verify.py:184-198` and logistic exact test) |
| N > K | natural increase < 0; with M = 0, N falls toward K (test `verify.py:214-228`) |
| Negative M | adds a constant loss; creates a lower **unstable** equilibrium (C.3) |
| Negative N possible? | The ODE can go negative when M < 0; the solvers clip at 0 (`src/solvers.py:82-83`, `:138-139`). RK4 clips only the final value, not intermediate stages (harmless here) |
| Extreme values | M < -rK/4 = -508,155 gives collapse to 0 (test `verify.py:247-262`); `rq3_migration.py:85` would crash on `round(None)` in that case (not reached with current data) |

#### C.2.4 Why the fitted M must be negative (new, rigorous result) [DIAGNOSTIC, D11]

Divide V2 by N to get the per-person growth rate:

    g(N) = r (1 - N/K) + M / N
    dg/dN = -r/K - M / N^2

- If **M >= 0**, dg/dN < 0 for every N > 0: the per-person growth rate **must fall** as the population grows.
- If **M < 0**, g rises while N < sqrt(-M K / r), then falls. With the fitted values the turning point is sqrt(159,076 x 24,083,970 / 0.08440) = **6.74 million** (reached about 1991).

The census shows per-person growth **rising** from 3.03%/yr (1970-75) to 3.29% (1975-80), 3.74% (1990-95) and 3.96% (1995-2000), then falling to 1.07% (2020-24) (D11). A model with M >= 0 cannot produce a rise. The least-squares fit therefore pushes M negative to bend the early curve. **The negative M is a structural artifact of fitting a rising-then-falling per-person growth rate with this equation**, not a migration estimate. Supporting evidence:

- With M fixed at 0, the best logistic fit sends K to 2.6 trillion, i.e. it becomes V1 exactly (r = 0.03342, val MAPE 11.97%) (D4). So K alone adds nothing; the improvement over V1 comes only from K and a negative M together.
- With M fixed at the observed +71,383 or +212,394, calibration MAPE rises to 3.95% and 9.88% and validation MAPE to 2.45% and 12.01% (D4). This confirms the project note in `CLAUDE.md` section 9 with actual numbers.
- The model's natural increase per person in 1970-75 is r(1 - N/K) = **7.17%/yr**, offset by M/N = -4.39% (D11). In 2015-2024 the model's natural increase is 3.08% and 2.64% per person, while PSA births and deaths give **1.06% and 0.64%** (D12): 2.9 to 4.1 times the observed value.

### C.3 Equilibrium analysis [REPRODUCED, D10]

Set rN(1 - N/K) + M = 0, multiply by -K/r: N^2 - K N - M K / r = 0, so

    N = (K/2) [1 ± sqrt(1 + 4M/(rK))]          (real only if M >= -rK/4)
    f'(N) = r (1 - 2N/K);  at N+: f' = -r sqrt(D) < 0 (stable);  at N-: f' = +r sqrt(D) > 0 (unstable)

| Case | M (per yr) | N+ (stable) | N- (unstable threshold) |
|---|---|---|---|
| fitted | -159,076 | 22,022,705 | **2,061,265** |
| M = 0 | 0 | 24,083,970 (= K) | 0 |
| observed 2020-24 | 71,383 | 24,901,989 | negative (not physical) |
| observed 2015-20 | 212,394 | 26,381,413 | negative (not physical) |
| RQ4 high migration | -18,065 | 23,867,985 | 215,985 |
| RQ2 M low | -248,550 | 20,649,076 | **3,434,895 (above the 1970 count)** |

- `equilibrium_v2` returns N+ correctly and matches the CSV exactly [VERIFIED].
- The documentation (`src/exact.py:78-81`, `CLAUDE.md` section 4) correctly states the M = 0, M > 0, M < 0 and M < -rK/4 cases, but **never mentions the unstable lower equilibrium**. With the fitted M, any population below 2.06 million would decline to 0; with the RQ2 "M low" value the 1970 population itself would be below the threshold. This is a property the defense should know.
- The reported range "22.0 to 26.4 million" is correct for the four RQ3 cases, but it is a **what-if range across M values**, not an uncertainty range.
- Two RQ2 cases put the 2024 census above N+: with K - 2 SE, N+ = 16.15 million < 16.93 million, so the "projection" is a **decline** to 16.29 million by 2050.

### C.4 Dimensional consistency [VERIFIED]

All terms of both ODEs are persons/year; 4M/(rK) is dimensionless; ln2/(b - d) is years; RMSE and standard errors carry the parameter's units; MAPE is %. No dimensional errors found.

### C.5 Assumptions

| Assumption | Where | Classification | Reason |
|---|---|---|---|
| Constant r for 1970-2050 | V2 | **Questionable** | per-person growth rose then fell (C.2.4); fertility and mortality changed |
| Constant K | V2 | Simplifying but acceptable **if K is presented as a fitted curve shape**, not a capacity | K is not identifiable separately (F-01) |
| Constant M | V2 | **Scientifically unsupported by the data** | observed M fell from 212,394 to 71,383 in under 10 years (`results/net_migration_check.csv`) |
| One homogeneous population | both | Simplifying but acceptable | standard for aggregate models |
| Fixed 2007 regional boundaries for 1970-2007 | data | Reasonable | towns summed on 2007 boundaries (census notes) |
| Deterministic, continuous N | both | Reasonable | population in millions |
| Registered births/deaths complete | M check | Questionable | registration completeness not adjusted (`README.md:138`) |
| Unlimited growth | V1 | Acceptable for a reference model only | shown to fail in validation |

---

## PART D. Dataset Audit

| Item | Finding |
|---|---|
| Origin | PSA: 2007 Census Table 1 (1970-2007), Table A 2010/2015/2020 (12 July 2021), 2024 POPCEN Region IV-A Excel; PSA special releases and OpenSTAT for births/deaths [VERIFIED: `source` column of both CSVs; files in `data/sources/`] |
| Traceability | Every row has a source; files for census are stored locally. Births 2020-2024, deaths 2022-2024 and the OpenSTAT tables were only viewed online (`CLAUDE.md` section 9) [VERIFIED] |
| Coverage | Census: 11 years, irregular intervals (5, 5, 10, 5.3, 4.7, 7.3, 2.7, 5.3, 4.7, 4.2 years). Vital statistics: 2015-2024 only; 1970-2014 empty on purpose [VERIFIED] |
| Geography | 5 provinces + Lucena City, Lucena once, Quezon without Lucena; 1970-2007 rebuilt on 2007 boundaries (no Aurora, no Metro Manila towns) [VERIFIED: notes column] |
| Missing / duplicated | No missing area values, no duplicated years (D-check) [VERIFIED] |
| Units | persons; counts as integers [VERIFIED] |
| Actual counts or estimates? | Census counts. 2010 Rizal: PSA note on 18,989 persons in an area disputed with Pasig, inclusion unknown [VERIFIED note; inclusion NOT VERIFIED] |
| Reconstruction / interpolation | No interpolation of data. The model is read between Euler grid points by linear interpolation; effect at most 0.0003% (D9) [REPRODUCED] |
| Partial years | Decimal years with leap-year handling (`src/data_loader.py:36-42`): 2015-08-01 = 2015.5808, 2024-07-01 = 2024.4973 [REPRODUCED] |
| Starting / latest observation | 3,356,327 (1970-05-06); 16,933,234 (2024-07-01) [VERIFIED] |
| Annual vs census observations | Model is continuous; it is compared only at census dates. This is methodologically appropriate; no annual series is invented [VERIFIED] |
| Leakage | **No numerical leakage**: the fit uses only `year <= 2010` (`src/baseline.py:84`) [VERIFIED]. Design-level note: Option A and the fallback were decided after seeing 2015-2024 vital statistics (`CLAUDE.md` section 9); the calibration window was set on 2026-10-05, before data entry |
| Vital statistics basis | usual residence; registration year vs occurrence year and completeness are not documented per row [NOT VERIFIED] |
| Balancing-equation sensitivity | Rule D1 gives 212,394 and 71,383; a whole-calendar-year rule gives 200,022 and 72,391 (D13). Sign and size unchanged; 6% difference for 2015-20 |
| "pre-COVID" label | the 2015-2020 period ends 2020-05-01 and includes Jan to Apr 2020 (`scripts/rq4_forecast.py:14-17`) |

**Assessment:** data quality is good for the census; the vital statistics are adequate for a 2015-2024 check but cannot support calibration.

---

## PART E. Numerical Methods Audit

### E.1 Euler [VERIFIED, `src/solvers.py:45-85`]

- Update N[k+1] = N[k] + dt f(N[k]) (l.79). The ODEs are autonomous (no explicit t), so f(t, N) = f(N) is correct.
- Grid from `np.linspace` with a divisibility check (l.33-40); `solve_at_times` runs to ceil(T/dt) steps and interpolates (l.172-177).
- Clip at 0 after each step (l.82-83).

### E.2 RK4 [VERIFIED, `src/solvers.py:127-135`]

All four stages and the weights (1, 2, 2, 1)/6 are correct. For an autonomous ODE the stage times are not needed.

### E.3 Convergence experiment [DIAGNOSTIC, D8; reference = SciPy DOP853, rtol 1e-12]

| Run | dt = 1.0 | 0.5 | **0.1 (used)** | 0.05 | 0.01 | RK4 at 0.1 |
|---|---|---|---|---|---|---|
| V2 1970 to 2024 census date | -0.876% | -0.431% | **-0.085%** | -0.042% | -0.0085% | -6.7e-5% |
| V1 1970 to 2024 | -2.91% | -1.48% | **-0.30%** | -0.15% | -0.030% | +1.4e-4% |
| V2 projection 2024 to 2050 | +0.225% | +0.113% | **+0.022%** | +0.011% | +0.002% | -2.8e-6% |
| V1 80 years | -4.28% | -2.18% | **-0.445%** | -0.223% | -0.045% | ~0 |

- Euler error halves when dt halves (first order); RK4 is about 4th order. Both converge to the same answer [REPRODUCED].
- Over 80 years with the fitted values, Euler and RK4 differ by at most **0.232% (V2, around 2000)** and **0.445% (V1, 2050)** (D16). This confirms the earlier unsaved figures.
- **Effect on fitted parameters:** refitting with RK4 or an exact solver gives r = 0.08413, K = 24,145,420, M = -158,664 instead of 0.08440, 24,083,970, -159,076 (D3). Differences are 0.3% or less, far inside the standard errors. The official values are "Euler-dt-0.1 values"; this is consistent across all analyses because all results use the same `solve_at_times`.
- **dt = 0.1 is sufficient**: the numerical error (about 14,500 persons at 2024 for V2) is 12 times smaller than V2's validation RMSE.

**Verdict: PASS.**

---

## PART F. Calibration and Parameter Audit

### F.1 Method [VERIFIED]

- `scipy.optimize.curve_fit` (`src/calibration.py:72`, `:112-115`), minimizing SSE of Euler N vs census.
- V1: 1 parameter, no bounds (Levenberg-Marquardt). V2: 3 parameters, bounds r > 0, K > 0, M free, so the trust-region reflective method; `x_scale="jac"`.
- Starting guesses (`src/baseline.py:94-96`): r = average log growth 0.03310, K = 2 x max = 25.2 million, M = 0.
- Data: 8 points (1970 to 2010), dof = 5 for V2. No warnings; "ftol termination", 26 evaluations (D1, D2).
- Multi-start from five very different guesses: same optimum to 6 digits (D3). **The optimum is unique.**

### F.2 Fitted values [REPRODUCED, D1]

| Parameter | Value | Standard error | Relative SE |
|---|---|---|---|
| V1 r1 = b - d | 0.0334197 /yr | 0.00017344 | 0.5% |
| V2 r | 0.0843973 /yr | 0.0146407 | 17.3% |
| V2 K | 24,083,970 | 2,899,553 | 12.0% |
| V2 M | -159,076 /yr | 44,737 | 28.1% |

All previously reported values are confirmed exactly.

### F.3 Identifiability and correlation [DIAGNOSTIC, D2, D17, D18]

Correlation matrix of (r, K, M) from the same `curve_fit` call:

|   | r | K | M |
|---|---|---|---|
| r | 1 | -0.978 | **-0.998** |
| K | -0.978 | 1 | 0.962 |
| M | -0.998 | 0.962 | 1 |

- Correlation -0.998 means the census only pins down a **combination** of r and M, not each one. `calibrate_v2` discards these off-diagonal terms (`src/calibration.py:118`), so no output shows this.
- **Calibration-window robustness** (D17): r, K, M change strongly with the window:

| Fit window | r | K | M | Validation MAPE on later censuses |
|---|---|---|---|---|
| 1970-2010 (official) | 0.0844 | 24.08 M | -159,076 | 0.93% (2015, 2020, 2024) |
| 1970-2007 | 0.0713 | 28.89 M | -122,431 | 4.01% (2010-2024) |
| 1970-2000 | 0.0451 | effectively infinite | -57,480 | 22.43% |
| 1975-2010 | 0.1109 | 21.51 M | -255,453 | 3.25% |
| 1980-2010 | 0.1561 | 20.07 M | -438,592 | 6.57% |
| 1990-2010 | 0.1929 | 19.85 M | -607,300 | 8.03% |

- **Leave-one-out** (D18): dropping one census point moves K between 21.7 and 28.9 million and M between -122,431 and -215,978.
- **Standard errors** are the usual linearized curve_fit errors scaled by the residual variance (s = 85,158 persons, dof 5). With correlations near 1 the linear approximation is weak, and ±2 SE with 5 dof covers about **90%**, not 95% (t multiplier 2.571 for 95%) (D14).

### F.4 Special investigation: the migration parameter

| Question | Answer (evidence) |
|---|---|
| 1. Why negative? | Because per-person growth rose 1970-2000; V2 can only produce rising per-person growth when M < 0 (C.2.4, proven) |
| 2. Caused by the mathematical structure? | Yes (C.2.4) |
| 3. Compensates for r or K? | Yes: r and M correlation -0.998; the fitted r gives a natural increase 2.9 to 4.1 times the PSA value in 2015-2024, offset by the negative M (D12) |
| 4. Identifiable? | Not separately from r (F.3); its value moves from -57,480 to -607,300 with the window |
| 5. Proxy for other effects? | Yes, it acts as a shape parameter that allows the early acceleration of per-person growth (for example the 1980s-90s industrial boom), and a time-varying growth pattern the constant-parameter model cannot otherwise express. The specific real cause is [NOT VERIFIED] with the available data |
| 6. Does observed migration support it? | No: +212,394 (2015-20) and +71,383 (2020-24) per year (`results/net_migration_check.csv`) |
| 7. Units and geography consistent? | Yes: persons/year, same six areas, births/deaths by usual residence |
| 8. Constant or time-dependent? | The data show it changes fast; a constant M is not supported (F-01) |
| 9. Unsuitable for interpretation? | The fitted M **cannot be interpreted as net migration**. V2 can still be used as a descriptive curve for the census, provided its parameters are not given demographic meaning |

**Fitted parameter vs observed quantity.** A fitted parameter is whatever value makes the model curve closest to the data, given the model's form; if the form is wrong (here: constant r, K, M), the parameter absorbs that error. An observed demographic quantity (balancing-equation M) is measured from independent records (births, deaths, census) and has a real meaning regardless of any model. The two agree only if the model form is right.

---

## PART G. Validation and Statistical Audit

### G.1 Methodology [VERIFIED]

Calibration rows: 1970, 1975, 1980, 1990, 1995, 2000, 2007, 2010. Validation rows: 2015, 2020, 2024 (`scripts/rq1_validation.py:56`). Validation years are never used in fitting. Both models use the same data, years, solver and metric functions: the comparison is procedurally fair.

### G.2 Metrics recomputed by hand from the saved CSV [REPRODUCED, D6]

| Rows | Model | RMSE | MAPE | MAE | Mean bias |
|---|---|---|---|---|---|
| calibration | V1 | 123,226 | 1.4107% | 105,970 | +24,997 |
| calibration | V2 | 67,323 | 0.9406% | 61,330 | -10,720 |
| validation | V1 | 2,269,882 | 11.9699% | 1,957,919 | **+1,957,919** |
| validation | V2 | 177,623 | 0.9286% | 151,456 | -20,673 |

- MAPE formula (`src/calibration.py:38`) equals (100/n) Σ|(sim - obs)/obs|. No zero-division guard, but census values are never 0. Rounding to 2 decimals is appropriate.
- Calibration MAPE includes 1970, whose error is 0 by construction; excluding it gives V1 1.61%, V2 1.08%. LOW issue (F-14).
- Fresh simulation equals the saved CSV to 0 persons.

### G.3 Model comparison

| Evidence | Supports V2 over V1? |
|---|---|
| Validation MAPE 0.93% vs 11.97% | Yes, clearly |
| Bias: V1 always too high, growing with time | Yes, expected for exponential growth |
| AICc on the 8 calibration points: V1 193.95, logistic M=0 199.55, V2 199.21 (lower is better) (D5) | **No**: with 8 points the 2 extra parameters are not justified by the calibration fit alone |
| Naive straight-line trend 2000-2010 extended: validation MAPE **1.45%** (D5) | V2 beats it, but only by 0.5 points |
| Quadratic in time: 6.90%; straight line 1970-2010: 10.28%; exponential 2000-2010: 7.39% (D5) | V2 better |
| Window robustness: 0.93% only for the official window; 3.25% to 8.03% for nearby windows (F.3) | **Weakens** the 0.93% claim |

**What the validation supports:** "Over 2015 to 2024, V2 calibrated on 1970 to 2010 reproduced the three census counts with a mean absolute error of 0.93%, much better than V1 (11.97%). The result depends on the calibration window and rests on three points." It does **not** support: that the fitted r, K, M are real, that V2 will stay this accurate, or that V2 is "validated" in general.

**Overfitting:** with 3 parameters and 8 points, and parameters this correlated, overfitting is a real concern; the window and leave-one-out results (F.3) show the parameters are not stable, although the curve itself fits well.

### G.4 Residual analysis [REPRODUCED, `results/rq1_observed_vs_simulated.csv`, D7]

- V2 calibration errors: -1.47, -2.22, +1.19, +0.99, -0.77, -0.48, +0.40%: runs of signs (two negative, two positive, two negative, one positive), a mild wave pattern, no strong trend.
- V2 validation: +0.22% (2015), **-1.59% (2020)**, +0.97% (2024). The 2020 and 2024 errors have opposite signs and partly cancel in MAPE.
- Growth per period (persons/yr), observed vs V2: 2015-20: 374,811 vs 313,721 (V2 too slow, ratio 0.84); **2020-24: 177,166 vs 278,542 (V2 57% too fast, ratio 1.57)**. The model misses the 2020-2024 slowdown.
- At the 2024 jump-off, the model's dN/dt is **265,241 per year** vs the observed 2020-24 average of 177,166 (D15). Errors in growth are likely to grow in the first years of the projections (F-05). Whether 2020-24 is a temporary COVID-period effect is [NOT VERIFIED].

---

## PART H. Sensitivity and Scenario Audit

### H.1 RQ2 [REPRODUCED, D14]

- Parameters varied one at a time, each at fitted ± 2 SE, others fixed (`scripts/rq2_sensitivity.py:46-76`). The percentages in `results/rq2_sensitivity.csv` are recomputed exactly.
- **The method is not valid for these parameters.** Because r, K and M are correlated at -0.98 to -0.998, changing one alone produces combinations the census rejects:

| One-at-a-time case | Calibration SSE vs best fit | Calibration MAPE |
|---|---|---|
| r - 2 SE | x 6,104 | 44.16% |
| r + 2 SE | x 4,605 | 42.63% |
| K - 2 SE | x 466 | 11.43% |
| K + 2 SE | x 317 | 8.50% |
| M - 2 SE | x 7,145 | 47.43% |
| M + 2 SE | x 2,437 | 31.77% |

  So the bars of the tornado chart describe parameter sets that do **not** reproduce 1970-2010.
- The "about a 95% range" comment (`scripts/rq2_sensitivity.py:11`) is incorrect: about 90% with 5 dof and only for one parameter at a time with the others **free**, not fixed.
- The M range (-248,550 to -69,602) is entirely negative and never includes observed migration.
- **Is "K is most influential" supported?** Partly. Local elasticities of the 2050 population: K **+0.884**, r +0.190, M -0.102 (a 1% change in K changes N2050 by 0.88%) (D14). So K is the most influential **per percent change** in this local sense. The **swing sizes** (42.7%, 13.7%, 11.5%) are not meaningful uncertainty measures.
- Joint uncertainty: drawing (r, K, M) together from the fitted covariance gives a 2050 range of **16.2 million to 23.8 million** (2.5% to 97.5%, median 21.0 million) (D14) [DIAGNOSTIC].
- What was done is **local, one-at-a-time sensitivity**, not global sensitivity analysis (no joint variation, no interactions, no variance decomposition).

### H.2 RQ3 [REPRODUCED, D10]

- Equilibria and 2050/2100 values in `results/rq3_migration_equilibrium.csv` are correct for the equation.
- **Internal consistency problem:** r = 0.0844 and K = 24.08 million exist only together with M = -159,076. Combining them with M = +71,383 or +212,394 describes a model that the 1970-2010 census rejects (D4: fixing M positive and refitting r, K gives a much worse fit). The rows are what-if values of the equation, not projections of a fitted model. The script already says "NOT forecasts" (`scripts/rq3_migration.py:17-18`); the paper must also say that the observed M levels are incompatible with the fitted r and K.
- The direction (more migration, higher equilibrium) is a mathematical property of the equation (dN*/dM > 0), not an empirical finding.

### H.3 RQ4 [REPRODUCED, D15]

| Scenario | Check | Issue |
|---|---|---|
| Baseline | values reproduced | starts from the 2024 count with growth 1.5x the latest observed (F-05) |
| Lower growth rate | r x 0.9 = 0.0759575; values reproduced | **No source** (`scripts/rq4_forecast.py:40-44`, D5). Because r is not a demographic rate (C.2.4), "10% lower r" cannot be mapped to a fertility or mortality change. At the 2024 census it lowers the model's natural increase by 0.25 points (2.51% to 2.26% per person) while the observed natural increase is only about 0.64% per person |
| High migration | M = -159,076 + 141,011 = **-18,065**; values reproduced | Labeled "migration back to pre-COVID level" (`scripts/rq4_forecast.py:76`), but the model's migration stays **negative**. It is "fitted M plus the observed drop between the two periods". Same consistency problem as RQ3 |

Projections are correctly labeled "projections under stated assumptions, not predictions" in the scripts and graphs [VERIFIED].

---

## PART I. Software Quality and Testing

### I.1 Code quality

| Aspect | Assessment |
|---|---|
| Organization, modularity, naming | Good: names match equations; one script per RQ; shared setup in `baseline.py` |
| Duplication | `pass_or_fail` in 4 test files; `build_baseline` refits in every script (harmless, about 1 s) |
| Unused code | `sse()` (`src/calibration.py:26`) never called; crude-rate columns never read |
| Input validation | Good in loaders; none in `project()` / `solve_at_times()` for times before the start (np.interp silently clamps) |
| Error handling | `equilibrium_v2` may return None; `rq3_migration.py:85` would crash on it |
| Hard-coded values | Named constants at file tops (`DT`, `CALIBRATION_END_YEAR`, `TARGET_YEAR`, `LOWER_R_CHANGE`, `END_YEAR`) |
| Paths | Relative (`data/`, `results/`); must run from the project folder with `python -m` (documented, `README.md:115`) |
| Logging | print statements; adequate |
| Performance | fine |

### I.2 Reproducibility

- `requirements.txt` matches the installed packages exactly; Python version (3.13.7) is not documented.
- No hidden dependence on VS Code settings; `.claude/settings.local.json` is not tracked.
- Clean-environment install was **[NOT VERIFIED]** (not attempted, to avoid changing the environment).
- `docs/` is untracked and holds a copy of the Chapter 14 PDF (`docs/POPULATION-DYNAMICS-MODEL (1).pdf`); `git add .` would publish it.
- `tests/make_test_data.py` overwrites `tests/data/`; it was not run.

### I.3 Automated tests [VERIFIED: run 2026-11-23; 14 + 7 + 5 + 6 = 32 PASS, 0 FAIL]

| Test (file:line) | Verifies | Expected result correct? | Edge case? |
|---|---|---|---|
| Euler vs exact V1 (`verify.py:50`) | Euler on exponential | yes | no |
| Euler vs exact logistic (`:65`) | Euler on logistic, M = 0 | yes | no |
| Error halves with dt (`:83`) | first-order convergence | yes (ratio 1.998) | yes |
| RK4 vs exact V1 (`:102`) | RK4 | yes, but tolerance 0.5% is far too loose to detect a wrong RK4 weight | weak |
| Euler vs RK4 with M (`:117`) | consistency with migration | yes | no |
| b = d constant (`:132`) | zero growth | yes | yes |
| b < d declines (`:146`) | decline | yes | yes |
| Doubling time (`:163`) | ln2/(b-d) | yes | no |
| V2 to V1 when K = inf, M = 0 (`:184`) | model reduction | yes | yes |
| N0 = K stays (`:200`) | equilibrium at K | yes | yes |
| N0 > K declines (`:214`) | above K | yes | yes |
| Equilibrium M = ±100,000 (`:231`) | N+ formula | yes | partly |
| Large negative M (`:247`) | clip at 0, no N* | yes | yes |
| Data loader 7 checks | dates, skips, sums, errors | yes | yes |
| Migration 5 checks | rule D1, balancing equation, skips | yes | yes |
| Calibration 6 checks | metrics, recovery of known parameters | yes | partly |

**Tests are independent** (each builds its own inputs). **They verify code, not science**: none checks agreement with CALABARZON reality.

**Missing tests:** RK4 order of convergence (ratio about 16); RK4 vs exact logistic; `solve_at_times` interpolation; `project()` (jump-off date and count); the lower unstable equilibrium (start below N- collapses); RQ2/RQ3/RQ4 calculations; invalid inputs (K <= 0, r <= 0, dt not dividing); calibration on noisy data (identifiability). **No test returns a non-zero exit code on FAIL** (`tests/verify.py:276-295` and the other files only print).

---

## PART J. Documentation Consistency

| # | Statement | Where | Problem | Correction |
|---|---|---|---|---|
| J1 | births/deaths unavailable "1970 to 2003"; check "from about 2010 onward" | `src/calibration.py:9-10`, `src/baseline.py:9-12`, `scripts/net_migration.py:8-9` | Data: unavailable 1970-2014; check works 2015 onward | "1970 to 2014", "2015 onward" |
| J2 | vital stats give "b and d for V1"; "V1 uses b and d" | `data/README.md:8`, `:90-91` | V1 uses a fitted net rate | update |
| J3 | "b and d are used in the basic model. r and K are estimated from the census." | `docs/LastName_RDA.docx` Step 5 | V1 uses fitted r1; M is also estimated | update before reuse |
| J4 | `rate_v1` docstring: b, d = real birth/death rates (e.g. 0.025, 0.006) | `src/models.py:21-22` | true for tests only | add a note |
| J5 | "about a 95% range" | `scripts/rq2_sensitivity.py:11` | about 90%, one-at-a-time | correct |
| J6 | "the longest bar is the parameter that matters most" | `scripts/rq2_sensitivity.py:150` (graph title) | overstated (H.1) | soften |
| J7 | "migration back to pre-COVID level" | `scripts/rq4_forecast.py:14-17`, `:76`; README RQ4 row | model M stays -18,065 | relabel |
| J8 | "The likely reason is that real migration changes over time" | `README.md:42-44` | incomplete: the decisive reason is the rising per-person growth (C.2.4) | extend |
| J9 | Rubric 50/30/20 | `CLAUDE.md:31` | official guide: 40/40/20 | update |
| J10 | "V2 reproduced/matched the census within about 1%" | `docs/CALABARZON_Group_Task_Assignment_and_Writing_Guide.md:360`, `docs/Task_Assignment_for_Google_Docs.txt:290` | 2020 error is -1.59% | "average error 0.93%, largest 1.59%" |
| J11 | "K most affects the 2050 projection" stated as a finding | README RQ2 row, both task guides | method issue (H.1) | qualify |
| J12 | Equilibrium described only as N* | `src/exact.py:72-81`, `CLAUDE.md` section 4 | unstable lower root omitted | add |
| J13 | `results/` graphs and CSVs | all | consistent with each other and with the code [VERIFIED] | none |

Parameter values, periods, and projection values are identical across README, CLAUDE.md, CSVs and both guides [VERIFIED].

---

## PART K. Research Defense Questions (with evidence-based answers)

Format: **Q** question. *Why asked.* **A** answer. *Source.* *Caveat.*

1. **Q** Why a differential-equation model and not a statistical trend? *Tests understanding of mechanism.* **A** To represent births, deaths, limits and migration as processes and run scenarios; the equations come from Module 4 (unconstrained and constrained growth). *`src/models.py`.* *A straight line from 2000-2010 validates almost as well (1.45%), so the benefit is explanatory, not purely predictive.*
2. **Q** Why is V1 called a birth-death model if you never use births or deaths? *Spots the parameterization.* **A** Its equation is dN/dt = (b - d)N, but births and deaths before 2015 are not online, so only b - d = 0.03342 was fitted to the census; in code b = r1, d = 0. *`src/calibration.py:68-74`.* *It is effectively an exponential fit.*
3. **Q** Why does V1 fail after 2010? *Basic understanding.* **A** It has a constant per-person growth rate; CALABARZON's per-person growth fell from about 3.2% (2000-07) to 1.1% (2020-24); V1 errors grow to +20.73% by 2024. *`results/rq1_observed_vs_simulated.csv`.*
4. **Q** What does K = 24.08 million mean? *Interpretation.* **A** It is the value that best shapes the 1970-2010 curve together with r and M. It is not a measured capacity: it changes from 19.9 to 28.9 million (or infinity) with the calibration window and is correlated -0.98 with r. *Audit D2, D17.*
5. **Q** Your M is -159,076 but PSA data show +212,394 and +71,383. Which is right? *The key discrepancy.* **A** The PSA values are real migration; the fitted M is a curve parameter. *`results/net_migration_check.csv`.*
6. **Q** Why is the fitted M negative? *Depth.* **A** Per-person growth in V2 is r(1 - N/K) + M/N. Its slope with N is -r/K - M/N², which is always negative if M >= 0. The census shows per-person growth rising from 3.0% (1970s) to 4.0% (1995-2000), which V2 can reproduce only with M < 0. *Part C.2.4.*
7. **Q** If M is not migration, what are r and M? *Follow-up.* **A** Together they describe the curve; r and M are correlated at -0.998, so only their combination is determined. The model's natural increase (3.1% and 2.6% per person) is 3 to 4 times PSA's (1.06% and 0.64%), offset by the negative M. *Audit D2, D12.*
8. **Q** Did you try fixing M at the observed value? *Checks alternatives.* **A** Yes: with M = +71,383 or +212,394 and r, K refitted, calibration MAPE becomes 3.95% or 9.88% and r goes to about 0 or K to very large values. *Audit D4; `CLAUDE.md` section 9.* *The constant-M form cannot fit the census with real migration.*
9. **Q** Does that make V2 useless? *Judgement.* **A** No: V2 is a good descriptive curve (0.93% validation), but its parameters should not be given demographic meaning, and scenarios that change one parameter must be read as what-ifs. *Parts F, H.*
10. **Q** Why Euler and not RK4 for results? *Method choice.* **A** Euler is the textbook method and is explainable; RK4 is used as a check. With dt = 0.1 the Euler error at 2024 is 0.085% (V2), 12 times smaller than the validation RMSE. *Audit D8.*
11. **Q** How did you choose dt = 0.1? *Numerics.* **A** Planned in advance; convergence test shows error halves with dt (ratio 1.998) and dt = 0.1 is well inside the needed accuracy. *`tests/verify.py:83`, audit D8.*
12. **Q** Do your fitted values depend on Euler? *Subtle.* **A** Slightly: with RK4 or an exact solver, r = 0.08413, K = 24.15 M, M = -158,664, within 0.3% of the official values, far inside the standard errors. *Audit D3.*
13. **Q** How were the parameters estimated? *Calibration.* **A** `scipy.optimize.curve_fit` minimizing the sum of squared errors between the Euler solution and the 8 censuses 1970-2010, with r > 0 and K > 0. *`src/calibration.py:104-115`.*
14. **Q** Is the optimum unique? **A** Yes: five very different starting guesses give the same result. *Audit D3.* *Unique does not mean well-determined (correlations).*
15. **Q** What do the standard errors mean? *Statistics.* **A** Linearized uncertainty from curve_fit, scaled by residual scatter, with 5 degrees of freedom. ±2 SE is about a 90% range for one parameter with the others free. *Audit D14.* *Strong correlations make them unreliable.*
16. **Q** Why 1970-2010 for calibration? **A** Decided before data entry (October 5): enough census points to fit, three later censuses to test. *`CLAUDE.md` sections 3 and 9.* *Results change with the window (Part F.3); the reason for 1970 is not yet confirmed by the group.*
17. **Q** Did validation data influence the fit? *Leakage.* **A** No numerically: only years up to 2010 enter `curve_fit`. *`src/baseline.py:84`.* *Method choices (Option A) were made after seeing 2015-2024 vital statistics.*
18. **Q** Why MAPE and RMSE? **A** RMSE in persons shows the size of errors; MAPE in % compares across years of different size. Census values are never 0, so MAPE is defined. *`src/calibration.py:31-38`.*
19. **Q** Is 0.93% impressive with three test points? *Strictness.* **A** It is much better than V1 and than most simple trends, but a straight line from 2000-2010 gets 1.45%, and nearby calibration windows give 3.3% to 8.0%. *Audit D5, D17.*
20. **Q** V2 has 3 parameters and V1 has 1. Is the comparison fair? **A** Same data, years and metrics; on calibration data alone, AICc does not favor V2 (199.2 vs 194.0), but on unseen years V2 is far better. *Audit D5.*
21. **Q** Why is K the most influential parameter? *RQ2.* **A** Locally, a 1% change in K changes the 2050 value by 0.88%, vs 0.19% for r and 0.10% for M. *Audit D14.* *The ±2 SE swings combine values the census rejects (MAPE 8.5% to 47%), so the swing sizes are not uncertainty ranges.*
22. **Q** What is the uncertainty of the 2050 projection? **A** Drawing r, K, M together from the fitted covariance gives about 16.2 to 23.8 million (95% of draws). *Audit D14 [DIAGNOSTIC].* *Parameter uncertainty only; model-form uncertainty is larger.*
23. **Q** Is the equilibrium stable? *Math.* **A** The upper root N+ is stable (f' = -r√D < 0). With negative M there is also an unstable lower root (2.06 million for the fitted values): below it the population would collapse. *Part C.3.*
24. **Q** Why does RQ3 use observed M with r and K from a fit that had negative M? *Consistency.* **A** It is a what-if of the equation (Option A). The paper must state that these combinations are not fitted to the census and that the fitted model cannot reproduce the census with positive M. *`scripts/rq3_migration.py:11-18`.*
25. **Q** What does "high migration" mean in RQ4? **A** M is raised by the drop between the two observed periods (+141,011), giving M = -18,065: still a curve parameter, not "pre-COVID migration". *`results/rq4_scenarios.csv`.*
26. **Q** Where does the 10% lower r come from? **A** It is a placeholder without a source (rule D5). *`scripts/rq4_forecast.py:40-44`.* *Present it as illustrative.*
27. **Q** Why start projections from the 2024 count, not the model value? **A** So the projection does not carry the model's 2024 error (+0.97%). *`src/baseline.py:173-174`.* *The model's growth at 2024 (265,241/yr) is still 1.5 times the observed 2020-24 growth (177,166/yr).*
28. **Q** How reliable are the PSA birth and death counts? **A** Registered counts by usual residence; not adjusted for under-registration or late registration. Changing the partial-year rule moves the 2015-2020 M from 212,394 to 200,022. *Audit D13.*
29. **Q** Are the 1970-2007 numbers comparable to 2010-2024? **A** Yes: they were summed on 2007 boundaries (no Aurora, no Metro Manila towns, Lucena once). *census notes column.* *2010 Rizal disputed area (18,989) not resolved.*
30. **Q** Can someone else reproduce your results? **A** Yes: `pip install -r requirements.txt`, then `python -m scripts.run_all`; results matched the code exactly in this audit. *Clean install not tested; Python version not documented.*

---

## PART L. Prioritized Findings and Recommendations

No fixes were applied (audit rule). "Affects results" means the numbers or their interpretation.

### CRITICAL

| ID | Description | Evidence | File:line | Why it matters | Recommended action | Affects results? |
|---|---|---|---|---|---|---|
| F-01 | V2 parameters are not separately identifiable and have no demographic meaning; negative M is a structural artifact | corr(r, M) = -0.998; M from -57k to -607k across windows; proof in C.2.4; model natural increase 2.9-4.1x PSA | `src/calibration.py:112-121`; `src/models.py:60-62` | Any sentence like "K is CALABARZON's carrying capacity" or "M is net migration" is unsupported | Present V2 as a descriptive model; report the correlation matrix and window table; explain C.2.4 in Section 6; keep Option A but state this clearly; Option B or a time-varying M as future work | Interpretation of RQ2-RQ4 |
| F-02 | RQ2 one-at-a-time ±2 SE on strongly correlated parameters; tested sets rejected by the data; "about 95%" wrong | calibration MAPE 8.5-47% for the OAT sets; t(5) gives 90% | `scripts/rq2_sensitivity.py:9-13`, `:46-76`, `:150` | RQ2's answer and the tornado chart can be challenged directly | Report local elasticities (K 0.88, r 0.19, M -0.10) as the sensitivity answer; add the joint-uncertainty band; describe ±2 SE bars as what-ifs; fix the 95% wording | RQ2 conclusion and numbers |
| F-03 | RQ3 and RQ4 "high migration" combine r, K fitted with M = -159,076 with observed positive M; "pre-COVID level" label is wrong (M stays -18,065) | profile fit D4; `results/rq4_scenarios.csv` | `scripts/rq3_migration.py:62-79`; `scripts/rq4_forecast.py:14-17`, `:54-77` | Readers will think the model projects real migration | Relabel; state that these are what-ifs of the equation not consistent with the calibration; report the direction (dN*/dM > 0) as a property of the equation | RQ3, RQ4 interpretation |

### HIGH

| ID | Description | Evidence | File:line | Why it matters | Recommended action | Affects results? |
|---|---|---|---|---|---|---|
| F-04 | Validation rests on 3 points, errors partly cancel, 0.93% is window-specific, no benchmark | windows 3.25-8.03%; naive 1.45%; 2020-24 growth 57% too fast | `scripts/rq1_validation.py:72-86` | "V2 is validated" would be overstated | Add the benchmark row, window-robustness table, max error, and growth-per-period comparison to Section 6 | RQ1 interpretation |
| F-05 | At the 2024 jump-off, model growth is 265,241/yr vs observed 177,166/yr | D15 | `src/baseline.py:169-193` | Near-term projections likely high if 2020-24 continues | State as limitation; optionally show a sensitivity starting from observed growth | RQ4 numbers (direction NOT VERIFIED for the future) |
| F-06 | "Lower growth rate" 10% unsourced and not mappable to fertility/mortality | r not a demographic rate | `scripts/rq4_forecast.py:40-44`, `:72-74` | Scenario has no empirical basis | Cite a source or present as illustrative; describe as "r 10% lower" only | RQ4 |
| F-07 | "Birth-death" V1 does not use births or deaths; several documents say it does | `src/calibration.py:69` | `data/README.md:8,90-91`; `docs/LastName_RDA.docx` Step 5; `src/models.py:21-22` | Panel confusion | Say "V1 with a fitted net rate r1 = b - d" everywhere | Documentation |

### MEDIUM

| ID | Description | File:line | Recommended action |
|---|---|---|---|
| F-08 | Standard errors: linearized, 5 dof, correlations ignored in outputs; AICc does not favor V2 on calibration data | `src/calibration.py:117-121` | Report SE with these caveats and the correlation matrix |
| F-09 | Tests never fail the process (exit code 0 on FAIL) | `tests/verify.py:276-295` and the other 3 files | Add a final exit status (for example `sys.exit(1)` if any FAIL) |
| F-10 | Test gaps: RK4 order, `project()`, `solve_at_times`, unstable root, RQ2-RQ4, invalid inputs; RK4 tolerance 0.5% too loose | `tests/verify.py:102-114` | Add tests listed in I.3 |
| F-11 | Unstable lower equilibrium undocumented; `rq3_migration.py:85` crashes if N* is None | `src/exact.py:72-106`; `scripts/rq3_migration.py:78-85` | Document N-; guard None |
| F-12 | Documentation contradictions J1, J2, J5, J6, J8, J9, J10, J11 | Part J | Correct the text |
| F-13 | Net migration depends on rule D1 (6% for 2015-20); registration completeness not documented; "pre-COVID" period includes early 2020 | `src/migration.py:9-14` | State the rule and the alternative value; note limitations |
| F-17 | Reproducibility details: Python version undocumented; `docs/` untracked with the textbook PDF | `README.md:103-111`; `.gitignore` | Document Python 3.13; add `docs/*.pdf` or the PDF to `.gitignore` |
| F-20 | Method choices (fallback, Option A) were made after seeing 2015-24 vital statistics | `CLAUDE.md` section 9 | Disclose in the paper's method section |

### LOW

| ID | Description | File:line | Recommended action |
|---|---|---|---|
| F-14 | Calibration MAPE includes the 1970 point (0 error by construction): 0.94% vs 1.08% without it | `scripts/rq1_validation.py:72-86` | Mention or exclude |
| F-15 | Official fitted values are Euler-specific (differ ≤ 0.3% from exact) | `src/calibration.py:104-106` | One sentence in Section 4 |
| F-16 | 2010 Rizal disputed area unresolved | census notes | Keep the note |
| F-18 | Net migration graph: legend overlaps the fitted-M line; bars drawn at integer years, not census dates | `scripts/net_migration.py:81-96` | Move legend; optional |
| F-19 | `sse()` unused; crude-rate columns unused | `src/calibration.py:26`; vital stats CSV | Keep (explains the objective) or remove |
| F-21 | `project()`/`solve_at_times()` silently accept dates before the start | `src/baseline.py:191`; `src/solvers.py:172-177` | Add a check |

---

## PART M. Overall Readiness Assessment

| Category | Rating | Explanation |
|---|---|---|
| Mathematical correctness | **PASS WITH MINOR ISSUES** | Equations, units, solvers, equilibrium formula all correct; the unstable lower equilibrium is undocumented |
| Data quality | **PASS WITH MINOR ISSUES** | Official, traceable, checked sums, consistent boundaries; vital statistics only 2015-2024 and registration basis partly undocumented |
| Numerical accuracy | **PASS** | dt = 0.1 Euler error ≤ 0.085% (V2) at 2024; converges; RK4 agrees |
| Calibration methodology | **NEEDS IMPROVEMENT** | Correctly implemented and unique, but parameters are not identifiable separately and are window-dependent; negative M structural |
| Validation methodology | **NEEDS IMPROVEMENT** | Correct split, no leakage; only 3 points, no benchmark, window-dependent; must be reported with these caveats |
| Statistical reliability | **NEEDS IMPROVEMENT** | SEs linearized with 5 dof; RQ2 ranges invalid for correlated parameters; "95%" claim wrong |
| Software quality | **PASS WITH MINOR ISSUES** | Clear, modular, explainable; tests do not set exit codes; small gaps |
| Reproducibility | **PASS WITH MINOR ISSUES** | Pinned dependencies, one command, exact reproduction; Python version undocumented; clean install NOT VERIFIED |
| Documentation completeness | **NEEDS IMPROVEMENT** | Several outdated or overstated statements (Part J) |
| Defense readiness | **NEEDS IMPROVEMENT** | The code can be defended; the interpretation of r, K, M, RQ2 and RQ3/RQ4 needs the reframing in Part L before the defense |

**Bottom line.** The project is computationally sound and honest about the negative M, but it currently reads the fitted parameters more literally than the evidence allows. With the rewording and extra tables in Part L (mostly F-01 to F-04), it becomes scientifically defensible: V2 as a well-validated descriptive curve whose parameters are a fitted combination, with clearly labeled what-if scenarios.
