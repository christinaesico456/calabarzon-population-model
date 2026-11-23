"""
rq1_robustness.py
How much can we trust the RQ1 validation result? (audit findings F-04 and F-05)

Three checks, all using only census data and the same calibration code:

1. Calibration window: fit V2 on different groups of census years and test
   each fit on ALL census years after its window. If the validation error
   changes a lot, the RQ1 result depends on the chosen window.
2. Benchmarks: compare V2 (fitted 1970 to 2010) with simple straight-line
   trends on the same validation years (2015, 2020, 2024).
3. Growth: compare how fast the census grew in each period with how fast V2
   grew, and the model's growth rate at the 2024 census (where the
   projections start) with the observed 2020 to 2024 growth.

Nothing here changes the baseline model: the official calibration is still
1970 to 2010. Validation years are never used to fit.

Outputs:
  results/rq1_robustness.csv     one row per calibration window
  results/rq1_benchmark.csv      V2, V1 and straight-line trends on 2015, 2020, 2024
  results/rq1_growth_check.csv   growth per census period, observed vs V2
  results/rq1_growth_check.png   graph of the growth check

Run from the project folder:
  python -m scripts.rq1_robustness          real CALABARZON data
  python -m scripts.rq1_robustness --test   TEST VALUES files
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from src.models import rate_v1, rate_v2
from src.solvers import solve_at_times
from src.calibration import calibrate_v2, mape
from src.baseline import choose_mode, build_baseline, print_baseline, CALIBRATION_END_YEAR, DT
from src.plot_style import COLORS, GRAY, style_axes


# Calibration windows (first census year, last census year)
WINDOWS = [(1970, 2010), (1970, 2007), (1975, 2010), (1980, 2010), (1990, 2010), (1970, 2000)]


def max_ape(observed, simulated):
    """Largest absolute percentage error (%), the worst single year."""
    return np.max(np.abs((simulated - observed) / observed)) * 100


mode = choose_mode()
baseline = build_baseline(mode)
print_baseline(baseline)
census = baseline["census"]


# ------------------------------------------------------------
# 1. Calibration-window robustness
# ------------------------------------------------------------
window_rows = []
for first, last in WINDOWS:
    window = census[(census["year"] >= first) & (census["year"] <= last)]
    later = census[census["year"] > last]          # every census after the window

    # The run starts at the first census of the window (t = 0 there)
    t0 = window["t"].iloc[0]
    t_fit = (window["t"] - t0).to_numpy()
    N_fit = window["total"].to_numpy()
    N_start = N_fit[0]

    # Same starting-guess rule as build_baseline
    r_guess = np.log(N_fit[-1] / N_fit[0]) / t_fit[-1]
    K_guess = 2 * N_fit.max()

    row = {"window": f"{first}-{last}", "n_fit_years": len(window),
           "test_years": " ".join(str(y) for y in later["year"]), "n_test_years": len(later)}
    try:
        fit = calibrate_v2(t_fit, N_fit, N_start, DT, r_guess, K_guess, 0)
        params = {"r": fit["r"], "K": fit["K"], "M": fit["M"]}
        N_test = solve_at_times(rate_v2, N_start, params, (later["t"] - t0).to_numpy(), DT)
        observed = later["total"].to_numpy()
        row.update({"r": fit["r"], "K": fit["K"], "M": fit["M"],
                    "r_se": fit["r_se"], "K_se": fit["K_se"], "M_se": fit["M_se"],
                    "test_MAPE_pct": round(mape(observed, N_test), 2),
                    "test_max_APE_pct": round(max_ape(observed, N_test), 2),
                    "note": ""})
        # A carrying capacity far above any census means the fit found no limit
        if fit["K"] > 100 * census["total"].max():
            row["note"] = "K has no upper limit in this window (fit behaves like V1)"
    except RuntimeError as error:
        row["note"] = f"curve_fit did not converge: {error}"
    window_rows.append(row)

windows = pd.DataFrame(window_rows)

print("RQ1 ROBUSTNESS 1: CALIBRATION WINDOW (V2 refitted on each window, tested on all later censuses)")
print(f"{'Window':<11}{'n fit':>6}{'r':>9}{'K (millions)':>14}{'M per year':>12}"
      f"{'test MAPE':>11}{'max APE':>9}  test years")
print("-" * 100)
for i in windows.index:
    row = windows.loc[i]
    if pd.isna(row.get("r")):
        print(f"{row['window']:<11}{row['n_fit_years']:>6}  {row['note']}")
        continue
    print(f"{row['window']:<11}{row['n_fit_years']:>6}{row['r']:>9.4f}{row['K'] / 1e6:>14,.2f}"
          f"{row['M']:>12,.0f}{row['test_MAPE_pct']:>10.2f}%{row['test_max_APE_pct']:>8.2f}%  "
          f"{row['test_years']}  {row['note']}")
print()


# ------------------------------------------------------------
# 2. Benchmarks on the official validation years
# ------------------------------------------------------------
calibration = census[census["year"] <= CALIBRATION_END_YEAR]
validation = census[census["year"] > CALIBRATION_END_YEAR]
t_val = validation["t"].to_numpy()
N_val = validation["total"].to_numpy()

params_v2 = {"r": baseline["r"], "K": baseline["K"], "M": baseline["M"]}
predictions = {
    "V2 logistic + migration (r, K, M fitted 1970-2010)":
        solve_at_times(rate_v2, baseline["N0"], params_v2, t_val, DT),
    "V1 exponential (r1 = b - d fitted 1970-2010)":
        solve_at_times(rate_v1, baseline["N0"], {"b": baseline["r_v1"], "d": 0}, t_val, DT),
}

def straight_line(year_a, year_b):
    """Straight line through two census points, extended to the validation dates."""
    a = calibration[calibration["year"] == year_a].iloc[0]
    b = calibration[calibration["year"] == year_b].iloc[0]
    slope = (b["total"] - a["total"]) / (b["t"] - a["t"])   # persons per year
    return b["total"] + slope * (t_val - b["t"])


# Recent linear trends: last two calibration censuses, and the last decade
last_year = calibration["year"].iloc[-1]
before_last = calibration["year"].iloc[-2]
predictions[f"Straight line through {before_last} and {last_year} censuses"] = \
    straight_line(before_last, last_year)
if (last_year - 10) in calibration["year"].values:
    predictions[f"Straight line through {last_year - 10} and {last_year} censuses (decade trend)"] = \
        straight_line(last_year - 10, last_year)

# Least-squares straight line through all calibration censuses
line = np.polyfit(calibration["t"], calibration["total"], 1)
predictions["Least-squares straight line, 1970-2010 censuses"] = np.polyval(line, t_val)

benchmark_rows = []
for name, N_pred in predictions.items():
    row = {"model": name, "n_validation_years": len(N_val),
           "MAPE_pct": round(mape(N_val, N_pred), 2),
           "max_APE_pct": round(max_ape(N_val, N_pred), 2)}
    for year, value in zip(validation["year"], N_pred):
        row[f"N_{year}"] = round(value)
    benchmark_rows.append(row)
benchmarks = pd.DataFrame(benchmark_rows)

print(f"RQ1 ROBUSTNESS 2: BENCHMARKS on {len(N_val)} validation censuses "
      f"({', '.join(str(y) for y in validation['year'])})")
print(benchmarks[["model", "MAPE_pct", "max_APE_pct"]].to_string(index=False))
print()


# ------------------------------------------------------------
# 3. Growth check: observed vs V2, per census period
# ------------------------------------------------------------
t_all = census["t"].to_numpy()
N_obs = census["total"].to_numpy()
N_v2 = solve_at_times(rate_v2, baseline["N0"], params_v2, t_all, DT)

growth_rows = []
for i in range(len(census) - 1):
    years = t_all[i + 1] - t_all[i]
    observed_growth = (N_obs[i + 1] - N_obs[i]) / years
    model_growth = (N_v2[i + 1] - N_v2[i]) / years
    growth_rows.append({
        "period": f"{census['year'].iloc[i]}-{census['year'].iloc[i + 1]}",
        "length_years": round(years, 3),
        "observed_growth_per_year": round(observed_growth),
        "V2_growth_per_year": round(model_growth),
        "V2_over_observed": round(model_growth / observed_growth, 2),
        "observed_growth_per_person_pct": round(np.log(N_obs[i + 1] / N_obs[i]) / years * 100, 2),
    })
growth = pd.DataFrame(growth_rows)

# Model growth rate at the jump-off point (the latest census count)
jump_off_rate = rate_v2(baseline["latest_N"], params_v2)
last_observed = growth["observed_growth_per_year"].iloc[-1]

print("RQ1 ROBUSTNESS 3: GROWTH PER CENSUS PERIOD (persons per year)")
print(growth.to_string(index=False))
print()
print(f"At the {baseline['latest_year']} census (where projections start), V2 grows by "
      f"{jump_off_rate:,.0f} persons per year;")
print(f"the census grew by {last_observed:,.0f} per year in {growth['period'].iloc[-1]} "
      f"(V2 / observed = {jump_off_rate / last_observed:.2f}).")
print("So the first years of every projection start with faster growth than the latest observed growth.")
print()

os.makedirs("results", exist_ok=True)
windows.to_csv("results/" + mode["prefix"] + "rq1_robustness.csv", index=False)
benchmarks.to_csv("results/" + mode["prefix"] + "rq1_benchmark.csv", index=False)
# Add the jump-off comparison as the last row of the growth table
jump_row = pd.DataFrame([{"period": f"V2 rate at the {baseline['latest_year']} census (jump-off)",
                          "length_years": None, "observed_growth_per_year": last_observed,
                          "V2_growth_per_year": round(jump_off_rate),
                          "V2_over_observed": round(jump_off_rate / last_observed, 2),
                          "observed_growth_per_person_pct": None}])
pd.concat([growth, jump_row], ignore_index=True).to_csv(
    "results/" + mode["prefix"] + "rq1_growth_check.csv", index=False)
print("Tables saved to results/" + mode["prefix"] + "rq1_robustness.csv, rq1_benchmark.csv, rq1_growth_check.csv")


# ------------------------------------------------------------
# Graph: growth per census period, observed vs V2
# ------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 5))
x = np.arange(len(growth))
ax.bar(x - 0.2, growth["observed_growth_per_year"] / 1000, width=0.4, color=COLORS[0],
       label="Census (observed)")
ax.bar(x + 0.2, growth["V2_growth_per_year"] / 1000, width=0.4, color=COLORS[1],
       label="V2 (fitted 1970-2010)")
# 15% headroom above the tallest bar, so the label does not cover a bar
tallest = max(growth["observed_growth_per_year"].max(), growth["V2_growth_per_year"].max()) / 1000
ax.set_ylim(0, tallest * 1.15)
ax.axvline(len(calibration) - 1.5, color=GRAY, linewidth=1, linestyle="--")
ax.text(len(calibration) - 1.4, ax.get_ylim()[1] * 0.97, "validation periods", va="top",
        fontsize=9, color=GRAY)
ax.set_xticks(x)
ax.set_xticklabels(growth["period"], rotation=30, ha="right", fontsize=9)
ax.set_xlabel("Census period")
ax.set_ylabel("Growth (thousands of persons per year)")
ax.set_title(mode["label"] + "RQ1 robustness: population growth per census period, census vs V2\n"
             "Purpose: does V2 follow how fast the population grew, especially after 2010?",
             fontsize=11)
ax.legend(loc="upper left", frameon=False)
style_axes(ax)
fig.tight_layout()

graph_path = "results/" + mode["prefix"] + "rq1_growth_check.png"
fig.savefig(graph_path, dpi=150)
print("Graph saved to", graph_path)
