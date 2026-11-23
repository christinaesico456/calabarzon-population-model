"""
rq2_sensitivity.py
RQ2: Which parameter (r, K, M) most affects the projected 2050 population?

Three parts (changed after the technical audit, finding F-02):

1. LOCAL SENSITIVITY (main answer). Elasticity of the 2050 population:
       elasticity = (% change in N2050) / (% change in the parameter)
   for a very small change around the fitted values. Example: elasticity 0.88
   means a 1% larger K gives a 0.88% larger 2050 population.

2. ONE-AT-A-TIME WHAT-IF CASES (kept from the first version, rule D4):
   each parameter at fitted value +/- 2 standard errors, the other two fixed.
   These are ILLUSTRATIVE WHAT-IF CASES, NOT a confidence range: r, K and M
   are strongly correlated (r-M about -0.998), so changing one while holding
   the others fixed gives sets that no longer fit the 1970-2010 census. The
   table shows how badly each set fits (calibration MAPE).

3. JOINT PARAMETER UNCERTAINTY (approximate): r, K and M are drawn together
   from the covariance matrix of the fit (so their correlations are kept) and
   each draw is projected to 2050. This is an APPROXIMATE range: it assumes
   the fit behaves like a straight line near the best values (the usual
   curve_fit assumption), it uses only 8 census points, and it covers
   parameter uncertainty only, not errors in the model's form (for example
   constant M). It is not a prediction interval.

All projections start from the latest census count.

Outputs:
  results/rq2_sensitivity.csv        one-at-a-time what-if table (+ how well each set fits)
  results/rq2_elasticity.csv         local elasticities (main RQ2 answer)
  results/rq2_joint_uncertainty.csv  approximate joint parameter-uncertainty range for 2050
  results/rq2_tornado.png            tornado chart of the what-if cases

Run from the project folder:
  python -m scripts.rq2_sensitivity          real CALABARZON data
  python -m scripts.rq2_sensitivity --test   TEST VALUES files
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from src.models import rate_v2
from src.solvers import solve_at_times
from src.calibration import mape
from src.baseline import (choose_mode, build_baseline, print_baseline, project,
                          CALIBRATION_END_YEAR, DT)
from src.plot_style import COLORS, GRAY, style_axes


TARGET_YEAR = 2050
ELASTICITY_STEP = 0.001   # change each parameter by 0.1% up and down for the elasticity
N_DRAWS = 5000            # number of joint draws for the uncertainty range
SEED = 2026               # fixed random seed, so the range is the same every run

mode = choose_mode()
baseline = build_baseline(mode)
print_baseline(baseline)

baseline_params = {"r": baseline["r"], "K": baseline["K"], "M": baseline["M"]}
N_baseline = project(baseline_params, baseline, [TARGET_YEAR])[0]

# Calibration census, to check how well a parameter set fits 1970 to 2010
census = baseline["census"]
calibration = census[census["year"] <= CALIBRATION_END_YEAR]
t_cal = calibration["t"].to_numpy()
N_cal = calibration["total"].to_numpy()


def calibration_mape(params):
    """MAPE (%) of a parameter set on the calibration census (run from the 1970 count)."""
    return mape(N_cal, solve_at_times(rate_v2, baseline["N0"], params, t_cal, DT))


# ------------------------------------------------------------
# 1. Local sensitivity: elasticity of the 2050 population
# ------------------------------------------------------------
elasticity_rows = []
for name in ["r", "K", "M"]:
    step = ELASTICITY_STEP * abs(baseline_params[name])
    params_up = dict(baseline_params)
    params_up[name] = baseline_params[name] + step
    params_down = dict(baseline_params)
    params_down[name] = baseline_params[name] - step

    N_up = project(params_up, baseline, [TARGET_YEAR])[0]
    N_down = project(params_down, baseline, [TARGET_YEAR])[0]

    # Central difference: slope dN/dp, then scaled to "% change per % change"
    slope = (N_up - N_down) / (2 * step)
    elasticity = slope * baseline_params[name] / N_baseline

    elasticity_rows.append({"parameter": name,
                            "fitted_value": baseline_params[name],
                            f"elasticity_N{TARGET_YEAR}": round(elasticity, 3),
                            "meaning": f"1% larger {name} changes N{TARGET_YEAR} by "
                                       f"{elasticity:+.2f}%"})

elasticities = pd.DataFrame(elasticity_rows)
elasticities["size"] = elasticities[f"elasticity_N{TARGET_YEAR}"].abs()
elasticities = elasticities.sort_values("size", ascending=False).drop(columns="size")

print(f"RQ2 PART 1: LOCAL SENSITIVITY OF THE {TARGET_YEAR} POPULATION (main answer)")
print(f"Baseline {TARGET_YEAR} projection: {N_baseline:,.0f} persons (projection, not prediction)")
print(elasticities[["parameter", f"elasticity_N{TARGET_YEAR}", "meaning"]].to_string(index=False))
print("Note: M is negative, so a 1% larger M (more negative) lowers the projection.")
print("Most influential parameter (largest elasticity):", elasticities.iloc[0]["parameter"])
print()


# ------------------------------------------------------------
# 2. One-at-a-time what-if cases (+/- 2 standard errors, others fixed)
# ------------------------------------------------------------
ranges = []
for name in ["r", "K", "M"]:
    ranges.append({"parameter": name,
                   "low": baseline[name] - 2 * baseline[name + "_se"],
                   "high": baseline[name] + 2 * baseline[name + "_se"],
                   "basis": f"fitted {name} +/- 2 standard errors"})

# r and K must stay positive, otherwise the model has no meaning
for item in ranges:
    if item["parameter"] in ["r", "K"] and item["low"] <= 0:
        raise ValueError(f"Low {item['parameter']} is not positive ({item['low']}): the "
                         f"standard error is too large for the +/- 2 standard error rule. "
                         f"Choose and justify another range.")

rows = []
for item in ranges:
    name = item["parameter"]

    # Copy the baseline, then change only this one parameter
    params_low = dict(baseline_params)
    params_low[name] = item["low"]
    params_high = dict(baseline_params)
    params_high[name] = item["high"]

    N_low = project(params_low, baseline, [TARGET_YEAR])[0]
    N_high = project(params_high, baseline, [TARGET_YEAR])[0]

    change_low = (N_low - N_baseline) / N_baseline * 100
    change_high = (N_high - N_baseline) / N_baseline * 100

    rows.append({
        "parameter": name,
        "low_value": item["low"],
        "baseline_value": baseline_params[name],
        "high_value": item["high"],
        "range_basis": item["basis"],
        f"N{TARGET_YEAR}_low": round(N_low),
        f"N{TARGET_YEAR}_baseline": round(N_baseline),
        f"N{TARGET_YEAR}_high": round(N_high),
        "change_low_pct": round(change_low, 3),
        "change_high_pct": round(change_high, 3),
        "swing_pct": round(abs(change_high - change_low), 3),
        # How well each what-if set reproduces the 1970-2010 census (baseline set: see print)
        "calibration_MAPE_low_set_pct": round(calibration_mape(params_low), 2),
        "calibration_MAPE_high_set_pct": round(calibration_mape(params_high), 2),
        "interpretation": "illustrative what-if (others fixed); not a confidence range",
    })

# Largest swing first (order of the tornado bars)
table = pd.DataFrame(rows).sort_values("swing_pct", ascending=False)


def format_value(name, value):
    """r is a small rate (5 decimals); K and M are persons (whole numbers with commas)."""
    if name == "r":
        return f"{value:.5f}"
    return f"{value:,.0f}"


print(f"RQ2 PART 2: ONE-AT-A-TIME WHAT-IF CASES (+/- 2 standard errors, others fixed)")
print(f"Baseline set fits the calibration census with MAPE {calibration_mape(baseline_params):.2f}%.")
print(f"{'Param':<7}{'Low value':>14}{'High value':>14}{'N low':>14}{'N high':>14}"
      f"{'% low':>9}{'% high':>9}{'Swing %':>9}{'cal MAPE low/high':>20}")
print("-" * 110)
for i in table.index:
    row = table.loc[i]
    low_text = format_value(row["parameter"], row["low_value"])
    high_text = format_value(row["parameter"], row["high_value"])
    fit_text = f"{row['calibration_MAPE_low_set_pct']:.1f}% / {row['calibration_MAPE_high_set_pct']:.1f}%"
    print(f"{row['parameter']:<7}{low_text:>14}{high_text:>14}"
          f"{row[f'N{TARGET_YEAR}_low']:>14,.0f}{row[f'N{TARGET_YEAR}_high']:>14,.0f}"
          f"{row['change_low_pct']:>9.3f}{row['change_high_pct']:>9.3f}{row['swing_pct']:>9.3f}"
          f"{fit_text:>20}")
print("These sets fit the census much worse than the baseline, because r, K and M are correlated.")
print("So the swings are what-if cases, not a confidence range.")
print()


# ------------------------------------------------------------
# 3. Joint parameter uncertainty (approximate, keeps the correlations)
# ------------------------------------------------------------
rng = np.random.default_rng(SEED)
mean = np.array([baseline["r"], baseline["K"], baseline["M"]])
draws = rng.multivariate_normal(mean, baseline["covariance"], size=N_DRAWS)

N_draws = []
rejected = 0
for r_draw, K_draw, M_draw in draws:
    # A draw with r or K not above 0 has no meaning in the model: skip and count it
    if r_draw <= 0 or K_draw <= 0:
        rejected = rejected + 1
        continue
    N_draws.append(project({"r": r_draw, "K": K_draw, "M": M_draw}, baseline, [TARGET_YEAR])[0])
N_draws = np.array(N_draws)

low_2_5, median, high_97_5 = np.percentile(N_draws, [2.5, 50, 97.5])
joint = pd.DataFrame([{
    "target_year": TARGET_YEAR,
    "N_baseline": round(N_baseline),
    "N_2_5_percentile": round(low_2_5),
    "N_median": round(median),
    "N_97_5_percentile": round(high_97_5),
    "draws_used": len(N_draws),
    "draws_rejected_r_or_K_not_positive": rejected,
    "seed": SEED,
    "method": "r, K, M drawn together from the curve_fit covariance (correlations kept); "
              "approximate (linear approximation near the best fit, 8 census points); "
              "parameter uncertainty only, not model-form uncertainty; not a prediction interval",
}])

print(f"RQ2 PART 3: APPROXIMATE JOINT PARAMETER UNCERTAINTY OF N{TARGET_YEAR}")
print(f"{len(N_draws):,} draws used ({rejected} rejected because r or K was not positive), seed {SEED}")
print(f"2.5% to 97.5% of draws: {low_2_5:,.0f} to {high_97_5:,.0f} persons (median {median:,.0f})")
print("Approximate: linear approximation, parameter uncertainty only, not a prediction interval.")
print()

os.makedirs("results", exist_ok=True)
table.to_csv("results/" + mode["prefix"] + "rq2_sensitivity.csv", index=False)
elasticities.to_csv("results/" + mode["prefix"] + "rq2_elasticity.csv", index=False)
joint.to_csv("results/" + mode["prefix"] + "rq2_joint_uncertainty.csv", index=False)
print("Tables saved to results/" + mode["prefix"] + "rq2_sensitivity.csv, rq2_elasticity.csv, "
      "rq2_joint_uncertainty.csv")


# ------------------------------------------------------------
# Tornado chart of the what-if cases: largest swing at the top
# ------------------------------------------------------------
fig, ax = plt.subplots(figsize=(9, 4.5))

# barh draws from the bottom up, so reverse the order to put the largest on top
tornado = table.iloc[::-1].reset_index(drop=True)
for i in tornado.index:
    row = tornado.loc[i]
    ax.barh(i, row["change_low_pct"], color=COLORS[0], height=0.5,
            label="Low value" if i == 0 else None)
    ax.barh(i, row["change_high_pct"], color=COLORS[1], height=0.5,
            label="High value" if i == 0 else None)

ax.set_yticks(range(len(tornado)))
ax.set_yticklabels([f"{p}\n({b})" for p, b in zip(tornado["parameter"], tornado["range_basis"])],
                   fontsize=8)
ax.axvline(0, color=GRAY, linewidth=1)
ax.set_xlabel(f"Change in projected {TARGET_YEAR} population from baseline (%)")
# suptitle centers the title on the whole figure, so the long
# parameter labels on the left do not push it off the right edge
fig.suptitle(mode["label"] + f"RQ2: What-if cases for the projected {TARGET_YEAR} population "
             f"(one parameter at a time, others fixed)\nPurpose: illustrate each parameter's effect; "
             f"not a confidence range (r, K, M are correlated)", fontsize=10.5)
ax.legend(loc="lower right", frameon=False)
style_axes(ax)
fig.tight_layout()

graph_path = "results/" + mode["prefix"] + "rq2_tornado.png"
fig.savefig(graph_path, dpi=150)
print("Graph saved to", graph_path)
