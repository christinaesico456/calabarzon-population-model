"""
rq5_census_vs_psa.py
RQ5: How do projections from V2-census and V2-PSA compare?

The same V2 equation, dN/dt = r N (1 - N/K) + M, with two independent sets
of parameters:

  V2-census : r, K, M fitted to the 1970-2010 census (calibrate_v2).
              Fits the census well, but r, K, M are linked descriptive values
              (the fitted M is negative).
  V2-PSA    : r and K from OBSERVED natural increase (PSA births and deaths,
              parameters_from_vital_stats), and M from OBSERVED net migration
              (balancing equation). Every parameter has a real meaning.
              Main case: M of the latest census period (2020-2024).
              Second case: M of the period with the highest M (2015-2020).

Both are projected from the latest census count, like RQ2 to RQ4.
These are PROJECTIONS UNDER STATED ASSUMPTIONS, not predictions.

Limits of V2-PSA: r and K come from only the periods with births and deaths
(2015-2020 and 2020-2024), the 2020-2024 period includes the COVID-19 death
spike, and registered counts are not adjusted for missed registrations. It
cannot be tested on separate census years, because it already uses the
2015-2024 data.

Outputs:
  results/rq5_parameters.csv        r, K, M, equilibrium and source of each case
  results/rq5_projections.csv       2030, 2040, 2050 for each case
  results/rq5_natural_increase.csv  observed natural increase per person per period (the V2-PSA points)
  results/rq5_census_vs_psa.png     projections (left) and natural increase per person (right)

Run from the project folder:
  python -m scripts.rq5_census_vs_psa          real CALABARZON data
  python -m scripts.rq5_census_vs_psa --test   TEST VALUES files
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from src.calibration import parameters_from_vital_stats
from src.exact import equilibrium_v2
from src.baseline import choose_mode, build_baseline, print_baseline, project, observed_migration
from src.plot_style import COLORS, DARK, GRAY, style_axes


PROJECTION_YEARS = [2030, 2040, 2050]

mode = choose_mode()
baseline = build_baseline(mode)
print_baseline(baseline)
census = baseline["census"]


# ------------------------------------------------------------
# The two sets of parameters
# ------------------------------------------------------------
observed = observed_migration(mode, baseline)
psa = parameters_from_vital_stats(observed, census)


def period_name(i):
    """Census period of row i of the observed table, e.g. '2015-2020'."""
    return f"{int(observed.loc[i, 'start_year'])}-{int(observed.loc[i, 'end_year'])}"


latest = observed.index[-1]                    # latest census period
highest = observed["M_per_year"].idxmax()      # period with the highest observed M

cases = [
    {"case": "V2-census",
     "source": "r, K, M fitted to the 1970-2010 census",
     "params": {"r": baseline["r"], "K": baseline["K"], "M": baseline["M"]}},
    {"case": "V2-PSA (main)",
     "source": f"r, K from PSA births and deaths; M observed {period_name(latest)}",
     "params": {"r": psa["r"], "K": psa["K"], "M": observed.loc[latest, "M_per_year"]}},
]
if highest != latest:
    cases.append({"case": "V2-PSA (higher M)",
                  "source": f"r, K from PSA births and deaths; M observed {period_name(highest)}",
                  "params": {"r": psa["r"], "K": psa["K"], "M": observed.loc[highest, "M_per_year"]}})


# ------------------------------------------------------------
# Equilibrium and projections for each case
# ------------------------------------------------------------
parameter_rows = []
projection_rows = []
for case in cases:
    p = case["params"]
    N_star = equilibrium_v2(p)
    N = project(p, baseline, PROJECTION_YEARS)

    parameter_rows.append({"case": case["case"], "r": p["r"], "K": p["K"], "M": p["M"],
                           "equilibrium_N_star": round(N_star) if N_star is not None else None,
                           "source": case["source"]})
    row = {"case": case["case"]}
    for i in range(len(PROJECTION_YEARS)):
        row[f"N_{PROJECTION_YEARS[i]}"] = round(N[i])
    projection_rows.append(row)

parameters = pd.DataFrame(parameter_rows)
projections = pd.DataFrame(projection_rows)

# Difference from V2-census in the last projection year
last = f"N_{PROJECTION_YEARS[-1]}"
census_last = projections.loc[0, last]
projections[f"vs_V2_census_{PROJECTION_YEARS[-1]}_pct"] = np.round(
    (projections[last] - census_last) / census_last * 100, 2)

print("RQ5: V2-CENSUS VS V2-PSA (same equation, two independent sets of parameters)")
print()
print("Observed natural increase per person (PSA births minus deaths):")
for i in range(len(psa["g"])):
    print(f"  {period_name(observed.index[i])}: average N {psa['N_avg'][i]:,.0f}, "
          f"{psa['g'][i] * 100:.3f}% per year")
print(f"  -> straight line g = r - (r/K) N gives r = {psa['r']:.5f} per year, K = {psa['K']:,.0f}")
print()
print(f"{'Case':<20}{'r':>9}{'K':>14}{'M':>11}{'N*':>14}   source")
print("-" * 110)
for i in parameters.index:
    row = parameters.loc[i]
    n_star = f"{row['equilibrium_N_star']:,.0f}" if pd.notna(row["equilibrium_N_star"]) else "none"
    print(f"{row['case']:<20}{row['r']:>9.5f}{row['K']:>14,.0f}{row['M']:>11,.0f}{n_star:>14}   {row['source']}")
print()
print(f"Projections from the {baseline['latest_year']} census ({baseline['latest_N']:,.0f}), "
      f"projections under stated assumptions, not predictions:")
print(projections.to_string(index=False))
print()

# The observed points that give V2-PSA's r and K
natural_increase = pd.DataFrame({
    "period": [period_name(i) for i in observed.index],
    "average_population": np.round(psa["N_avg"]).astype(int),
    "natural_increase_per_person_pct": np.round(psa["g"] * 100, 3),
})

os.makedirs("results", exist_ok=True)
parameters.to_csv("results/" + mode["prefix"] + "rq5_parameters.csv", index=False)
projections.to_csv("results/" + mode["prefix"] + "rq5_projections.csv", index=False)
natural_increase.to_csv("results/" + mode["prefix"] + "rq5_natural_increase.csv", index=False)
print("Tables saved to results/" + mode["prefix"] + "rq5_parameters.csv, rq5_projections.csv "
      "and rq5_natural_increase.csv")


# ------------------------------------------------------------
# Graph: projections (left) and why the two disagree (right)
# ------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5))

# Left: census points and the projection of each case
ax1.plot(census["decimal_year"], census["total"] / 1e6, "o", color=DARK, label="Census")
years = np.linspace(baseline["latest_decimal_year"], PROJECTION_YEARS[-1], 200)
for i in range(len(cases)):
    N = project(cases[i]["params"], baseline, years)
    ax1.plot(years, N / 1e6, color=COLORS[i], linewidth=2, label=cases[i]["case"])
ax1.axvline(baseline["latest_decimal_year"], color=GRAY, linewidth=1, linestyle="--")
ax1.set_xlim(census["decimal_year"].iloc[0] - 2, PROJECTION_YEARS[-1] + 2)
ax1.set_xlabel("Year")
ax1.set_ylabel("Population, N (millions of persons)")
ax1.set_title("Projections from the latest census\n(projections, not predictions)", fontsize=10.5)
ax1.legend(loc="upper left", frameon=False, fontsize=9)
style_axes(ax1)

# Right: natural increase per person g = r (1 - N/K) against N
N_line = np.linspace(min(psa["N_avg"].min(), 12e6), max(psa["K"], 20e6), 100)
ax2.plot(N_line / 1e6, baseline["r"] * (1 - N_line / baseline["K"]) * 100, color=COLORS[0], linewidth=2,
         label="V2-census: r (1 - N/K)")
ax2.plot(N_line / 1e6, psa["r"] * (1 - N_line / psa["K"]) * 100, color=COLORS[1], linewidth=2,
         label="V2-PSA: straight line through the PSA points")
ax2.plot(psa["N_avg"] / 1e6, psa["g"] * 100, "o", color=DARK, markersize=8,
         label="PSA births minus deaths (per period)")
ax2.axhline(0, color=GRAY, linewidth=1)
ax2.set_xlabel("Population, N (millions of persons)")
ax2.set_ylabel("Natural increase per person (% per year)")
ax2.set_title("Why the two differ: natural increase per person\n"
              "(V2-census is far above the PSA records)", fontsize=10.5)
ax2.legend(loc="upper right", frameon=False, fontsize=9)
style_axes(ax2)

fig.suptitle(mode["label"] + "RQ5: V2-census vs V2-PSA (same equation, two independent sets of parameters)",
             fontsize=12)
fig.tight_layout()

graph_path = "results/" + mode["prefix"] + "rq5_census_vs_psa.png"
fig.savefig(graph_path, dpi=150)
print("Graph saved to", graph_path)
