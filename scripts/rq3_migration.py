"""
rq3_migration.py
RQ3: How does net migration affect long-term population and equilibrium?

Method: keep the calibrated r and K, and run V2 with several values of M.
Each run starts from the latest census count. The M values are:
  - the fitted M (the model baseline; a fitting number, see Option A)
  - 0 (no migration)
  - the observed M of the latest census period and of the period with the
    highest M (balancing equation, PSA data): 2020-2024 and 2015-2020
Option A (chosen October 13, 2026): r and K come from the census fit; the observed M
values are real-data migration levels put on top of them ("what if").

IMPORTANT (technical audit, finding F-03): r and K were fitted TOGETHER with
M = -159,076, and the 1970-2010 census cannot be fitted with a positive constant
M. So the M = 0 and observed-M cases are HYPOTHETICAL WHAT-IF runs of the
equation, not calibrated migration forecasts. What they show reliably is a
property of the equation: a larger M gives a higher equilibrium.

For each M, the equilibrium is N* = (K/2) [1 + sqrt(1 + 4M/(rK))]
(the population where growth stops, dN/dt = 0).

The long runs (to 2200) show where the population levels off. They are
NOT forecasts: they show what the equation does if r, K, and M stay fixed.

Outputs:
  results/rq3_migration_equilibrium.csv   M vs equilibrium table
  results/rq3_migration.png               trajectories for each M

Run from the project folder:
  python -m scripts.rq3_migration          real CALABARZON data
  python -m scripts.rq3_migration --test   TEST VALUES files
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from src.exact import equilibrium_v2, equilibrium_v2_lower
from src.baseline import choose_mode, build_baseline, print_baseline, project, observed_migration
from src.plot_style import COLORS, DARK, GRAY, style_axes


END_YEAR = 2200       # long enough to see the population level off

mode = choose_mode()
baseline = build_baseline(mode)
print_baseline(baseline)


# ------------------------------------------------------------
# M values: fitted M, no migration, and each observed period
# ------------------------------------------------------------
observed = observed_migration(mode, baseline)


def period_name(i):
    """Census period of row i of the observed table, e.g. '2015-2020'."""
    return f"{int(observed.loc[i, 'start_year'])}-{int(observed.loc[i, 'end_year'])}"


# The latest observed period, and the period with the highest M
latest = observed.index[-1]
highest = observed["M_per_year"].idxmax()

M_values = [baseline["M"], 0, observed.loc[latest, "M_per_year"]]
M_labels = ["fitted M (model baseline)", "what-if: M = 0",
            f"what-if: observed {period_name(latest)} M (PSA)"]

if highest != latest:
    M_values.append(observed.loc[highest, "M_per_year"])
    M_labels.append(f"what-if: observed {period_name(highest)} M (PSA)")


# ------------------------------------------------------------
# Equilibrium and long-term population for each M
# ------------------------------------------------------------
rows = []
for i in range(len(M_values)):
    M = M_values[i]
    params = {"r": baseline["r"], "K": baseline["K"], "M": M}
    N_star = equilibrium_v2(params)          # stable: where the population settles
    N_low = equilibrium_v2_lower(params)     # unstable threshold, only when M < 0
    N_2050, N_2100 = project(params, baseline, [2050, 2100])

    # No equilibrium at all if M < -rK/4 (collapse): write an empty cell, do not crash
    if N_star is None:
        print(f"Note: {M_labels[i]}: M < -rK/4, so there is no equilibrium (collapse).")

    rows.append({
        "case": M_labels[i],
        "M_per_year": round(M),
        "equilibrium_N_star": round(N_star) if N_star is not None else None,
        "N_star_minus_K": round(N_star - baseline["K"]) if N_star is not None else None,
        "unstable_lower_N": round(N_low) if N_low is not None else None,
        "N_2050": round(N_2050),
        "N_2100": round(N_2100),
    })

table = pd.DataFrame(rows)

# "Int64" keeps whole numbers and allows empty cells (otherwise pandas would
# turn the column into decimals like 2061265.0 when one cell is empty)
for column in ["equilibrium_N_star", "N_star_minus_K", "unstable_lower_N"]:
    table[column] = table[column].astype("Int64")


def show(value):
    """Whole number with commas, or 'none' for an empty cell."""
    if pd.isna(value):
        return "none"
    return f"{value:,}"


print("RQ3: NET MIGRATION VS EQUILIBRIUM (r and K fixed at calibrated values)")
print(f"K = {baseline['K']:,.0f} persons. With M = 0 the equilibrium is K; "
      f"with M > 0 it is above K, with M < 0 below K.")
print("Lower N = unstable equilibrium (only when M < 0): a population below it keeps declining")
print("(0 is not an equilibrium; the solvers stop values at 0 as a numerical boundary).")
print()
print(f"{'Case':<44}{'M per year':>12}{'N*':>13}{'N* - K':>13}{'Lower N':>12}"
      f"{'N in 2050':>13}{'N in 2100':>13}")
print("-" * 120)
for i in table.index:
    row = table.loc[i]
    print(f"{row['case']:<44}{row['M_per_year']:>12,}{show(row['equilibrium_N_star']):>13}"
          f"{show(row['N_star_minus_K']):>13}{show(row['unstable_lower_N']):>12}"
          f"{row['N_2050']:>13,}{row['N_2100']:>13,}")
print()

os.makedirs("results", exist_ok=True)
table_path = "results/" + mode["prefix"] + "rq3_migration_equilibrium.csv"
table.to_csv(table_path, index=False)
print("Table saved to", table_path)


# ------------------------------------------------------------
# Graph: one trajectory per M, with its equilibrium as a dashed line
# ------------------------------------------------------------
census = baseline["census"]
years = np.linspace(baseline["latest_decimal_year"], END_YEAR, 400)

fig, ax = plt.subplots(figsize=(9.5, 5.5))

for i in range(len(M_values)):
    params = {"r": baseline["r"], "K": baseline["K"], "M": M_values[i]}
    N = project(params, baseline, years)
    N_star = equilibrium_v2(params)

    ax.plot(years, N / 1e6, color=COLORS[i], linewidth=2,
            label=f"M = {M_values[i]:,.0f} per year, {M_labels[i]}")
    if N_star is not None:   # no dashed line when there is no equilibrium
        ax.hlines(N_star / 1e6, years[0], END_YEAR, color=COLORS[i], linewidth=1, linestyle="--")
        ax.text(END_YEAR + 2, N_star / 1e6, f"N* = {N_star / 1e6:.2f} M",
                va="center", fontsize=8, color=GRAY)

ax.plot(census["decimal_year"], census["total"] / 1e6, "o", color=DARK, label="Census")

ax.set_xlim(census["decimal_year"].iloc[0] - 2, END_YEAR + 25)
ax.set_xlabel("Year")
ax.set_ylabel("Population, N (millions of persons)")
ax.set_title(mode["label"] + "RQ3: Effect of net migration M on V2 (r and K fixed; what-if runs)\n"
             "Purpose: each run levels off at its equilibrium N* (dashed); "
             "long-term behavior, not a forecast", fontsize=11)
ax.legend(loc="lower right", frameon=False, fontsize=9)
style_axes(ax)
fig.tight_layout()

graph_path = "results/" + mode["prefix"] + "rq3_migration.png"
fig.savefig(graph_path, dpi=150)
print("Graph saved to", graph_path)
