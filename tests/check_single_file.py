"""
check_single_file.py
Checks that calabarzon_model.py (the single-file version for the
paper and the .py submission) gives the SAME numbers as the full
project (src/ and scripts/). Uses the real data files, because
the point is that both versions agree on the real results.

Run from the project folder:  python -m tests.check_single_file
"""

import contextlib
import io
import sys

import numpy as np

import calabarzon_model as single
from src.models import rate_v1, rate_v2
from src.solvers import solve_at_times
from src.calibration import mape, parameters_from_vital_stats
from src.exact import equilibrium_v2
from src.baseline import build_baseline, observed_migration, project, DT


TOLERANCE = 1e-9   # largest allowed relative difference (same math, same steps)


def pass_or_fail(condition):
    """Turn True/False into the text PASS/FAIL for the table."""
    if condition:
        return "PASS"
    else:
        return "FAIL"


def worst_difference(a, b):
    """Largest relative difference between two lists of numbers."""
    a = np.array(a, dtype=float)
    b = np.array(b, dtype=float)
    return np.max(np.abs(a - b) / np.abs(b))


# Full project
mode = {"census": "data/calabarzon_census.csv", "vital": "data/calabarzon_vital_stats.csv"}
with contextlib.redirect_stdout(io.StringIO()):          # hide the "period skipped" notes
    baseline = build_baseline(mode)
    observed = observed_migration(mode, baseline)
psa = parameters_from_vital_stats(observed, baseline["census"])
full_census = {"r": baseline["r"], "K": baseline["K"], "M": baseline["M"]}
full_psa = {"r": psa["r"], "K": psa["K"], "M": observed["M_per_year"].iloc[-1]}

# Single file
res = single.run()
one_census = res["cases"]["V2-census"]
one_psa = res["cases"]["V2-PSA"]

rows = []

# Check 1: fitted values of V1 and V2-census
diff = worst_difference([res["r1"], one_census["r"], one_census["K"], one_census["M"]],
                        [baseline["r_v1"], full_census["r"], full_census["K"], full_census["M"]])
rows.append(["Same fitted r1, r, K, M", "within 1e-9", f"{diff:.1e}", pass_or_fail(diff < TOLERANCE)])

# Check 2: simulated population at every census date (V1 and V2)
census = baseline["census"]
t = census["t"].to_numpy()
full_v1 = solve_at_times(rate_v1, baseline["N0"], {"b": baseline["r_v1"], "d": 0}, t, DT)
full_v2 = solve_at_times(rate_v2, baseline["N0"], full_census, t, DT)
diff = worst_difference(np.concatenate([res["sim_v1"], res["sim_v2"]]), np.concatenate([full_v1, full_v2]))
rows.append(["Same V1, V2 at census dates", "within 1e-9", f"{diff:.1e}", pass_or_fail(diff < TOLERANCE)])

# Check 3: validation MAPE
test = (census["year"] > 2010).to_numpy()
observed_N = census["total"].to_numpy()
one_mape = [mape(observed_N[test], res["sim_v1"][test]), mape(observed_N[test], res["sim_v2"][test])]
full_mape = [mape(observed_N[test], full_v1[test]), mape(observed_N[test], full_v2[test])]
diff = worst_difference(one_mape, full_mape)
rows.append(["Same validation MAPE", "within 1e-9", f"{one_mape[1]:.2f}% / {one_mape[0]:.2f}%",
             pass_or_fail(diff < TOLERANCE)])

# Check 4: V2-PSA values (r, K from births and deaths, observed M)
diff = worst_difference([one_psa["r"], one_psa["K"], one_psa["M"]],
                        [full_psa["r"], full_psa["K"], full_psa["M"]])
rows.append(["Same V2-PSA r, K, M", "within 1e-9", f"{diff:.1e}", pass_or_fail(diff < TOLERANCE)])

# Check 5: projections 2030, 2040, 2050 for both set-ups
full_proj = np.concatenate([project(full_census, baseline, single.YEARS),
                            project(full_psa, baseline, single.YEARS)])
one_proj = np.concatenate([res["proj"]["V2-census"], res["proj"]["V2-PSA"]])
diff = worst_difference(one_proj, full_proj)
rows.append(["Same 2030-2050 projections", "within 1e-9", f"{diff:.1e}", pass_or_fail(diff < TOLERANCE)])

# Check 6: equilibrium of both set-ups
diff = worst_difference([single.equilibrium(one_census), single.equilibrium(one_psa)],
                        [equilibrium_v2(full_census), equilibrium_v2(full_psa)])
rows.append(["Same equilibrium N*", "within 1e-9", f"{diff:.1e}", pass_or_fail(diff < TOLERANCE)])


print("SINGLE-FILE CHECKS (calabarzon_model.py vs the full project, real data)")
print()
print(f"{'Check':<32}{'Expected Result':<18}{'Actual Result':<22}{'Status'}")
print("-" * 78)
for row in rows:
    print(f"{row[0]:<32}{row[1]:<18}{row[2]:<22}{row[3]}")

# Exit code 1 if any check failed (0 = all passed), so a failure cannot go unnoticed
if any(row[-1] == "FAIL" for row in rows):
    sys.exit(1)
