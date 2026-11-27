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
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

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

# Checks 7 to 9 compare with the CSV files saved by the full project's scripts
# (scripts/rq2_sensitivity.py, rq3_migration.py, rq4_forecast.py), at the
# precision those files store: 3 decimals for elasticities, whole persons otherwise.

# Check 7: RQ2 elasticities of the 2050 population
csv_elas = pd.read_csv("results/rq2_elasticity.csv").set_index("parameter")["elasticity_N2050"]
same = all(round(res["elas"][name], 3) == csv_elas[name] for name in ["r", "K", "M"])
rows.append(["Same RQ2 elasticities", "equal to 3 dp",
             f"K {res['elas']['K']:.3f}, r {res['elas']['r']:.3f}", pass_or_fail(same)])

# Check 8: RQ3 equilibria and long-run populations for each M
csv_rq3 = pd.read_csv("results/rq3_migration_equilibrium.csv")
one_rq3 = []
for q in res["rq3"].values():
    low = single.lower_equilibrium(q)
    n2050, n2100 = single.project(q, res["census"], [2050, 2100])
    one_rq3.append([round(q["M"]), round(single.equilibrium(q)),
                    round(low) if low is not None else -1, round(n2050), round(n2100)])
full_rq3 = csv_rq3[["M_per_year", "equilibrium_N_star", "unstable_lower_N", "N_2050", "N_2100"]]
full_rq3 = full_rq3.fillna(-1).astype("int64").values.tolist()
rows.append(["Same RQ3 N*, N_low, 2050, 2100", "equal (persons)", f"{len(one_rq3)} cases",
             pass_or_fail(one_rq3 == full_rq3)])

# Check 9: RQ4 scenario projections 2030, 2040, 2050
csv_rq4 = pd.read_csv("results/rq4_scenarios.csv")[["N_2030", "N_2040", "N_2050"]].values.tolist()
one_rq4 = [[round(x) for x in single.project(q, res["census"], single.YEARS)] for q in res["rq4"].values()]
rows.append(["Same RQ4 scenarios", "equal (persons)", f"{len(one_rq4)} scenarios",
             pass_or_fail(one_rq4 == csv_rq4)])

# Check 10: the data copy inside the file equals the data/ CSV files
census_csv = pd.read_csv("data/calabarzon_census.csv")[single.CCOLS]
vital_csv = pd.read_csv("data/calabarzon_vital_stats.csv").dropna(subset=["births", "deaths"])
vital_csv = vital_csv[single.VCOLS].astype("int64")
same = (census_csv.values.tolist() == [list(r) for r in single.CENSUS_ROWS]
        and vital_csv.values.tolist() == [list(r) for r in single.VITAL_ROWS])
rows.append(["Data copy equals data/ files", "identical", "11 census + 10 years", pass_or_fail(same)])

# Check 11: the file runs alone in an empty folder (no data/ folder)
with tempfile.TemporaryDirectory() as folder:
    shutil.copy("calabarzon_model.py", folder)
    run = subprocess.run([sys.executable, "calabarzon_model.py"], cwd=folder,
                         capture_output=True, text=True)
alone_ok = (run.returncode == 0 and "Data: copy in this file" in run.stdout
            and "V1 11.97%, V2 0.93%" in run.stdout)
rows.append(["Runs alone, no data/ folder", "exit 0, same MAPE", f"exit {run.returncode}",
             pass_or_fail(alone_ok)])


print("SINGLE-FILE CHECKS (calabarzon_model.py vs the full project, real data)")
print()
print(f"{'Check':<32}{'Expected Result':<18}{'Actual Result':<22}{'Status'}")
print("-" * 78)
for row in rows:
    print(f"{row[0]:<32}{row[1]:<18}{row[2]:<22}{row[3]}")

# Exit code 1 if any check failed (0 = all passed), so a failure cannot go unnoticed
if any(row[-1] == "FAIL" for row in rows):
    sys.exit(1)
