"""
calabarzon_model.py
Population model of CALABARZON (Region IV-A), 1970 to 2050.

V1: dN/dt = (b - d) N           (basic model)
V2: dN/dt = r N (1 - N/K) + M   (logistic growth + migration)

V2 is set up two ways:
  V2-census : r, K, M fitted to the 1970-2010 census
  V2-PSA    : r, K from PSA births and deaths, M observed

One self-contained file with the model and the simulation
procedures. It gives the same numbers as the full project
(src/ and scripts/); tests/check_single_file.py checks this.
Future values are projections under stated assumptions,
not predictions.

Run: python calabarzon_model.py  (--app: interactive simulator)
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

DT = 0.1                  # Euler time step (years)
CAL_END = 2010            # last census year used for fitting
YEARS = [2030, 2040, 2050]   # projection years (January 1)
CENSUS = "data/calabarzon_census.csv"
VITAL = "data/calabarzon_vital_stats.csv"
AREAS = ["batangas", "cavite", "laguna",
         "quezon", "lucena", "rizal"]


# ---- Listing 1: data ----------------------------------------
def decimal_year(date):
    """Date to decimal year, e.g. 2015-08-01 -> 2015.58."""
    days = 366 if date.is_leap_year else 365
    return date.year + (date.dayofyear - 1) / days


def load_census(path=CENSUS):
    """Census counts; the six areas must add up to the total."""
    c = read_table(path, CENSUS_ROWS, CCOLS)
    c = c[c[AREAS].notna().all(axis=1)].copy()
    area_sum = c[AREAS].sum(axis=1)
    c["total"] = c["total"].fillna(area_sum)
    if (c["total"] != area_sum).any():
        raise ValueError("The six areas do not add up.")
    c["date"] = pd.to_datetime(c["census_date"])
    c = c.sort_values("date").reset_index(drop=True)
    c["year_dec"] = c["date"].apply(decimal_year)
    c["t"] = c["year_dec"] - c["year_dec"].iloc[0]
    return c


def load_vital(path=VITAL):
    """Registered births and deaths (2015 to 2024)."""
    v = read_table(path, VITAL_ROWS, VCOLS).dropna(subset=VCOLS[1:])
    return v.set_index("year")[["births", "deaths"]]


def events(v, col, start, end):
    """Births (or deaths) between two dates. A year only partly
    inside the period counts in proportion (rule D1)."""
    total = 0.0
    for y in range(int(np.floor(start)), int(np.ceil(end))):
        overlap = min(end, y + 1) - max(start, y)
        total = total + overlap * v.loc[y, col]
    return total


def balancing(c, v):
    """Each census period with births and deaths:
    M = (Pop_end - Pop_start) - (Births - Deaths)."""
    rows = []
    for i in range(len(c) - 1):
        s, e = c["year_dec"][i], c["year_dec"][i + 1]
        need = range(int(np.floor(s)), int(np.ceil(e)))
        if not all(y in v.index for y in need):
            continue
        births = events(v, "births", s, e)
        deaths = events(v, "deaths", s, e)
        natural = births - deaths
        change = c["total"][i + 1] - c["total"][i]
        rows.append({
            "period": f"{c['year'][i]}-{c['year'][i + 1]}",
            "years": e - s,
            "N_avg": (c["total"][i] + c["total"][i + 1]) / 2,
            "natural": natural,
            "M": (change - natural) / (e - s)})
    return pd.DataFrame(rows)


# ---- Listing 2: the models ----------------------------------
def rate_v1(N, p):
    """V1: dN/dt = (b - d) N"""
    return (p["b"] - p["d"]) * N


def rate_v2(N, p):
    """V2: dN/dt = r N (1 - N/K) + M"""
    natural_increase = p["r"] * N * (1 - N / p["K"])
    return natural_increase + p["M"]


# ---- Listing 3: Euler's method (and RK4 as a check) ---------
def euler(rate, N0, p, t_end, dt=DT):
    """N[k+1] = N[k] + dt * rate(N[k]); N never below 0."""
    n = int(np.ceil(t_end / dt))
    t = np.linspace(0, n * dt, n + 1)
    N = np.zeros(n + 1)
    N[0] = N0
    for k in range(n):
        N[k + 1] = max(N[k] + dt * rate(N[k], p), 0)
    return t, N


def rk4(rate, N0, p, t_end, dt=DT):
    """Fourth-order Runge-Kutta, used only to check Euler."""
    n = int(np.ceil(t_end / dt))
    t = np.linspace(0, n * dt, n + 1)
    N = np.zeros(n + 1)
    N[0] = N0
    for k in range(n):
        k1 = rate(N[k], p)
        k2 = rate(N[k] + dt / 2 * k1, p)
        k3 = rate(N[k] + dt / 2 * k2, p)
        k4 = rate(N[k] + dt * k3, p)
        step = dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        N[k + 1] = max(N[k] + step, 0)
    return t, N


def at_times(rate, N0, p, t_points, solver=euler):
    """Run past the last chosen time, then read each time
    by straight-line interpolation."""
    t, N = solver(rate, N0, p, np.max(t_points))
    return np.interp(t_points, t, N)


# ---- Listing 4: V2-census (fit to the 1970-2010 census) -----
def fit_census(c):
    """V1: r1 = b - d.  V2: r, K, M.  Least squares on Euler."""
    cal = c[c["year"] <= CAL_END]
    t, N = cal["t"].to_numpy(), cal["total"].to_numpy()
    N0 = c["total"][0]
    r0 = np.log(N[-1] / N[0]) / t[-1]      # starting guess

    def v1(t, r):
        return at_times(rate_v1, N0, {"b": r, "d": 0}, t)

    def v2(t, r, K, M):
        return at_times(rate_v2, N0, {"r": r, "K": K, "M": M}, t)

    r1, _ = curve_fit(v1, t, N, p0=[r0])
    best, _ = curve_fit(v2, t, N, p0=[r0, 2 * N.max(), 0],
                        bounds=([0, 0, -np.inf], [np.inf] * 3),
                        x_scale="jac")
    return r1[0], {"r": best[0], "K": best[1], "M": best[2]}


# ---- Listing 5: V2-PSA (r, K from births and deaths) --------
def fit_psa(periods):
    """In V2, natural increase per person is a straight line:
        g = r (1 - N/K) = r - (r/K) N
    A line through the PSA points gives r and K."""
    g = periods["natural"] / periods["years"] / periods["N_avg"]
    slope, r = np.polyfit(periods["N_avg"], g, 1)
    return {"r": r, "K": -r / slope}


# ---- Listing 6: results -------------------------------------
def mape(observed, simulated):
    """Mean absolute percentage error (%)."""
    return np.mean(np.abs((simulated - observed) / observed)) * 100


def equilibrium(p):
    """Stable N* = (K/2)[1 + sqrt(1 + 4M/(rK))], or None."""
    inside = 1 + 4 * p["M"] / (p["r"] * p["K"])
    if inside < 0:
        return None
    return (p["K"] / 2) * (1 + np.sqrt(inside))


def project(p, c, years, solver=euler):
    """V2 from the latest census count to January 1 of each year."""
    t = np.array(years) - c["year_dec"].iloc[-1]
    return at_times(rate_v2, c["total"].iloc[-1], p, t, solver)


def run():
    """Fit both set-ups and return every result."""
    c, v = load_census(), load_vital()
    r1, census = fit_census(c)
    periods = balancing(c, v)
    psa = fit_psa(periods)
    latest = periods["M"].iloc[-1]
    highest = periods["M"].max()
    cases = {"V2-census": census,
             "V2-PSA": {**psa, "M": latest},
             "V2-PSA high M": {**psa, "M": highest}}
    N0, t = c["total"][0], c["t"].to_numpy()
    sim_v1 = at_times(rate_v1, N0, {"b": r1, "d": 0}, t)
    sim_v2 = at_times(rate_v2, N0, census, t)
    return {"census": c, "periods": periods, "r1": r1,
            "cases": cases, "sim_v1": sim_v1, "sim_v2": sim_v2,
            "proj": {k: project(p, c, YEARS)
                     for k, p in cases.items()},
            "elas": elasticity(census, c),
            "rq3": migration_runs(census, periods),
            "rq4": scenarios(census, periods)}


def report(res):
    """Print the tables and save two column-width graphs."""
    c, cases = res["census"], res["cases"]
    test = (c["year"] > CAL_END).to_numpy()
    obs = c["total"].to_numpy()
    p = cases["V2-census"]
    found = os.path.exists(CENSUS)
    print("Data:", "data/ files" if found else "copy in this file")
    print("V2-census (fitted to the 1970-2010 census)")
    print(f"  V1 r1 = {res['r1']:.5f} per year")
    print(f"  V2 r = {p['r']:.5f}, K = {p['K']:,.0f}, "
          f"M = {p['M']:,.0f}")
    print()
    print("RQ1: census vs model (error % of census)")
    print(f"{'Year':<6}{'Census':>12}{'V1 %':>9}{'V2 %':>9}")
    for i in range(len(c)):
        e1 = (res["sim_v1"][i] - obs[i]) / obs[i] * 100
        e2 = (res["sim_v2"][i] - obs[i]) / obs[i] * 100
        print(f"{c['year'][i]:<6}{obs[i]:>12,}"
              f"{e1:>+9.2f}{e2:>+9.2f}")
    print(f"Validation MAPE (2015, 2020, 2024): "
          f"V1 {mape(obs[test], res['sim_v1'][test]):.2f}%, "
          f"V2 {mape(obs[test], res['sim_v2'][test]):.2f}%")
    print()
    print("Natural increase per person (PSA births - deaths)")
    for _, row in res["periods"].iterrows():
        g = row["natural"] / row["years"] / row["N_avg"] * 100
        print(f"  {row['period']}: {g:.3f}% per year, "
              f"M = {row['M']:,.0f} per year")
    print()
    print("RQ4/RQ5: projections from the 2024 census "
          "(not predictions)")
    print(f"{'Case':<15}{'r':>8}{'K':>12}{'M':>10}{'N*':>12}")
    for name, q in cases.items():
        print(f"{name:<15}{q['r']:>8.5f}{q['K']:>12,.0f}"
              f"{q['M']:>10,.0f}{equilibrium(q):>12,.0f}")
    print(f"{'Case':<15}" + "".join(f"{y:>12}" for y in YEARS))
    for name, N in res["proj"].items():
        print(f"{name:<15}" + "".join(f"{x:>12,.0f}" for x in N))
    check = project(p, c, YEARS, solver=rk4)[-1]
    diff = (res["proj"]["V2-census"][-1] - check) / check * 100
    print(f"Check: RK4 2050 = {check:,.0f} "
          f"(Euler differs by {diff:+.3f}%)")
    report_rq2_to_rq4(res)

    # Graphs one ACM column wide (3.4 x 2.5 inches)
    plt.rcParams.update({"font.size": 7})
    os.makedirs("results", exist_ok=True)
    years_line = np.linspace(0, c["t"].iloc[-1], 300)
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    for name, rate, q in [
            ("V1", rate_v1, {"b": res["r1"], "d": 0}),
            ("V2-census", rate_v2, p)]:
        N = at_times(rate, obs[0], q, years_line)
        ax.plot(years_line + c["year_dec"][0], N / 1e6, label=name)
    ax.plot(c["year_dec"], obs / 1e6, "ko", ms=3, label="Census")
    ax.axvline(c["year_dec"][~test].iloc[-1], color="gray",
               lw=0.6, ls="--")       # last calibration census
    ax.set_xlabel("Year")
    ax.set_ylabel("Population (millions)")
    ax.set_title("Census vs V1 and V2 (validation after 2010)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig("results/acm_validation.png", dpi=300)

    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    start = c["year_dec"].iloc[-1]
    future = np.linspace(start, YEARS[-1], 200)
    for name, q in cases.items():
        ax.plot(future, project(q, c, future) / 1e6, label=name)
    ax.plot(c["year_dec"], obs / 1e6, "ko", ms=3, label="Census")
    ax.set_xlabel("Year")
    ax.set_ylabel("Population (millions)")
    ax.set_title("V2-census vs V2-PSA projections")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig("results/acm_census_vs_psa.png", dpi=300)
    print("Graphs saved: results/acm_validation.png, "
          "results/acm_census_vs_psa.png")


# ---- Listing 7: sensitivity and scenarios (RQ2 to RQ4) ------
LOWER_R = 0.10      # Lower r scenario: r 10% lower (illustrative)


def elasticity(p, c, year=2050, step=0.001):
    """RQ2: % change in N(year) for a 1% change in r, K, M
    (central difference with a 0.1% step)."""
    base = project(p, c, [year])[0]
    out = {}
    for name in ["r", "K", "M"]:
        h = step * abs(p[name])
        up, down = dict(p), dict(p)
        up[name], down[name] = p[name] + h, p[name] - h
        diff = project(up, c, [year])[0] - project(down, c, [year])[0]
        out[name] = diff / (2 * h) * p[name] / base
    return out


def lower_equilibrium(p):
    """Unstable N_low = (K/2)[1 - sqrt(1 + 4M/(rK))], or None."""
    inside = 1 + 4 * p["M"] / (p["r"] * p["K"])
    if p["M"] >= 0 or inside < 0:
        return None
    return (p["K"] / 2) * (1 - np.sqrt(inside))


def migration_runs(p, periods):
    """RQ3 (what-if): r and K fixed, M = fitted, 0, and the
    latest and highest observed net migration."""
    values = {"fitted M": p["M"], "M = 0": 0.0,
              "latest observed": periods["M"].iloc[-1],
              "highest observed": periods["M"].max()}
    return {k: {**p, "M": m} for k, m in values.items()}


def scenarios(p, periods):
    """RQ4: Baseline, Lower r (illustrative), Higher M (what-if:
    fitted M + drop from highest to latest observed M)."""
    extra = periods["M"].max() - periods["M"].iloc[-1]
    return {"Baseline": p,
            "Lower r": {**p, "r": p["r"] * (1 - LOWER_R)},
            "Higher M": {**p, "M": p["M"] + extra}}


def report_rq2_to_rq4(res):
    """Print the RQ2, RQ3 and RQ4 tables."""
    c = res["census"]
    print()
    print("RQ2: % change in N(2050) for a 1% change")
    for name, e in res["elas"].items():
        print(f"  {name}: {e:+.3f}")
    print()
    print("RQ3: r, K fixed, different M (what-if runs)")
    print(f"{'Case':<18}{'M':>10}{'N*':>12}{'N_low':>11}"
          f"{'2050':>12}")
    for name, q in res["rq3"].items():
        low = lower_equilibrium(q)
        low = f"{low:,.0f}" if low is not None else "none"
        n50 = project(q, c, [2050])[0]
        print(f"{name:<18}{q['M']:>10,.0f}{equilibrium(q):>12,.0f}"
              f"{low:>11}{n50:>12,.0f}")
    print()
    print("RQ4: scenarios (projections, not predictions)")
    print(f"{'Scenario':<10}" + "".join(f"{y:>12}" for y in YEARS))
    for name, q in res["rq4"].items():
        N = project(q, c, YEARS)
        print(f"{name:<10}" + "".join(f"{x:>12,.0f}" for x in N))


# ---- Listing 8: every table and graph of the paper ---------
# Saves the same CSV and PNG files as python -m scripts.run_all,
# so the paper's Tables 5 to 12 and Figures 2 to 7 all come
# from this one file.
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#8a5cd1"]
DARK, GRAY = "#2b2a27", "#52514e"
WINDOWS = [(1970, 2010), (1970, 2007), (1975, 2010),
           (1980, 2010), (1990, 2010), (1970, 2000)]
N_DRAWS, SEED = 5000, 2026      # RQ2 joint range (fixed seed)


def save(df, name):
    """Save one results table as results/<name>.csv."""
    os.makedirs("results", exist_ok=True)
    df.to_csv("results/" + name + ".csv", index=False)


def style(ax):
    """Light grid, no top and right borders."""
    ax.grid(color="#e1e0d9", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def fit_errors(t, N, N0):
    """V2 fit as in Listing 4, also returning the covariance
    (for standard errors, correlations and the RQ2 range)."""
    r0 = np.log(N[-1] / N[0]) / t[-1]

    def v2(t, r, K, M):
        return at_times(rate_v2, N0,
                        {"r": r, "K": K, "M": M}, t)

    best, cov = curve_fit(v2, t, N, p0=[r0, 2 * N.max(), 0],
                          bounds=([0, 0, -np.inf],
                                  [np.inf] * 3),
                          x_scale="jac")
    return best, cov


def v1_error(t, N, N0):
    """V1 rate and its standard error (as Listing 4)."""
    r0 = np.log(N[-1] / N[0]) / t[-1]

    def v1(t, r):
        return at_times(rate_v1, N0, {"b": r, "d": 0}, t)

    best, cov = curve_fit(v1, t, N, p0=[r0])
    return best[0], np.sqrt(cov[0, 0])


def rmse(observed, simulated):
    """Root mean square error (persons)."""
    return np.sqrt(np.mean((simulated - observed) ** 2))


def max_ape(observed, simulated):
    """Largest absolute percentage error (%)."""
    return np.max(np.abs((simulated - observed) / observed)) * 100


def rq1_tables(res):
    """Table 5 (census vs model), RMSE and MAPE, Table 12
    (fitted values, standard errors, correlations)."""
    c = res["census"]
    cal = (c["year"] <= CAL_END).to_numpy()
    obs = c["total"].to_numpy()
    table = pd.DataFrame({
        "year": c["year"],
        "used_for": np.where(cal, "calibration", "validation"),
        "observed": obs,
        "V1_simulated": np.round(res["sim_v1"]),
        "V1_error_pct": np.round(
            (res["sim_v1"] - obs) / obs * 100, 2),
        "V2_simulated": np.round(res["sim_v2"]),
        "V2_error_pct": np.round(
            (res["sim_v2"] - obs) / obs * 100, 2)})
    save(table, "rq1_observed_vs_simulated")
    rows = []
    for part, mask in [("calibration", cal),
                       ("validation", ~cal)]:
        for name, col in [("V1", "V1_simulated"),
                          ("V2", "V2_simulated")]:
            o = table.loc[mask, "observed"]
            s = table.loc[mask, col]
            rows.append({"years": part, "model": name,
                         "n_census_years": int(mask.sum()),
                         "RMSE_persons": round(rmse(o, s)),
                         "MAPE_pct": round(mape(o, s), 2),
                         "max_APE_pct": round(max_ape(o, s), 2)})
    errors = pd.DataFrame(rows)
    save(errors, "rq1_error_measures")
    t, N = c["t"][cal].to_numpy(), obs[cal]
    best, cov = fit_errors(t, N, obs[0])
    se = np.sqrt(np.diag(cov))
    corr = cov / np.outer(se, se)
    r1, r1_se = v1_error(t, N, obs[0])
    rows = [{"model": "V1", "parameter": "r1 = b - d",
             "unit": "per year", "value": r1,
             "standard_error": r1_se,
             "relative_se_pct": round(r1_se / r1 * 100, 2)}]
    units = ["per year", "persons", "persons per year"]
    for i, name in enumerate(["r", "K", "M"]):
        rows.append({"model": "V2", "parameter": name,
                     "unit": units[i], "value": best[i],
                     "standard_error": se[i],
                     "relative_se_pct": round(
                         se[i] / abs(best[i]) * 100, 2),
                     "corr_with_r": round(corr[i, 0], 4),
                     "corr_with_K": round(corr[i, 1], 4),
                     "corr_with_M": round(corr[i, 2], 4)})
    save(pd.DataFrame(rows), "calibration_parameters")
    print()
    print("RQ1: error measures (Table 5 and Section 6.3)")
    print(errors.to_string(index=False))
    print()
    print("Calibration (Table 12): value and standard error")
    for row in rows:
        print(f"  {row['model']} {row['parameter']:<11}"
              f"{row['value']:>16,.5f}"
              f"{row['standard_error']:>16,.5f}")
    print(f"  correlations: r-K {corr[0, 1]:+.3f}, "
          f"r-M {corr[0, 2]:+.3f}, K-M {corr[1, 2]:+.3f}")
    return {"r": best[0], "K": best[1], "M": best[2],
            "se": se, "cov": cov}


def robustness(res):
    """Section 6.3 limits: other calibration windows,
    straight-line benchmarks, growth per census period."""
    c, p = res["census"], res["cases"]["V2-census"]
    rows = []
    for first, last in WINDOWS:
        w = c[(c["year"] >= first) & (c["year"] <= last)]
        later = c[c["year"] > last]
        t0 = w["t"].iloc[0]
        best, cov = fit_errors((w["t"] - t0).to_numpy(),
                               w["total"].to_numpy(),
                               w["total"].iloc[0])
        q = {"r": best[0], "K": best[1], "M": best[2]}
        sim = at_times(rate_v2, w["total"].iloc[0], q,
                       (later["t"] - t0).to_numpy())
        obs = later["total"].to_numpy()
        note = ""
        if best[1] > 100 * c["total"].max():
            note = "K has no upper limit in this window"
        rows.append({"window": f"{first}-{last}",
                     "n_fit_years": len(w),
                     "n_test_years": len(later),
                     "r": best[0], "K": best[1], "M": best[2],
                     "test_MAPE_pct": round(mape(obs, sim), 2),
                     "test_max_APE_pct": round(
                         max_ape(obs, sim), 2),
                     "note": note})
    windows = pd.DataFrame(rows)
    save(windows, "rq1_robustness")
    cal, val = c[c["year"] <= CAL_END], c[c["year"] > CAL_END]
    t_val, N_val = val["t"].to_numpy(), val["total"].to_numpy()
    N0 = c["total"][0]

    def line(a, b):
        A = cal[cal["year"] == a].iloc[0]
        B = cal[cal["year"] == b].iloc[0]
        slope = (B["total"] - A["total"]) / (B["t"] - A["t"])
        return B["total"] + slope * (t_val - B["t"])

    fit = np.polyfit(cal["t"], cal["total"], 1)
    preds = {
        "V2 (fitted 1970-2010)":
            at_times(rate_v2, N0, p, t_val),
        "V1 (fitted 1970-2010)":
            at_times(rate_v1, N0, {"b": res["r1"], "d": 0},
                     t_val),
        "Straight line 2007-2010": line(2007, 2010),
        "Straight line 2000-2010": line(2000, 2010),
        "Least-squares line 1970-2010":
            np.polyval(fit, t_val)}
    bench = pd.DataFrame([
        {"model": k, "MAPE_pct": round(mape(N_val, v), 2),
         "max_APE_pct": round(max_ape(N_val, v), 2)}
        for k, v in preds.items()])
    save(bench, "rq1_benchmark")
    t, obs = c["t"].to_numpy(), c["total"].to_numpy()
    sim = res["sim_v2"]
    rows = []
    for i in range(len(c) - 1):
        L = t[i + 1] - t[i]
        o = (obs[i + 1] - obs[i]) / L
        m = (sim[i + 1] - sim[i]) / L
        rows.append({
            "period": f"{c['year'][i]}-{c['year'][i + 1]}",
            "length_years": round(L, 3),
            "observed_growth_per_year": round(o),
            "V2_growth_per_year": round(m),
            "V2_over_observed": round(m / o, 2),
            "observed_growth_per_person_pct": round(
                np.log(obs[i + 1] / obs[i]) / L * 100, 2)})
    growth = pd.DataFrame(rows)
    jump = rate_v2(obs[-1], p)
    last = growth["observed_growth_per_year"].iloc[-1]
    save(pd.concat([growth, pd.DataFrame([{
        "period": "V2 rate at the 2024 census (jump-off)",
        "observed_growth_per_year": last,
        "V2_growth_per_year": round(jump),
        "V2_over_observed": round(jump / last, 2)}])],
        ignore_index=True), "rq1_growth_check")
    print()
    print("RQ1 limits (Section 6.3): test MAPE of other windows")
    for _, w in windows.iterrows():
        print(f"  {w['window']}: {w['test_MAPE_pct']:.2f}% "
              f"{w['note']}")
    print("Benchmarks on 2015, 2020, 2024 (MAPE %)")
    for _, b in bench.iterrows():
        print(f"  {b['model']:<30}{b['MAPE_pct']:>7.2f}")
    print("Growth per year, census vs V2 (Sections 6.3, 6.5)")
    for _, g in growth.iterrows():
        print(f"  {g['period']}: "
              f"{g['observed_growth_per_year']:>9,}"
              f"{g['V2_growth_per_year']:>9,}  "
              f"{g['observed_growth_per_person_pct']:.2f}%")
    print(f"  V2 at the 2024 census: {jump:,.0f} per year")


def rq2_tables(res, fit):
    """Table 6 (elasticities), Table 7 (+/- 2 standard
    errors, with calibration MAPE), joint 2050 range."""
    c, p = res["census"], res["cases"]["V2-census"]
    base = project(p, c, [2050])[0]
    elas = pd.DataFrame([
        {"parameter": k, "fitted_value": p[k],
         "elasticity_N2050": round(e, 3)}
        for k, e in res["elas"].items()])
    save(elas.sort_values("elasticity_N2050", key=abs,
                          ascending=False), "rq2_elasticity")
    cal = c[c["year"] <= CAL_END]
    t, N = cal["t"].to_numpy(), cal["total"].to_numpy()

    def cal_mape(q):
        return mape(N, at_times(rate_v2, N[0], q, t))

    rows = []
    for i, name in enumerate(["r", "K", "M"]):
        lo, hi = dict(p), dict(p)
        lo[name] = p[name] - 2 * fit["se"][i]
        hi[name] = p[name] + 2 * fit["se"][i]
        N_lo = project(lo, c, [2050])[0]
        N_hi = project(hi, c, [2050])[0]
        rows.append({
            "parameter": name, "low_value": lo[name],
            "high_value": hi[name],
            "N2050_low": round(N_lo), "N2050_high": round(N_hi),
            "change_low_pct": round((N_lo / base - 1) * 100, 3),
            "change_high_pct": round((N_hi / base - 1) * 100, 3),
            "calibration_MAPE_low_set_pct": round(
                cal_mape(lo), 2),
            "calibration_MAPE_high_set_pct": round(
                cal_mape(hi), 2)})
    table = pd.DataFrame(rows)
    table["swing_pct"] = (table["change_high_pct"]
                          - table["change_low_pct"]).abs()
    table = table.sort_values("swing_pct", ascending=False)
    save(table, "rq2_sensitivity")
    rng = np.random.default_rng(SEED)
    mean = [fit["r"], fit["K"], fit["M"]]
    draws = rng.multivariate_normal(mean, fit["cov"], N_DRAWS)
    out = [project({"r": r, "K": K, "M": M}, c, [2050])[0]
           for r, K, M in draws if r > 0 and K > 0]
    lo, med, hi = np.percentile(out, [2.5, 50, 97.5])
    save(pd.DataFrame([{
        "target_year": 2050, "N_baseline": round(base),
        "N_2_5_percentile": round(lo), "N_median": round(med),
        "N_97_5_percentile": round(hi), "draws_used": len(out),
        "seed": SEED}]), "rq2_joint_uncertainty")
    print()
    print("RQ2 (Table 7): +/- 2 standard errors, others fixed")
    for _, r in table.iterrows():
        print(f"  {r['parameter']}: {r['N2050_low']:>12,}"
              f"{r['N2050_high']:>12,}  "
              f"{r['change_low_pct']:+.2f}% / "
              f"{r['change_high_pct']:+.2f}%, cal MAPE "
              f"{r['calibration_MAPE_low_set_pct']:.2f}% / "
              f"{r['calibration_MAPE_high_set_pct']:.2f}%")
    print(f"Joint 2050 range (approximate): {lo:,.0f} "
          f"to {hi:,.0f} (median {med:,.0f})")
    return table


def rq3_to_rq5_tables(res):
    """Tables 8, 9 and 10, the RQ5 natural increase, and the
    net migration check (Section 6.5)."""
    c = res["census"]
    rows = []
    for name, q in res["rq3"].items():
        low = lower_equilibrium(q)
        n50, n2100 = project(q, c, [2050, 2100])
        rows.append({"case": name, "M_per_year": round(q["M"]),
                     "equilibrium_N_star": round(equilibrium(q)),
                     "unstable_lower_N":
                         round(low) if low is not None else None,
                     "N_2050": round(n50), "N_2100": round(n2100)})
    save(pd.DataFrame(rows), "rq3_migration_equilibrium")
    rows = []
    for name, q in res["rq4"].items():
        N = project(q, c, YEARS)
        row = {"scenario": name, "r": q["r"], "K": q["K"],
               "M": q["M"]}
        for y, x in zip(YEARS, N):
            row[f"N_{y}"] = round(x)
        rows.append(row)
    t4 = pd.DataFrame(rows)
    t4["change_2050_pct"] = np.round(
        (t4["N_2050"] / t4["N_2050"][0] - 1) * 100, 2)
    save(t4, "rq4_scenarios")
    base = res["proj"]["V2-census"][-1]
    rows = []
    for k, q in res["cases"].items():
        row = {"case": k, "r": q["r"], "K": q["K"], "M": q["M"]}
        for y, x in zip(YEARS, res["proj"][k]):
            row[f"N_{y}"] = round(x)
        row["vs_V2_census_2050_pct"] = round(
            (res["proj"][k][-1] / base - 1) * 100, 2)
        rows.append(row)
    save(pd.DataFrame(rows), "rq5_parameters")
    per = res["periods"]
    g = per["natural"] / per["years"] / per["N_avg"] * 100
    save(pd.DataFrame({"period": per["period"],
                       "average_population": per["N_avg"].round(),
                       "natural_increase_per_person_pct":
                           g.round(3)}), "rq5_natural_increase")
    save(per.rename(columns={"M": "M_per_year"}),
         "net_migration_check")
    print()
    print("RQ4 (Table 9): change in 2050 vs baseline")
    for _, r in t4.iterrows():
        print(f"  {r['scenario']:<10}{r['change_2050_pct']:+.2f}%")
    print("RQ5 (Table 10): 2050 vs V2-census")
    for r in rows:
        print(f"  {r['case']:<15}"
              f"{r['vs_V2_census_2050_pct']:+.2f}%")


def figures(res, sens):
    """Figures 3, 4, 5 and 7 of the paper (Figures 2 and 6
    are saved by report)."""
    plt.rcdefaults()
    c = res["census"]
    obs, start = c["total"].to_numpy(), c["year_dec"].iloc[-1]
    fig, ax = plt.subplots(figsize=(9, 4.5))       # Figure 3
    tor = sens.iloc[::-1].reset_index(drop=True)
    for i, r in tor.iterrows():
        ax.barh(i, r["change_low_pct"], color=COLORS[0],
                height=0.5, label="Low value" if i == 0 else None)
        ax.barh(i, r["change_high_pct"], color=COLORS[1],
                height=0.5,
                label="High value" if i == 0 else None)
    ax.set_yticks(range(len(tor)))
    ax.set_yticklabels([f"{x}\n(fitted {x} +/- 2 SE)"
                        for x in tor["parameter"]], fontsize=8)
    ax.axvline(0, color=GRAY, linewidth=1)
    ax.set_xlabel("Change in projected 2050 population (%)")
    ax.set_title("RQ2: what-if cases for 2050 (one parameter "
                 "at a time; not a confidence range)", fontsize=10)
    ax.legend(loc="lower right", frameon=False)
    style(ax)
    fig.tight_layout()
    fig.savefig("results/rq2_tornado.png", dpi=150)
    years = np.linspace(start, 2200, 400)           # Figure 4
    fig, ax = plt.subplots(figsize=(9.5, 5.5))
    for i, (name, q) in enumerate(res["rq3"].items()):
        ax.plot(years, project(q, c, years) / 1e6,
                color=COLORS[i], linewidth=2,
                label=f"M = {q['M']:,.0f} per year, {name}")
        ns = equilibrium(q)
        ax.hlines(ns / 1e6, start, 2200, color=COLORS[i],
                  linewidth=1, linestyle="--")
        ax.text(2202, ns / 1e6, f"N* = {ns / 1e6:.2f} M",
                va="center", fontsize=8, color=GRAY)
    ax.plot(c["year_dec"], obs / 1e6, "o", color=DARK,
            label="Census")
    ax.set_xlim(c["year_dec"].iloc[0] - 2, 2225)
    ax.set_xlabel("Year")
    ax.set_ylabel("Population, N (millions of persons)")
    ax.set_title("RQ3: effect of net migration M on V2 "
                 "(r and K fixed; what-if runs)", fontsize=11)
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    style(ax)
    fig.tight_layout()
    fig.savefig("results/rq3_migration.png", dpi=150)
    years = np.linspace(start, 2050, 200)           # Figure 5
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(c["year_dec"], obs / 1e6, "o", color=DARK,
            label="Census")
    for i, (name, q) in enumerate(res["rq4"].items()):
        ax.plot(years, project(q, c, years) / 1e6,
                color=COLORS[i], linewidth=2, label=name)
    ax.axvline(start, color=GRAY, linewidth=1, linestyle="--")
    ax.set_xlim(c["year_dec"].iloc[0] - 2, 2052)
    ax.set_xlabel("Year")
    ax.set_ylabel("Population, N (millions of persons)")
    ax.set_title("RQ4: V2 projections to 2050 under three "
                 "scenarios (not predictions)", fontsize=11)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    style(ax)
    fig.tight_layout()
    fig.savefig("results/rq4_scenarios.png", dpi=150)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))  # Fig. 7
    runs = [(rate_v1, 1e6, {"b": 0.025, "d": 0.006},
             exact_v1, "(a) V1 birth-death (TEST VALUES)"),
            (rate_v2, 5e6, {"r": 0.05, "K": 2e7, "M": 0},
             exact_logistic, "(b) V2 logistic, M = 0 (TEST)")]
    for ax, (rate, N0, q, exact, title) in zip(axes, runs):
        for i, dt in enumerate([0.1, 0.05]):
            t, N = euler(rate, N0, q, 80, dt)
            ex = exact(t, N0, q)
            ax.plot(t, (N - ex) / ex * 100, color=COLORS[i],
                    linewidth=2, label=f"Euler, dt = {dt}")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Time since start, t (years)")
        ax.set_ylabel("Euler minus exact (% of exact)")
        ax.axhline(0, color=GRAY, linewidth=1)
        ax.legend(frameon=False)
        style(ax)
    fig.suptitle("TEST VALUES ONLY: halving dt halves Euler's "
                 "error (first-order method)", fontsize=11)
    fig.tight_layout()
    fig.savefig("results/TEST_verification_error.png", dpi=150)
    plt.close("all")
    print()
    print("Graphs saved: results/rq2_tornado.png, "
          "rq3_migration.png,")
    print("  rq4_scenarios.png, TEST_verification_error.png")


def all_results(res):
    """Every table and graph used in the paper."""
    fit = rq1_tables(res)
    robustness(res)
    sens = rq2_tables(res, fit)
    rq3_to_rq5_tables(res)
    figures(res, sens)
    print("Tables saved in results/ as CSV (the file names in "
          "the paper's captions)")


# ---- Listing 9: verification (Section 6.1, TEST VALUES) -----
def exact_v1(t, N0, p):
    """Exact V1: N0 e^((b - d) t)."""
    return N0 * np.exp((p["b"] - p["d"]) * t)


def exact_logistic(t, N0, p):
    """Exact logistic (M = 0): K / (1 + (K - N0)/N0 e^(-rt))."""
    return p["K"] / (1 + (p["K"] - N0) / N0
                     * np.exp(-p["r"] * t))


def rel(a, b):
    """Largest relative difference over a run."""
    return np.max(np.abs(a - b) / b)


def verify():
    """The 17 tests of tests/verify.py (TEST VALUES, not
    CALABARZON data). Returns True if all pass."""
    v1 = {"b": 0.025, "d": 0.006}
    lg = {"r": 0.05, "K": 2e7, "M": 0}
    rows = []

    def add(name, expected, actual, ok):
        rows.append((name, expected, actual, bool(ok)))

    t, N = euler(rate_v1, 1e6, v1, 80)
    e = rel(N, exact_v1(t, 1e6, v1))
    add("Euler vs exact (V1)", "max rel. error < 0.5%",
        f"{e * 100:.4f}%", e < 0.005)
    t, N = euler(rate_v2, 5e6, lg, 80)
    e = rel(N, exact_logistic(t, 5e6, lg))
    add("Euler vs exact (logistic, M = 0)",
        "max rel. error < 0.5%", f"{e * 100:.4f}%", e < 0.005)
    t1, N1 = euler(rate_v1, 1e6, v1, 80)
    t2, N2 = euler(rate_v1, 1e6, v1, 80, DT / 2)
    ratio = (rel(N1, exact_v1(t1, 1e6, v1))
             / rel(N2, exact_v1(t2, 1e6, v1)))
    add("Error halves when dt is halved", "ratio 1.8 to 2.2",
        f"{ratio:.4f}", 1.8 <= ratio <= 2.2)
    t, N = rk4(rate_v1, 1e6, v1, 80)
    e = rel(N, exact_v1(t, 1e6, v1))
    add("RK4 vs exact (V1)", "max rel. error < 0.5%",
        f"{e * 100:.2e}%", e < 0.005)
    q = {"r": 0.05, "K": 2e7, "M": 1e5}
    e = rel(euler(rate_v2, 5e6, q, 80)[1],
            rk4(rate_v2, 5e6, q, 80)[1])
    add("Euler vs RK4 (V2, M = +100,000)",
        "max rel. difference < 0.5%", f"{e * 100:.4f}%",
        e < 0.005)
    N = euler(rate_v1, 1e6, {"b": 0.02, "d": 0.02}, 80)[1]
    e = np.max(np.abs(N - 1e6))
    add("b = d stays constant (V1)", "change < 1e-6",
        f"{e:.2e} persons", e < 1e-6)
    q = {"b": 0.006, "d": 0.025}
    t, N = euler(rate_v1, 1e6, q, 80)
    e = rel(N, exact_v1(t, 1e6, q))
    add("b < d declines (V1)", "falls, error < 0.5%",
        f"{N[-1] / 1e6:.3f}M, error {e * 100:.4f}%",
        np.all(np.diff(N) < 0) and e < 0.005)
    t, N = euler(rate_v1, 1e6, v1, 80)
    d_sim = np.interp(2e6, N, t)
    d_for = np.log(2) / (v1["b"] - v1["d"])
    add("Doubling time = ln(2)/(b - d)", "within 0.5%",
        f"{d_sim:.2f} vs {d_for:.2f} yr",
        abs(d_sim - d_for) / d_for < 0.005)
    q = {"r": v1["b"] - v1["d"], "K": float("inf"), "M": 0}
    e = rel(euler(rate_v2, 1e6, q, 80)[1],
            euler(rate_v1, 1e6, v1, 80)[1])
    add("V2 with K = inf, M = 0 equals V1",
        "difference < 1e-10%", f"{e * 100:.2e}%",
        e * 100 < 1e-10)
    N = euler(rate_v2, 2e7, lg, 80)[1]
    e = np.max(np.abs(N - 2e7) / 2e7)
    add("N0 = K stays at K", "change < 1e-10%",
        f"{e * 100:.2e}%", e * 100 < 1e-10)
    N = euler(rate_v2, 2.5e7, lg, 80)[1]
    add("N0 > K declines toward K", "falls, stays above K",
        f"{N[0] / 1e6:.2f}M down to {N[-1] / 1e6:.2f}M",
        np.all(np.diff(N) < 0) and np.all(N > 2e7))
    for M in [100000, -100000]:
        q = {"r": 0.05, "K": 2e7, "M": M}
        N = euler(rate_v2, 5e6, q, 500)[1]
        e = abs(N[-1] - equilibrium(q)) / equilibrium(q)
        add(f"Equilibrium matches (M = {M:+,})",
            "within 0.01% of N*", f"{e * 100:.2e}%",
            e * 100 < 0.01)
    q = {"r": 0.05, "K": 2e7, "M": -500000}
    Ne = euler(rate_v2, 5e6, q, 80)[1]
    Nr = rk4(rate_v2, 5e6, q, 80)[1]
    add("Large negative M (collapse)", "never < 0, ends at 0",
        f"min N: Euler {Ne.min():.0f}, RK4 {Nr.min():.0f}",
        Ne.min() >= 0 and Nr.min() >= 0 and Ne[-1] == 0
        and Nr[-1] == 0 and equilibrium(q) is None)
    t1, N1 = rk4(rate_v2, 5e6, lg, 80, 1.0)
    t2, N2 = rk4(rate_v2, 5e6, lg, 80, 0.5)
    ratio = (rel(N1, exact_logistic(t1, 5e6, lg))
             / rel(N2, exact_logistic(t2, 5e6, lg)))
    add("RK4 error /16 when dt is halved", "ratio 14 to 18",
        f"{ratio:.2f}", 14 <= ratio <= 18)
    q = {"r": 0.05, "K": 2e7, "M": -100000}
    low, star = lower_equilibrium(q), equilibrium(q)
    below = euler(rate_v2, 0.99 * low, q, 500)[1]
    above = euler(rate_v2, 1.01 * low, q, 500)[1]
    ok = (np.all(np.diff(below[below > 0]) < 0)
          and below[-1] == 0
          and abs(above[-1] - star) / star < 0.0001)
    add("Lower equilibrium is unstable",
        "below falls, above to N*",
        f"below 0, above {above[-1] / 1e6:.2f}M", ok)
    base = {"r": 0.05, "K": 2e7}
    ok = (lower_equilibrium({**base, "M": 1e5}) is None
          and lower_equilibrium({**base, "M": 0}) is None
          and lower_equilibrium({**base, "M": -5e5}) is None
          and lower_equilibrium({**base, "M": -1e5})
          is not None)
    add("N_low only when -rK/4 <= M < 0", "None otherwise",
        "as expected" if ok else "unexpected", ok)
    print()
    print("VERIFICATION (Table 11; all inputs are TEST VALUES)")
    print(f"{'Test':<36}{'Expected':<28}{'Actual':<26}Status")
    for name, exp, act, ok in rows:
        print(f"{name:<36}{exp:<28}{act:<26}"
              f"{'PASS' if ok else 'FAIL'}")
    passed = sum(row[3] for row in rows)
    print(f"{passed} of {len(rows)} tests passed")
    return passed == len(rows)


# ---- Listing 10: interactive simulator (--app) --------------
def app():
    """Window with sliders for r, K and M. Run solves V1 and V2
    with Euler from the 1970 census and compares them with the
    census, or projects V2 from the 2024 census to 2050."""
    from matplotlib.widgets import Slider, Button, RadioButtons
    res = run()
    c, p0 = res["census"], res["cases"]["V2-census"]
    obs = c["total"].to_numpy()
    test = (c["year"] > CAL_END).to_numpy()
    fig = plt.figure(figsize=(11, 6.5))
    ax = fig.add_axes([0.08, 0.38, 0.62, 0.52])
    info = fig.text(0.74, 0.88, "", fontsize=10, va="top",
                    family="monospace")
    sl = {"r": Slider(fig.add_axes([0.12, 0.22, 0.5, 0.03]),
                      "r", 0.03, 0.15, valinit=p0["r"]),
          "K": Slider(fig.add_axes([0.12, 0.16, 0.5, 0.03]),
                      "K (millions)", 15, 35,
                      valinit=p0["K"] / 1e6),
          "M": Slider(fig.add_axes([0.12, 0.10, 0.5, 0.03]),
                      "M (thousands)", -300, 300,
                      valinit=p0["M"] / 1e3)}
    start = RadioButtons(fig.add_axes([0.74, 0.10, 0.22, 0.12]),
                         ["Start 1970 census",
                          "Start 2024 census"])
    run_btn = Button(fig.add_axes([0.74, 0.26, 0.22, 0.06]),
                     "Run simulation")
    reset = Button(fig.add_axes([0.74, 0.34, 0.22, 0.05]),
                   "Fitted values")

    def params():
        return {"r": sl["r"].val, "K": sl["K"].val * 1e6,
                "M": sl["M"].val * 1e3}

    def simulate(event=None):
        p = params()
        ax.clear()
        style(ax)
        if "1970" in start.value_selected:
            t = np.linspace(0, c["t"].iloc[-1], 300)
            y = t + c["year_dec"][0]
            q1 = {"b": res["r1"], "d": 0}
            n1 = at_times(rate_v1, obs[0], q1, t)
            n2 = at_times(rate_v2, obs[0], p, t)
            s1 = at_times(rate_v1, obs[0], q1, c["t"])
            s2 = at_times(rate_v2, obs[0], p, c["t"])
            l1, = ax.plot([], [], color=COLORS[0], label="V1")
            l2, = ax.plot([], [], color=COLORS[1], label="V2")
            ax.set_xlim(1968, 2026)
            ax.set_ylim(0, max(n1.max(), n2.max()) / 1e6 * 1.05)
            for k in range(10, 301, 10):          # draw the run
                l1.set_data(y[:k], n1[:k] / 1e6)
                l2.set_data(y[:k], n2[:k] / 1e6)
                plt.pause(0.01)
            ax.axvline(c["year_dec"][~test].iloc[-1], color=GRAY,
                       linestyle="--", linewidth=1)
            info.set_text(
                "Test years 2015-2024\n"
                f"V2 MAPE  {mape(obs[test], s2[test]):.2f}%\n"
                f"V1 MAPE  {mape(obs[test], s1[test]):.2f}%\n"
                f"V2 2024  {s2[-1]:,.0f}\n"
                f"V2 N*    {equilibrium(p) or 0:,.0f}")
        else:
            years = np.linspace(c["year_dec"].iloc[-1], 2050, 200)
            ax.plot(years, project(p, c, years) / 1e6,
                    color=COLORS[1], label="V2")
            N = project(p, c, YEARS)
            info.set_text("V2 projection\n" + "\n".join(
                f"{y}  {x:,.0f}" for y, x in zip(YEARS, N)))
        ax.plot(c["year_dec"], obs / 1e6, "ko", ms=4,
                label="Census")
        ax.set_xlabel("Year")
        ax.set_ylabel("Population (millions)")
        ax.legend(frameon=False, loc="upper left")
        fig.canvas.draw_idle()

    def fitted(event):
        sl["r"].set_val(p0["r"])
        sl["K"].set_val(p0["K"] / 1e6)
        sl["M"].set_val(p0["M"] / 1e3)

    run_btn.on_clicked(simulate)
    reset.on_clicked(fitted)
    fig.suptitle("CALABARZON population simulator (the same "
                 "model and Euler code as this file)")
    simulate()
    plt.show()


# ---- Data copy: used when the data/ folder is not present ---
def read_table(path, rows, cols):
    """The CSV file if it exists, else the copy in this file."""
    if os.path.exists(path):
        return pd.read_csv(path)
    return pd.DataFrame(rows, columns=cols)


# PSA census counts (data/calabarzon_census.csv; sources there)
CCOLS = ["year", "census_date"] + AREAS + ["total"]
CENSUS_ROWS = [
    (1970, "1970-05-06", 926308, 520180, 699736, 825859,
     77006, 307238, 3356327),
    (1975, "1975-05-01", 1032009, 628321, 803750, 933566,
     92336, 414192, 3904174),
    (1980, "1980-05-01", 1174201, 771320, 973104, 1021397,
     107880, 555533, 4603435),
    (1990, "1990-05-01", 1476783, 1152534, 1370232, 1221831,
     150624, 977448, 6349452),
    (1995, "1995-09-01", 1658567, 1610324, 1631082, 1359992,
     177750, 1312489, 7750204),
    (2000, "2000-05-01", 1905348, 2063161, 1965872, 1482955,
     196075, 1707218, 9320629),
    (2007, "2007-08-01", 2245869, 2856765, 2473530, 1646510,
     236390, 2298691, 11757755),
    (2010, "2010-05-01", 2377395, 3090691, 2669847, 1740638,
     246392, 2484840, 12609803),
    (2015, "2015-08-01", 2694335, 3678301, 3035081, 1856582,
     266248, 2884227, 14414774),
    (2020, "2020-05-01", 2908494, 4344829, 3382193, 1950459,
     278924, 3330143, 16195042),
    (2024, "2024-07-01", 2994795, 4573884, 3687345, 1980338,
     280331, 3416541, 16933234),
]

# PSA registered births and deaths, CALABARZON, by usual residence
# (data/calabarzon_vital_stats.csv; sources there)
VCOLS = ["year", "births", "deaths"]
VITAL_ROWS = [
    (2015, 260339, 80778), (2016, 251344, 82764),
    (2017, 248401, 84971), (2018, 248297, 85816),
    (2019, 248125, 91969), (2020, 232606, 94898),
    (2021, 204333, 138298), (2022, 216792, 98590),
    (2023, 217906, 103287), (2024, 205232, 105239),
]


if __name__ == "__main__":
    import sys
    if "--app" in sys.argv:          # interactive simulator
        app()
    else:                            # every result of the paper
        results = run()
        report(results)
        all_results(results)
        if not verify():
            sys.exit(1)
