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

Run from the project folder:  python calabarzon_model.py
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
    c = pd.read_csv(path)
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
    v = pd.read_csv(path).dropna(subset=["births", "deaths"])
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
                     for k, p in cases.items()}}


def report(res):
    """Print the tables and save two column-width graphs."""
    c, cases = res["census"], res["cases"]
    test = (c["year"] > CAL_END).to_numpy()
    obs = c["total"].to_numpy()
    p = cases["V2-census"]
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


if __name__ == "__main__":
    report(run())
