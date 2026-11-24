"""
calibration.py
Calibration of V1 and V2 and the error measures (Step 11).

Calibration: find the parameter values that make the model closest to the
census, by minimizing SSE = sum of (N_model - N_census)^2 with
scipy.optimize.curve_fit.

Fallback decision (group, October 13, 2026): births and deaths for 1970 to
2014 are not available online, so M cannot come from the balancing equation.
Instead M is fitted together with r and K from the census.
  V1: fits r = b - d (one number, the net growth rate; b and d are not
      estimated separately)
  V2: fits r, K, and M (three numbers, fitted together)

r, K and M are strongly correlated with each other (see calibrate_v2), so the
census fixes their combination, not each one separately. They are descriptive
fitted values, not measured demographic rates.

The model values come from the Euler solution (solve_at_times), the same
method used everywhere else in the project.
"""

import numpy as np
from scipy.optimize import curve_fit

from src.models import rate_v1, rate_v2
from src.solvers import solve_at_times


def sse(observed, simulated):
    """Sum of squared errors (persons^2). This is what calibration makes as small as possible."""
    return np.sum((simulated - observed) ** 2)


def rmse(observed, simulated):
    """Root mean square error (persons): the typical size of the error."""
    return np.sqrt(np.mean((simulated - observed) ** 2))


def mape(observed, simulated):
    """Mean absolute percentage error (%): the typical error as a percent of the census."""
    return np.mean(np.abs((simulated - observed) / observed)) * 100


def calibrate_v1(t_data, N_data, N0, dt, r_guess):
    """
    Find the V1 growth rate r = b - d that best fits the census (smallest SSE).

    In V1, dN/dt = (b - d) N, only the difference b - d matters. So the fitted
    rate is passed to rate_v1 as b, with d = 0.

    Parameters
    ----------
    t_data : numpy array
        Census times (years since the first census).
    N_data : numpy array
        Census populations (persons).
    N0 : float
        Population at t = 0 (persons), the first census.
    dt : float
        Euler time step (years).
    r_guess : float
        Where curve_fit starts searching (per year).

    Returns
    -------
    dict
        r (per year) and r_se (its standard error, per year).
    """

    # curve_fit needs a function of the form f(t, r)
    def model(t, r):
        params = {"b": r, "d": 0}
        return solve_at_times(rate_v1, N0, params, t, dt)

    best, covariance = curve_fit(model, t_data, N_data, p0=[r_guess])

    return {"r": best[0], "r_se": np.sqrt(covariance[0, 0])}


def calibrate_v2(t_data, N_data, N0, dt, r_guess, K_guess, M_guess):
    """
    Find r, K, and M for V2 that best fit the census (smallest SSE).

    Parameters
    ----------
    t_data : numpy array
        Census times (years since the first census).
    N_data : numpy array
        Census populations (persons).
    N0 : float
        Population at t = 0 (persons), the first census.
    dt : float
        Euler time step (years).
    r_guess, K_guess, M_guess : float
        Where curve_fit starts searching. They do not decide the answer,
        they only need to be in a sensible range.

    Returns
    -------
    dict
        r, K, M, and r_se, K_se, M_se (standard errors from curve_fit: how
        uncertain each fitted value is, in the same units as the value).
        covariance  : 3 x 3 covariance matrix of (r, K, M) from curve_fit
        correlation : 3 x 3 correlation matrix of (r, K, M), values from -1 to 1.
                      Close to -1 or +1 means two values can trade off against
                      each other and still fit the census almost equally well.
    """

    # curve_fit needs a function of the form f(t, r, K, M).
    # N0 and dt are fixed, so this small function passes them along.
    def model(t, r, K, M):
        params = {"r": r, "K": K, "M": M}
        return solve_at_times(rate_v2, N0, params, t, dt)

    # bounds: r and K must stay positive while curve_fit searches;
    # M can be negative (more people leaving than arriving).
    # x_scale="jac": r (about 0.03), K (about 20 million), and M (about
    # 100,000) have very different sizes, so curve_fit scales its steps.
    best, covariance = curve_fit(model, t_data, N_data,
                                 p0=[r_guess, K_guess, M_guess],
                                 bounds=([0, 0, -np.inf], [np.inf, np.inf, np.inf]),
                                 x_scale="jac")

    # Standard error = square root of the diagonal of the covariance matrix
    standard_errors = np.sqrt(np.diag(covariance))

    # Correlation = covariance divided by the two standard errors
    # (np.outer makes the table se_i * se_j for every pair i, j)
    correlation = covariance / np.outer(standard_errors, standard_errors)

    return {"r": best[0], "K": best[1], "M": best[2],
            "r_se": standard_errors[0], "K_se": standard_errors[1], "M_se": standard_errors[2],
            "covariance": covariance, "correlation": correlation}


def parameters_from_vital_stats(periods, census):
    """
    V2-PSA: r and K for V2 from OBSERVED natural increase (PSA births and
    deaths), not from fitting the census curve.

    In V2, natural increase per person is
        g = r * (1 - N/K) = r - (r/K) * N
    which is a straight line in N: intercept r, slope -r/K. For each census
    period with births and deaths we know
        g = (births - deaths) / (years * average population)
    so a straight line through the points (N, g) gives
        r = intercept,   K = -intercept / slope.
    With two periods the line goes exactly through both points.

    Parameters
    ----------
    periods : pandas DataFrame
        From net_migration_by_period: start_year, end_year, length_years,
        natural_increase (persons in the period), M_per_year.
    census : pandas DataFrame
        From load_census: year and total, to get the population at the start
        and end of each period.

    Returns
    -------
    dict
        r (per year), K (persons), and the points used:
        N_avg (average population of each period, persons) and
        g (observed natural increase per person per year).
    """
    if len(periods) < 2:
        raise ValueError("parameters_from_vital_stats needs at least two periods with births and deaths.")

    N_avg = []
    g = []
    for i in periods.index:
        row = periods.loc[i]
        pop_start = census.loc[census["year"] == row["start_year"], "total"].iloc[0]
        pop_end = census.loc[census["year"] == row["end_year"], "total"].iloc[0]
        average = (pop_start + pop_end) / 2

        N_avg.append(average)
        g.append(row["natural_increase"] / row["length_years"] / average)

    # Straight line g = slope * N + intercept (np.polyfit with degree 1)
    slope, intercept = np.polyfit(N_avg, g, 1)

    # A carrying capacity needs growth per person to FALL as N grows (slope < 0)
    if slope >= 0 or intercept <= 0:
        raise ValueError("Natural increase per person does not fall as N grows, "
                         "so r and K cannot be found from these periods.")

    return {"r": intercept, "K": -intercept / slope,
            "N_avg": np.array(N_avg), "g": np.array(g)}
