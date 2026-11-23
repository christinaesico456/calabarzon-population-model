"""
exact.py
Exact (analytical) solutions and equilibrium for the population models.

These are used to verify the numerical solvers in solvers.py.
"""

import numpy as np


def exact_v1(t, N0, params):
    """
    Exact solution of V1: dN/dt = (b - d) * N

    Formula: N(t) = N0 * e^((b - d) * t)

    Parameters
    ----------
    t : numpy array
        Time points (years).
    N0 : float
        Population at t = 0 (persons).
    params : dict
        params["b"] : birth rate per person (1/year)
        params["d"] : death rate per person (1/year)

    Returns
    -------
    numpy array
        Exact population at each time point (persons).
    """
    b = params["b"]
    d = params["d"]

    return N0 * np.exp((b - d) * t)


def exact_logistic(t, N0, params):
    """
    Exact solution of V2 when there is no migration (M = 0):
    dN/dt = r * N * (1 - N/K)

    Formula: N(t) = K / (1 + ((K - N0) / N0) * e^(-r * t))

    Parameters
    ----------
    t : numpy array
        Time points (years).
    N0 : float
        Population at t = 0 (persons).
    params : dict
        params["r"] : intrinsic growth rate (1/year)
        params["K"] : carrying capacity (persons)
        params["M"] : net migration (persons/year), must be 0

    Returns
    -------
    numpy array
        Exact population at each time point (persons).
    """
    r = params["r"]
    K = params["K"]
    M = params["M"]

    # This formula is only correct when there is no migration
    if M != 0:
        raise ValueError("exact_logistic only applies when M = 0.")

    return K / (1 + ((K - N0) / N0) * np.exp(-r * t))


def equilibrium_v2(params):
    """
    Stable equilibrium of V2: the population where dN/dt = 0.

    Formula: N* = (K/2) * [1 + sqrt(1 + 4M / (rK))]

    M = 0      gives N* = K
    M > 0      gives N* > K
    M < 0      gives N* < K
    M < -rK/4  gives no equilibrium at all: dN/dt < 0 for every N, so the
               population keeps declining (the solvers stop it at 0, which is
               a numerical boundary, not an equilibrium)

    dN/dt = 0 has a second root, (K/2) * [1 - sqrt(1 + 4M / (rK))], which is
    UNSTABLE. It is a positive population only when M < 0; see equilibrium_v2_lower.

    Parameters
    ----------
    params : dict
        params["r"] : intrinsic growth rate (1/year)
        params["K"] : carrying capacity (persons)
        params["M"] : net migration (persons/year)

    Returns
    -------
    float or None
        Equilibrium population (persons), or None if no equilibrium exists.
    """
    r = params["r"]
    K = params["K"]
    M = params["M"]

    # The value inside the square root
    inside_sqrt = 1 + 4 * M / (r * K)

    # Negative inside the square root: no real equilibrium (collapse)
    if inside_sqrt < 0:
        return None

    return (K / 2) * (1 + np.sqrt(inside_sqrt))


def equilibrium_v2_lower(params):
    """
    Unstable (lower) equilibrium of V2, the second root of dN/dt = 0.

    Formula: N_low = (K/2) * [1 - sqrt(1 + 4M / (rK))]

    It is a positive population only when -rK/4 <= M < 0. It is a threshold
    (three different things, kept separate):
      1. N_low itself: an UNSTABLE EQUILIBRIUM of the equation (dN/dt = 0 there).
         Why unstable: the slope of dN/dt there, r * (1 - 2 N_low / K), is
         positive, so a small step away from N_low keeps growing.
      2. Trajectories: start above N_low (and below N*): N grows toward the
         stable N*. Start below N_low: dN/dt < 0 for every N between 0 and
         N_low (natural increase is smaller than the loss |M|), so N keeps
         DECLINING. The equation has no equilibrium at 0: at N = 0,
         dN/dt = M < 0, so the exact solution would reach 0 in finite time
         and then go negative (meaningless for a population).
      3. The solvers' boundary: euler_solve and rk4_solve stop any value
         below 0 at 0 (src/solvers.py). This is a NUMERICAL STOPPING RULE
         added by the program, not an equilibrium of the equation.

    Parameters
    ----------
    params : dict
        params["r"], params["K"], params["M"] as in equilibrium_v2.

    Returns
    -------
    float or None
        N_low (persons), or None if M >= 0 (the root is 0 or negative, so there
        is no threshold) or M < -rK/4 (no real equilibrium at all).
    """
    r = params["r"]
    K = params["K"]
    M = params["M"]

    inside_sqrt = 1 + 4 * M / (r * K)

    if M >= 0 or inside_sqrt < 0:
        return None

    return (K / 2) * (1 - np.sqrt(inside_sqrt))