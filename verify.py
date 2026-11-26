"""Reproduce the Brownian exit calculations. Python 3.9+, standard library only."""

import argparse
import json
import math
from fractions import Fraction


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def mean_ratio(d, b, s, wait=0.0):
    """Mean exit time / mean without resetting. The length unit is the half-width."""
    if not (0 <= d < 1 and 0 <= b < 1 and s >= 0 and wait >= 0):
        raise ValueError("positions must be interior and times/rates nonnegative")
    if s == 0:
        return 1.0
    z = math.sqrt(s)
    # This form also avoids subtracting two nearly equal hyperbolic cosines.
    left = -math.expm1(-(1 - d) * z)
    right = -math.expm1(-(1 + d) * z)
    log_growth = (1 - b) * z
    if log_growth > 700:
        log_ratio = (math.log(2) + math.log1p(wait * s) + log_growth
                     + math.log(left) + math.log(right) - math.log1p(-d * d)
                     - math.log(s) - math.log1p(math.exp(-2 * b * z)))
        return math.exp(log_ratio) if log_ratio < 709 else math.inf
    return (2 * (1 + wait * s) * math.exp(log_growth) * left * right
            / ((1 - d * d) * s * (1 + math.exp(-2 * b * z))))


def coth_remainder(x):
    """x coth(x) - 1 with a stable small-x limit."""
    if x < 0.01:
        u = x * x
        return u * (1 / 3 + u * (-1 / 45 + u * (2 / 945 - u / 4725)))
    return x / math.tanh(x) - 1


def slope_sign(d, b, z):
    """z times the derivative of log(mean) in z, with zero waiting time."""
    return (coth_remainder((1 + d) * z / 2) + coth_remainder((1 - d) * z / 2)
            - b * z * math.tanh(b * z))


def optimal_rate(d, b):
    if 6 * b * b <= 1 + d * d:
        return 0.0
    lo, hi = 0.0, 1.0
    while slope_sign(d, b, hi) < 0:
        hi *= 2
    for _ in range(75):
        mid = (lo + hi) / 2
        if slope_sign(d, b, mid) < 0:
            lo = mid
        else:
            hi = mid
    return ((lo + hi) / 2) ** 2


def lattice_means(cells, reset_node, rate, wait):
    """Solve the backward equations of a nearest-neighbour walk on [-1,1].

    Returns the mean at every lattice point, with absorption at both endpoints.
    Uses no Brownian first-passage transform or hyperbolic function.
    """
    if not 0 < reset_node < cells:
        raise ValueError("the reset site must be inside the interval")
    jump = (cells / 2) ** 2
    diag = 2 * jump + rate
    n = cells - 1
    upper = [0.0] * n
    rhs = [0.0] * n
    upper[0] = -jump / diag
    rhs[0] = 1 / diag
    for i in range(1, n):
        pivot = diag + jump * upper[i - 1]
        upper[i] = -jump / pivot
        rhs[i] = (1 + jump * rhs[i - 1]) / pivot
    for i in range(n - 2, -1, -1):
        rhs[i] -= upper[i] * rhs[i + 1]
    factor = (1 + rate * wait) / (1 - rate * rhs[reset_node - 1])
    return [0.0] + [factor * v for v in rhs] + [0.0]


def cosh_bounds(x, n=48):
    """Exact rational bounds using a geometric majorant for the Taylor tail."""
    x2 = x * x
    term = total = Fraction(1)
    for j in range(1, n + 1):
        term *= x2 / ((2 * j) * (2 * j - 1))
        total += term
    first_omitted = term * x2 / ((2 * n + 2) * (2 * n + 1))
    tail_ratio = x2 / ((2 * n + 4) * (2 * n + 3))
    require(tail_ratio < 1, "increase the Taylor order")
    return total, total + first_omitted / (1 - tail_ratio)


def exact_witness():
    b = Fraction(99, 100)
    wait = Fraction(5, 12)
    derivative = wait + Fraction(1, 12) - b * b / 2
    require(derivative == Fraction(199, 20000), "wrong rare-reset slope")
    result = {"derivative_at_zero": str(derivative)}
    for z, lower, upper in [(1, "1.00478", "1.00479"), (8, "0.93596", "0.93597")]:
        z = Fraction(z)
        low_n, high_n = cosh_bounds(z)
        low_d, high_d = cosh_bounds(b * z)
        scale = 2 * (wait + 1 / (z * z))
        bounds = (scale * (low_n - 1) / high_d, scale * (high_n - 1) / low_d)
        require(Fraction(lower) < bounds[0] <= bounds[1] < Fraction(upper),
                "rational enclosure missed the claimed range")
        result["rate_" + str(z * z)] = {"proved_open_interval": [lower, upper],
                                        "ratio": float(sum(bounds) / 2)}
    return result


def verification():
    witness = exact_witness()
    grid_errors = {}
    for cells in (400, 800, 1600):
        worst_relative = 0.0
        for d in (0.0, 0.2, 0.5, 0.84):
            i = round((1 + d) * cells / 2)
            for b in (0.0, 0.25, 0.50, 0.80, 0.99):
                j = round((1 - b) * cells / 2)
                for s in (0, 0.25, 1, 10, 64):
                    for wait in (0, 5 / 12):
                        walk = lattice_means(cells, j, s, wait)[i]
                        brownian = (1 - d * d) / 2 * mean_ratio(d, b, s, wait)
                        worst_relative = max(worst_relative, abs(walk / brownian - 1))
        grid_errors[cells] = worst_relative
    require(grid_errors[400] / grid_errors[800] > 3.9
            and grid_errors[800] / grid_errors[1600] > 3.9,
            "grid refinement did not show second-order convergence")
    require(grid_errors[1600] < 4e-5, "continuum/lattice discrepancy")

    # Check the predicted shape with direct evaluations of the mean, without
    # using the analytic derivative to count minima.
    rates = [0.0] + [10 ** (-3 + k / 24) for k in range(181)]
    count = 0
    for di in range(0, 20):
        for bi in range(0, 20):
            d, b = di / 20, bi / 20
            values = [mean_ratio(d, b, s) for s in rates]
            signs = [v > u for u, v in zip(values, values[1:])]
            if 6 * bi * bi > 400 + di * di:
                require(min(values) < 1 and not signs[0] and signs[-1],
                        "missing positive minimum")
                require(signs == sorted(signs), "extra turning point")
            else:
                require(all(signs), "mean should be strictly increasing")
            count += 1

    q_t = (1 + math.sqrt(3 / 5)) / 2
    # Infer a holding-time threshold directly from the discrete backward solver
    # on two sides of the predicted transition, using a finite scan of rates.
    lattice_thresholds = []
    for b in (0.92, 0.98):
        n = 800
        reset_node = round((1 - b) * n / 2)
        local = (b * b - 1 / 6) / 2
        rates_scanned = [10 ** (-1 + i / 24) for i in range(102)]
        waits = [(0.5 / lattice_means(n, reset_node, rate, 0)[n // 2] - 1) / rate
                 for rate in rates_scanned]
        best = max(range(len(waits)), key=waits.__getitem__)
        if b * b < q_t:
            require(best == 0 and abs(waits[best] - local) < 0.0002,
                    "continuous-branch lattice check failed")
        else:
            require(best > 0 and waits[best] > local + 0.02,
                    "finite-rate lattice advantage missing")
        lattice_thresholds.append({"b": b, "rare_reset_boundary": local,
                                   "largest_wait_on_rate_grid": waits[best],
                                   "rate_at_grid_maximum": rates_scanned[best]})
    comparison = []
    for x in (0.1, 0.2, 0.3, 0.4, 0.5):
        d, b = abs(2 * x - 1), 0.6
        s_star = optimal_rate(d, b)
        comparison.append({"x": x, "optimal_physical_rate": 2 * s_star,
                           "minimum_mean": x * (1 - x) * mean_ratio(d, b, s_star)})
    return {
        "critical_reset_distance_as_fraction_of_length": (1 - 1 / math.sqrt(6)) / 2,
        "all_starts_cutoff_as_fraction_of_length": (1 - 1 / math.sqrt(3)) / 2,
        "midpoint_tricritical": {"q": q_t, "dimensionless_wait": (q_t - 1 / 6) / 2,
                                "nearest_wall_fraction": (1 - math.sqrt(q_t)) / 2},
        "exact_waiting_time_example": witness,
        "instantaneous_curves_checked": count,
        "lattice_comparisons_per_resolution": 200,
        "max_relative_lattice_error": grid_errors,
        "midpoint_wait_threshold_lattice_checks": lattice_thresholds,
        "abundo_table_8_settings_L1_Dhalf_xR_point2": comparison,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    print(json.dumps(verification(), indent=2))
