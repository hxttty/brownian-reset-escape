"""Arbitrary-start Brownian escape. Run with Python 3.9+ (standard library)."""

import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction

from verify import cosh_bounds, lattice_means, mean_ratio, optimal_rate, require, slope_sign


def bisect(fn, left, right, steps=70):
    fl, fr = fn(left), fn(right)
    if fl == 0:
        return left
    if fr == 0:
        return right
    require(fl * fr < 0, f"root not bracketed in [{left}, {right}]")
    for _ in range(steps):
        mid = (left + right) / 2
        if mid == left or mid == right:
            break
        fm = fn(mid)
        if fm == 0:
            return mid
        if (fm < 0) == (fl < 0):
            left = mid
        else:
            right = mid
    return (left + right) / 2


def local_wait(u, q):
    return (q - (1 + u) / 6) / 2


def upper_root(u):
    return (1 + u + math.sqrt((9 + 14 * u + 9 * u * u) / 15)) / 2


def coefficient(u, q, n):
    # E[v^(2n)] is S_n/((n+1)(2n+1)). This form also works with Fraction.
    prev = 1 + sum(u ** j for j in range(1, n))
    return (prev + u ** n) / ((n + 1) * (2 * n + 1)) + 2 * local_wait(u, q) * prev - q ** n


U_ALG = (11 - 4 * math.sqrt(7)) / 3
U_T = bisect(lambda u: coefficient(u, upper_root(u), 3), 0.0, U_ALG)


def series_contact(u, q, s):
    """G/s^2 and its derivative in s from the convergent even-power series."""
    value = derivative = 0.0
    for n in range(17, 1, -1):
        derivative = derivative * s + value
        value = value * s + coefficient(u, q, n) / math.factorial(2 * n)
    return value, derivative


def ratio_term(d, b, z):
    """C*cosh(bz)/(cosh(z)-cosh(dz)), evaluated without large exponentials."""
    return ((1 - d * d) / 2 * math.exp(-(1 - b) * z) * (1 + math.exp(-2 * b * z))
            / (math.expm1(-(1 - d) * z) * math.expm1(-(1 + d) * z)))


def inv_expm1(x):
    return 0.0 if x > 700 else 1 / math.expm1(x)


def fermi(x):
    t = math.exp(-x)
    return t / (1 + t)


def envelope(d, b, z):
    return ratio_term(d, b, z) - 1 / z ** 2


def envelope_prime(d, b, z):
    ld = (-(1 - b) - 2 * b * fermi(2 * b * z)
          - (1 - d) * inv_expm1((1 - d) * z) - (1 + d) * inv_expm1((1 + d) * z))
    return ratio_term(d, b, z) * ld + 2 / z ** 3


def threshold_contact(d):
    """Return q_c and z_c. z=0 and z=infinity denote limiting endpoints."""
    u = d * d
    if u <= U_T:
        return upper_root(u), 0.0
    if u >= 0.2:
        return 1.0, math.inf
    m = (1 + u) / 6

    def contact_at(z):
        if z <= 1.5:
            def test(q):
                return series_contact(u, q, z * z)[0]
        else:
            def test(q):
                return local_wait(u, q) - envelope(d, math.sqrt(q), z)
        if test(1.0) >= 0:
            return None
        q = bisect(test, m, 1.0)
        if z <= 1.5:
            slope = series_contact(u, q, z * z)[1]
        else:
            slope = -envelope_prime(d, math.sqrt(q), z)
        return q, slope

    def sign_of_slope(z):
        result = contact_at(z)
        # Until Q(z) enters the physical strip it is on the left of its
        # unique physical minimum. To the right Q approaches 1 from below.
        return -1.0 if result is None else result[1]

    hi = 2.0
    while sign_of_slope(hi) <= 0:
        hi *= 2
        require(hi < 1e7, "finite contact not resolved at double precision")
    z = bisect(sign_of_slope, 0.0, hi)
    return contact_at(z)[0], z


def log_slope(d, b, z, a):
    """Derivative of log R in z, stable at small and very large rates."""
    if z < 0.5:
        return slope_sign(d, b, z) / z + 2 * a * z / (1 + a * z * z)
    return ((1 - b) + (1 - d) * inv_expm1((1 - d) * z)
            + (1 + d) * inv_expm1((1 + d) * z)
            + 2 * b * fermi(2 * b * z) - 2 / (z * (1 + a * z * z)))


def stationary(d, b, a):
    # Beyond this upper bound the constant 1-b alone dominates the only
    # negative term in the large-z formula for the logarithmic derivative.
    upper = (2 / (a * (1 - b))) ** (1 / 3) + 2 if a > 0 else 2 / (1 - b) + 2
    grid = [math.exp(math.log(1e-5) + (math.log(upper) - math.log(1e-5)) * i / 550)
            for i in range(551)]
    last = grid[0]
    before = log_slope(d, b, last, a)
    roots = []
    for z in grid[1:]:
        now = log_slope(d, b, z, a)
        if (now < 0) != (before < 0):
            root = bisect(lambda x: log_slope(d, b, x, a), last, z)
            roots.append((root, "min" if before < 0 else "max"))
        last, before = z, now
    return roots


def both_wells(d, b, a):
    wells = [z for z, kind in stationary(d, b, a) if kind == "min"]
    require(len(wells) == 2, f"two positive wells missing at a={a}")
    return [(z, mean_ratio(d, b, z*z, a)) for z in wells]


def coexistence(d, b, alo, ahi):
    def difference(a):
        low, high = both_wells(d, b, a)
        return high[1] - low[1]
    a = bisect(difference, alo, ahi)
    return a, both_wells(d, b, a)


def decimal_crosscheck(d, b, a, zs):
    # Direct original hyperbolic formula at 65-digit precision, independent
    # of the exponentially rescaled implementation of the mean and derivative.
    with localcontext() as ctx:
        ctx.prec = 65
        d, b, a = map(lambda x: Decimal(str(x)), (d, b, a))
        def cosh(x):
            return (x.exp() + (-x).exp()) / 2
        def sinh(x):
            return (x.exp() - (-x).exp()) / 2
        values = []
        slopes = []
        for z in zs:
            z = Decimal(str(z))
            delta = cosh(z) - cosh(d*z)
            ratio = (1 + a*z*z)*2*delta / ((1-d*d)*z*z*cosh(b*z))
            slope = ((sinh(z)-d*sinh(d*z))/delta - b*sinh(b*z)/cosh(b*z)
                     - 2/(z*(1+a*z*z)))
            values.append(ratio)
            slopes.append(abs(slope))
        return float(abs(values[0]-values[1])), float(max(slopes))


def rational_example():
    d, b, a, z = map(Fraction, ("0.4", "0.999", "0.405", "16"))
    u, q = d*d, b*b
    c = (1-u)/2
    cl, ch = cosh_bounds(z)
    dl, dh = cosh_bounds(d*z)
    bl, bh = cosh_bounds(b*z)
    fac = (a+1/z**2)/c
    lo, hi = fac*(cl-dh)/bh, fac*(ch-dl)/bl
    lo_claim, hi_claim = Fraction("0.989"), Fraction("0.99")
    require(lo_claim < lo < hi < hi_claim and local_wait(u,q) < a
            and coefficient(u,q,2) > 0, "off-origin rational certificate failed")
    return {"d": str(d), "b": str(b), "a": str(a), "s": int(z*z),
            "D2": str(coefficient(u,q,2)), "slope_at_zero": str(a-local_wait(u,q)),
            "ratio_certified_between": [str(float(lo_claim)), str(float(hi_claim))],
            "ratio_rounded": float((lo+hi)/2)}


def higher_point_scaling():
    """Solve the original derivative near the critical point in decimal arithmetic."""
    with localcontext() as ctx:
        ctx.prec = 65

        def qplus(u):
            return (1+u+((9+14*u+9*u*u)/15).sqrt())/2

        u = bisect(lambda v: coefficient(v, qplus(v), 3),
                   Decimal(0), Decimal("0.14"), steps=170)
        q = qplus(u)
        d, b = u.sqrt(), q.sqrt()
        a0, d4 = local_wait(u, q), coefficient(u, q, 4)

        def hyperbolic(x):
            pos, neg = x.exp(), (-x).exp()
            return (pos+neg)/2, (pos-neg)/2

        def derivative(s, wait):
            z = s.sqrt()
            c, sn = hyperbolic(z)
            cd, sd = hyperbolic(d*z)
            cb, sb = hyperbolic(b*z)
            return (sn-d*sd)/(c-cd) - b*sb/cb - 2/(z*(1+wait*s))

        rows = []
        for exponent in (8, 11, 14, 17):
            delta = Decimal(10) ** (-exponent)
            predicted = ((10080*delta/d4).ln()/3).exp()
            root = bisect(lambda s: derivative(s, a0-delta), predicted/2, 2*predicted)
            rows.append({"delta": str(delta), "rate": float(root),
                         "rate_over_cube_root_prediction": float(root/predicted)})
        error = [abs(row["rate_over_cube_root_prediction"]-1) for row in rows]
        require(error == sorted(error, reverse=True) and error[-1]<1e-3,
                "cube-root prediction did not converge")
        return rows


def verification():
    """Cross-check the arbitrary-start example independently of the JS certificate."""
    d, b = 0.6, 0.9999
    a, tied = coexistence(d, b, 0.237, 0.238)
    require(0.237406567249 < a < 0.237406567252, "coexistence wait")
    residual, slope = decimal_crosscheck(d, b, a, [z for z, _ in tied])
    require(max(residual, slope) < 2e-14, "65-digit evaluation at the computed roots")
    rows = []
    for cost in (0.237, a, 0.238):
        low, high = both_wells(d, b, cost)
        rows.append({"wait": cost, "slow_rate": low[0]**2, "fast_rate": high[0]**2,
                     "slow_mean": low[1], "fast_mean": high[1]})
    require(rows[0]["fast_mean"] < rows[0]["slow_mean"] and
            rows[-1]["fast_mean"] > rows[-1]["slow_mean"], "ordering must reverse")
    grids = {}
    for cells in (20000, 40000):
        start = round((1+d)*cells/2)
        reset = round((1-b)*cells/2)
        baseline = (1-d*d)/2
        gaps = []
        for row in rows:
            low, high = [lattice_means(cells, reset, row[key], row["wait"])[start]/baseline
                         for key in ("slow_rate", "fast_rate")]
            gaps.append(high-low)
        require(gaps[0] < 0 < gaps[-1] and abs(gaps[1]) < 1e-8, "discrete comparison")
        grids[cells] = gaps
    qt = upper_root(U_T)
    d4 = coefficient(U_T, qt, 4)
    require(abs(coefficient(U_T, qt, 2)) < 1e-14 and
            abs(coefficient(U_T, qt, 3)) < 1e-14 and d4 > 0, "higher-order point")
    q, z = threshold_contact(0.4)
    require(abs(z*z-136.4846736945) < 1e-7, "off-origin phase boundary")
    return {"higher_point": {"d": math.sqrt(U_T), "b": math.sqrt(qt),
                             "wait": local_wait(U_T, qt), "D4": d4},
            "coexistence_wait": a, "comparison": rows,
            "decimal_equal_height_residual": residual, "decimal_abs_log_slope": slope,
            "lattice_fast_minus_slow": grids,
            "contact_at_d_0.4": {"q": q, "s": z*z}, "rational_example": rational_example(),
            "higher_point_scaling": higher_point_scaling()}


if __name__ == "__main__":
    print(json.dumps(verification(), indent=2, allow_nan=False))
