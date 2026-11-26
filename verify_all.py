"""Self-contained verification suite for the manuscript:
'Global Phase Boundaries and Positive-Rate Switching for One-Dimensional
Brownian Escape under Single-Site Stochastic Resetting with Waiting Times'.

Python 3.9+ standard library only (zero external dependencies).
Verifies:
  1. Exact rational witness at midpoint d=0, b=99/100, a=5/12 (Corollary 3.3).
  2. Exact rational counterexample to local Landau theory at d=2/5, b=999/1000,
     a=81/200, s=256 (Proposition 3.5).
  3. 65-digit Decimal verification of the cube-root scaling law at (d_t, b_t)
     (Proposition 3.4, Table 2).
  4. Finite-contact phase boundary and endpoint asymptotics (Theorem 3.6, Table 3).
  5. Near-wall coexistence asymptotics at d=0.6 (Theorem 4.2, Table 4).
  6. Outward-rounded 10^-42 BigInt interval-arithmetic certificate for the
     positive-to-positive switch at (d, b) = (0.6, 0.9999) (Theorem 5.1, Table 5).
  7. Independent tridiagonal lattice-walk verification at N=400,800,1600 and
     N=20000,40000 (Section 5.2, Table 6).
"""

import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction


def require(condition, message):
    if not condition:
        raise AssertionError(message)


# ---------------------------------------------------------------------------
# 1. Floating-point evaluation and bisection utilities
# ---------------------------------------------------------------------------

def mean_ratio(d, b, s, a=0.0):
    if s == 0:
        return 1.0
    z = math.sqrt(s)
    left = -math.expm1(-(1 - d) * z)
    right = -math.expm1(-(1 + d) * z)
    growth = (1 - b) * z
    if growth > 700:
        lr = (math.log(2) + math.log1p(a * s) + growth + math.log(left)
              + math.log(right) - math.log1p(-d * d) - math.log(s)
              - math.log1p(math.exp(-2 * b * z)))
        return math.exp(lr) if lr < 709 else math.inf
    return (2 * (1 + a * s) * math.exp(growth) * left * right
            / ((1 - d * d) * s * (1 + math.exp(-2 * b * z))))


def coth_rem(x):
    if x < 0.01:
        u = x * x
        return u * (1 / 3 + u * (-1 / 45 + u * (2 / 945 - u / 4725)))
    return x / math.tanh(x) - 1


def slope_sign_zero_wait(d, b, z):
    return (coth_rem((1 + d) * z / 2) + coth_rem((1 - d) * z / 2)
            - b * z * math.tanh(b * z))


def inv_expm1(x):
    return 0.0 if x > 700 else 1.0 / math.expm1(x)


def fermi(x):
    t = math.exp(-x)
    return t / (1.0 + t)


def log_slope(d, b, z, a):
    if z < 0.5:
        return slope_sign_zero_wait(d, b, z) / z + 2 * a * z / (1 + a * z * z)
    return ((1 - b) + (1 - d) * inv_expm1((1 - d) * z)
            + (1 + d) * inv_expm1((1 + d) * z)
            + 2 * b * fermi(2 * b * z) - 2 / (z * (1 + a * z * z)))


def bisect(fn, lo, hi, steps=80):
    flo, fhi = fn(lo), fn(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    require(flo * fhi < 0, f"root not bracketed in [{lo}, {hi}]")
    for _ in range(steps):
        mid = (lo + hi) / 2
        if mid == lo or mid == hi:
            break
        fm = fn(mid)
        if fm == 0:
            return mid
        if (fm < 0) == (flo < 0):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def local_wait(u, q):
    return (q - (1 + u) / 6) / 2


def upper_root(u):
    return (1 + u + math.sqrt((9 + 14 * u + 9 * u * u) / 15)) / 2


def coeff_Dn(u, q, n):
    prev = 1 + sum(u ** j for j in range(1, n))
    return (prev + u ** n) / ((n + 1) * (2 * n + 1)) + 2 * local_wait(u, q) * prev - q ** n


U_ALG = (11 - 4 * math.sqrt(7)) / 3
U_T = bisect(lambda u: coeff_Dn(u, upper_root(u), 3), 0.0, U_ALG)


# ---------------------------------------------------------------------------
# 2. Exact rational witnesses (Corollary 3.3 & Proposition 3.5)
# ---------------------------------------------------------------------------

def cosh_frac_bounds(x, n=48):
    x2 = x * x
    term = total = Fraction(1)
    for j in range(1, n + 1):
        term *= x2 / ((2 * j) * (2 * j - 1))
        total += term
    first_omitted = term * x2 / ((2 * n + 2) * (2 * n + 1))
    ratio = x2 / ((2 * n + 4) * (2 * n + 3))
    require(ratio < 1, "increase Taylor order")
    return total, total + first_omitted / (1 - ratio)


def verify_rational_witnesses():
    # Midpoint witness: d=0, b=99/100, a=5/12
    b0, a0 = Fraction(99, 100), Fraction(5, 12)
    slope0 = a0 + Fraction(1, 12) - b0 * b0 / 2
    require(slope0 == Fraction(199, 20000), "midpoint slope mismatch")
    mid_out = {"slope_at_zero": str(slope0)}
    for z_int, lo_s, hi_s in [(1, "1.00478", "1.00479"), (8, "0.93596", "0.93597")]:
        z = Fraction(z_int)
        ln, hn = cosh_frac_bounds(z)
        ld, hd = cosh_frac_bounds(b0 * z)
        scale = 2 * (a0 + 1 / (z * z))
        lo, hi = scale * (ln - 1) / hd, scale * (hn - 1) / ld
        require(Fraction(lo_s) < lo <= hi < Fraction(hi_s), "midpoint witness failed")
        mid_out[f"s_{z_int*z_int}"] = [lo_s, hi_s, float((lo + hi) / 2)]

    # Off-origin counterexample: d=2/5, b=999/1000, a=81/200, s=256 (z=16)
    d, b, a, z = map(Fraction, ("0.4", "0.999", "0.405", "16"))
    u, q = d * d, b * b
    c = (1 - u) / 2
    cl, ch = cosh_frac_bounds(z)
    dl, dh = cosh_frac_bounds(d * z)
    bl, bh = cosh_frac_bounds(b * z)
    fac = (a + 1 / (z * z)) / c
    lo, hi = fac * (cl - dh) / bh, fac * (ch - dl) / bl
    d2 = coeff_Dn(u, q, 2)
    sl = a - local_wait(u, q)
    require(sl == Fraction(15997, 6000000), "off-origin slope mismatch")
    require(d2 == Fraction(49345491997, 3000000000000), "off-origin D2 mismatch")
    require(Fraction("0.989") < lo < hi < Fraction("0.990"), "off-origin ratio failed")
    return {
        "midpoint_witness": mid_out,
        "off_origin_counterexample": {
            "slope_at_zero": str(sl),
            "D2": str(d2),
            "certified_interval": ["0.989", "0.990"],
            "midpoint_value": float((lo + hi) / 2),
        },
    }


# ---------------------------------------------------------------------------
# 3. 65-digit cube-root scaling verification (Proposition 3.4, Table 2)
# ---------------------------------------------------------------------------

def verify_cube_root_scaling():
    with localcontext() as ctx:
        ctx.prec = 65

        def qplus(u):
            return (1 + u + ((9 + 14 * u + 9 * u * u) / 15).sqrt()) / 2

        u = bisect(lambda v: coeff_Dn(v, qplus(v), 3), Decimal(0), Decimal("0.14"), steps=170)
        q = qplus(u)
        d, b = u.sqrt(), q.sqrt()
        a0, d4 = local_wait(u, q), coeff_Dn(u, q, 4)

        def hyp(x):
            p, m = x.exp(), (-x).exp()
            return (p + m) / 2, (p - m) / 2

        def deriv(s, wait):
            z = s.sqrt()
            c, sn = hyp(z)
            cd, sd = hyp(d * z)
            cb, sb = hyp(b * z)
            return (sn - d * sd) / (c - cd) - b * sb / cb - 2 / (z * (1 + wait * s))

        rows = []
        for exp in (8, 11, 14, 17):
            delta = Decimal(10) ** (-exp)
            pred = ((10080 * delta / d4).ln() / 3).exp()
            root = bisect(lambda s: deriv(s, a0 - delta), pred / 2, 2 * pred, steps=160)
            rows.append({"delta": f"1e-{exp}", "s_opt": float(root), "ratio": float(root / pred)})
        errs = [abs(r["ratio"] - 1) for r in rows]
        require(errs == sorted(errs, reverse=True) and errs[-1] < 1e-4, "cube-root convergence failed")
        return {"d_t": float(d), "b_t": float(b), "a_t": float(a0), "D4": float(d4), "rows": rows}


# ---------------------------------------------------------------------------
# 4. Finite-contact boundary & endpoint asymptotics (Theorem 3.6, Table 3)
# ---------------------------------------------------------------------------

def series_contact(u, q, s):
    val = der = 0.0
    for n in range(17, 1, -1):
        der = der * s + val
        val = val * s + coeff_Dn(u, q, n) / math.factorial(2 * n)
    return val, der


def ratio_term(d, b, z):
    return ((1 - d * d) / 2 * math.exp(-(1 - b) * z) * (1 + math.exp(-2 * b * z))
            / (math.expm1(-(1 - d) * z) * math.expm1(-(1 + d) * z)))


def envelope_prime(d, b, z):
    ld = (-(1 - b) - 2 * b * fermi(2 * b * z)
          - (1 - d) * inv_expm1((1 - d) * z) - (1 + d) * inv_expm1((1 + d) * z))
    return ratio_term(d, b, z) * ld + 2 / z ** 3


def finite_contact(d):
    u = d * d
    if u <= U_T:
        return upper_root(u), 0.0
    if u >= 0.2:
        return 1.0, math.inf
    m = (1 + u) / 6

    def at(z):
        if z <= 1.5:
            test = lambda q: series_contact(u, q, z * z)[0]
        else:
            test = lambda q: local_wait(u, q) - (ratio_term(d, math.sqrt(q), z) - 1 / z ** 2)
        if test(1.0) >= 0:
            return None
        q = bisect(test, m, 1.0)
        sl = series_contact(u, q, z * z)[1] if z <= 1.5 else -envelope_prime(d, math.sqrt(q), z)
        return q, sl

    def sgn(z):
        r = at(z)
        return -1.0 if r is None else r[1]

    hi = 2.0
    while sgn(hi) <= 0:
        hi *= 2
    z = bisect(sgn, 0.0, hi)
    return at(z)[0], z * z


def verify_contacts_and_endpoints():
    table = []
    for d in (0.32523, 0.35, 0.4, 0.44, 0.4472):
        q, s = finite_contact(d)
        table.append({"d": d, "b_c": math.sqrt(q), "s_c": s, "a0": local_wait(d * d, q)})
    require(abs(table[2]["s_c"] - 136.48467369) < 1e-6, "contact at d=0.4 mismatch")

    qt = upper_root(U_T)
    d4t = coeff_Dn(U_T, qt, 4)
    lower_end = []
    for du in (1e-3, 1e-4, 1e-5):
        u = U_T + du
        q_plus = upper_root(u)
        a3 = coeff_Dn(u, q_plus, 3)
        qc, sc = finite_contact(math.sqrt(u))
        s_pred = -28 * a3 / d4t
        dq_pred = 7 * a3 * a3 / (15 * (2 * qt - (1 + U_T)) * d4t)
        lower_end.append({"du": du, "s_ratio": sc / s_pred, "dq_ratio": (q_plus - qc) / dq_pred})
    require(abs(lower_end[-1]["s_ratio"] - 1) < 1e-4 and abs(lower_end[-1]["dq_ratio"] - 1) < 1e-3,
            "lower-end asymptotic mismatch")
    return {"table": table, "lower_end": lower_end}


# ---------------------------------------------------------------------------
# 5. Near-wall positive-rate coexistence asymptotics (Theorem 4.2, Table 4)
# ---------------------------------------------------------------------------

def verify_near_wall():
    d = 0.6
    z0 = bisect(lambda z: log_slope(d, d, z, 0.0), 1.0, 10.0)
    cs = (1 - d * d) / 2
    a_inf = cs * mean_ratio(d, d, z0 * z0, 0.0)
    v_inf = math.cosh(d * z0) / math.cosh(z0)
    rows = []
    for eps in (1e-4, 1e-6, 1e-8):
        b = 1.0 - eps
        z_pred = (2 / (a_inf * eps)) ** (1 / 3)
        shift_pred = 3 / (v_inf * z_pred * z_pred)

        def pair(a):
            z1 = bisect(lambda z: log_slope(d, b, z, a), 0.74 * z0, 1.45 * z0)
            z2 = bisect(lambda z: log_slope(d, b, z, a), 0.75 * z_pred, 1.4 * z_pred)
            return (z1 * z1, mean_ratio(d, b, z1 * z1, a)), (z2 * z2, mean_ratio(d, b, z2 * z2, a))

        a_b = bisect(lambda a: pair(a)[1][1] - pair(a)[0][1], a_inf - 1.8 * shift_pred, a_inf)
        (s1, _), (s2, _) = pair(a_b)
        rows.append({
            "epsilon": eps,
            "a_b": a_b,
            "s_slow": s1,
            "s_fast": s2,
            "fast_ratio": s2 / (z_pred * z_pred),
            "shift_ratio": (a_inf - a_b) / shift_pred,
        })
    require(abs(rows[-1]["fast_ratio"] - 1) < 1e-4 and abs(rows[-1]["shift_ratio"] - 1) < 5e-3,
            "near-wall scaling failed")
    return {"a_inf": a_inf, "s_inf": z0 * z0, "V_inf": v_inf, "rows": rows}


# ---------------------------------------------------------------------------
# 6. Outward-rounded 10^-42 BigInt interval certificate (Theorem 5.1)
# ---------------------------------------------------------------------------

SCALE = 10 ** 42


def _fdiv(n, d):
    return n // d


def _cdiv(n, d):
    return -((-n) // d)


def _pt(s):
    st = str(s)
    w, f = st.split(".") if "." in st else (st, "")
    require(not w.startswith("-") and len(f) <= 42, "invalid decimal")
    k = (int(w) if w else 0) * SCALE + int(f.ljust(42, "0"))
    return (k, k)


_ONE, _TWO = _pt(1), _pt(2)


def _add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def _sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def _mul(x, y):
    p = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return (_fdiv(min(p), SCALE), _cdiv(max(p), SCALE))


def _inv(x):
    require(x[0] > 0, "positive denominator required")
    return (_fdiv(SCALE * SCALE, x[1]), _cdiv(SCALE * SCALE, x[0]))


def _div(x, y):
    return _mul(x, _inv(y))


def _exp_minus(x):
    require(x[0] >= 0, "nonnegative exponent required")
    v, k = x, 0
    while v[1] > SCALE:
        v = _div(v, _TWO)
        k += 1
    t, sm = _ONE, _ONE
    for j in range(1, 35):
        t = _div(_mul(t, v), _pt(j))
        sm = _add(sm, t)
    nxt = _div(_mul(t, v), _pt(35))
    val = _inv((sm[0], sm[1] + 2 * nxt[1]))
    for _ in range(k):
        val = _mul(val, val)
    return val


def _log_deriv(d, b, z, a):
    p = _sub(_ONE, b)
    for v in (_sub(_ONE, d), _add(_ONE, d)):
        t = _exp_minus(_mul(v, z))
        p = _add(p, _div(_mul(v, t), _sub(_ONE, t)))
    v = _mul(_TWO, b)
    t = _exp_minus(_mul(v, z))
    p = _add(p, _div(_mul(v, t), _add(_ONE, t)))
    return _sub(p, _div(_TWO, _mul(z, _add(_ONE, _mul(a, _mul(z, z))))))


def _mean_iv(d, b, z, a):
    c = _div(_sub(_ONE, _mul(d, d)), _TWO)
    left = _sub(_ONE, _exp_minus(_mul(_sub(_ONE, d), z)))
    right = _sub(_ONE, _exp_minus(_mul(_add(_ONE, d), z)))
    denom = _mul(c, _mul(_exp_minus(_mul(_sub(_ONE, b), z)),
                         _add(_ONE, _exp_minus(_mul(_mul(_TWO, b), z)))))
    return _div(_mul(_add(a, _inv(_mul(z, z))), _mul(left, right)), denom)


def _compare_wells(al, ah, boxes):
    d, b = _pt(".6"), _pt(".9999")
    waits = (al[0], ah[1])
    out = []
    for l_s, h_s in boxes:
        l, h = _pt(l_s), _pt(h_s)
        iv = (l[0], h[1])
        require(_log_deriv(d, b, l, ah)[1] < 0, "left slope not negative")
        require(_log_deriv(d, b, h, al)[0] > 0, "right slope not positive")
        p = _log_deriv(d, b, iv, waits)
        m = max(-p[0], p[1])
        rad = _div(_sub(h, l), _TWO)
        mid = _div(_add(h, l), _TWO)
        pair = []
        for a in (al, ah):
            val = _mean_iv(d, b, mid, a)
            pair.append((_mul(val, _sub(_ONE, _mul((m, m), rad)))[0], val[1]))
        out.append(pair)
    require(out[1][0][1] < out[0][0][0], "fast must win at lower wait")
    require(out[0][1][1] < out[1][1][0], "slow must win at upper wait")
    return out


def _verify_strip(l, h, test, depth=0):
    if test((l, h)):
        return 1
    require(depth < 32, "strip subdivision failed")
    mid = (l + h) // 2
    return _verify_strip(l, mid, test, depth + 1) + _verify_strip(mid, h, test, depth + 1)


def verify_bigint_certificate():
    d, b = _pt(".6"), _pt(".9999")
    al, ah = _pt(".237"), _pt(".238")
    broad = _compare_wells(al, ah, [("3.93", "3.99"), ("43.74", "43.86")])
    tight_a = (".237406567249", ".237406567252")
    tight_z = [("3.962458555", "3.962458559"), ("43.804031642", "43.804031648")]
    _compare_wells(_pt(tight_a[0]), _pt(tight_a[1]), tight_z)
    rates = [("15.70107779", "15.70107784"), ("1918.7931880", "1918.7931887")]
    for (zl, zh), (rl, rh) in zip(tight_z, rates):
        lo, hi = _pt(zl), _pt(zh)
        require(_pt(rl)[1] < _mul(lo, lo)[0] and _mul(hi, hi)[1] < _pt(rh)[0], "rate enclosure")

    strips = [
        (".5", "3.93", lambda z: _log_deriv(d, b, z, ah)[1] < 0),
        ("3.99", "7.5", lambda z: _log_deriv(d, b, z, al)[0] > 0),
        ("7.5", "11.5", lambda z: _mean_iv(d, b, z, al)[0] > _pt(".749")[1]),
        ("11.5", "43.74", lambda z: _log_deriv(d, b, z, ah)[1] < 0),
        ("43.86", "50", lambda z: _log_deriv(d, b, z, al)[0] > 0),
    ]
    counts = [_verify_strip(_pt(l)[0], _pt(h)[0], fn) for l, h, fn in strips]
    z50 = _pt(50)
    tail = _sub(_sub(_ONE, b), _div(_TWO, _mul(z50, _add(_ONE, _mul(_pt(".235"), _mul(z50, z50))))))
    require(tail[0] > 0, "tail positivity failed")
    return {
        "coexistence_wait_bounds": list(tight_a),
        "coexistence_rate_bounds": [list(r) for r in rates],
        "broad_slow_bounds": [[x / SCALE for x in p] for p in broad[0]],
        "broad_fast_bounds": [[x / SCALE for x in p] for p in broad[1]],
        "exclusion_strip_boxes": counts,
    }


# ---------------------------------------------------------------------------
# 7. Independent discrete-space tridiagonal lattice model (Section 5.2, Table 6)
# ---------------------------------------------------------------------------

def lattice_ratio(cells, d, b, s, a):
    i = round((1 + d) * cells / 2)
    j = round((1 - b) * cells / 2)
    require(abs((1 - b) * cells / 2 - j) < 1e-7 and 0 < j < cells, "reset node off grid")
    jump = (cells / 2) ** 2
    diag = 2 * jump + s
    n = cells - 1
    up = [0.0] * n
    y = [0.0] * n
    up[0] = -jump / diag
    y[0] = 1.0 / diag
    for k in range(1, n):
        piv = diag + jump * up[k - 1]
        up[k] = -jump / piv
        y[k] = (1.0 + jump * y[k - 1]) / piv
    for k in range(n - 2, -1, -1):
        y[k] -= up[k] * y[k + 1]
    t_i = (1.0 + a * s) * y[i - 1] / (1.0 - s * y[j - 1])
    return 2.0 * t_i / (1.0 - d * d)


def verify_lattice():
    d, b = 0.6, 0.9999

    def pair(a):
        z1 = bisect(lambda z: log_slope(d, b, z, a), 3.0, 5.0)
        z2 = bisect(lambda z: log_slope(d, b, z, a), 38.0, 50.0)
        return z1 * z1, z2 * z2

    a_x = bisect(lambda a: mean_ratio(d, b, pair(a)[1], a) - mean_ratio(d, b, pair(a)[0], a),
                 0.237, 0.238)
    s1_x, s2_x = pair(a_x)
    switch_grid = {}
    for N in (20000, 40000):
        s1_lo, s2_lo = pair(0.237)
        s1_hi, s2_hi = pair(0.238)
        g_lo = lattice_ratio(N, d, b, s2_lo, 0.237) - lattice_ratio(N, d, b, s1_lo, 0.237)
        g_hi = lattice_ratio(N, d, b, s2_hi, 0.238) - lattice_ratio(N, d, b, s1_hi, 0.238)
        r1 = lattice_ratio(N, d, b, s1_x, a_x)
        r2 = lattice_ratio(N, d, b, s2_x, a_x)
        require(g_lo < 0 < g_hi and abs(r2 - r1) < 1e-8, f"lattice switch failed at N={N}")
        switch_grid[N] = {"gap_0.237": g_lo, "gap_0.238": g_hi, "R_slow_tie": r1, "R_fast_tie": r2}

    conv = {}
    for N in (400, 800, 1600):
        worst = 0.0
        for dd in (0.0, 0.2, 0.5, 0.84):
            for bb in (0.0, 0.25, 0.50, 0.80, 0.99):
                for ss in (0.0, 0.25, 1.0, 10.0, 64.0):
                    for aa in (0.0, 5 / 12):
                        lat = lattice_ratio(N, dd, bb, ss, aa)
                        exact = mean_ratio(dd, bb, ss, aa)
                        worst = max(worst, abs(lat / exact - 1))
        conv[N] = worst
    require(conv[400] / conv[800] > 3.9 and conv[800] / conv[1600] > 3.9 and conv[1600] < 4e-5,
            "second-order lattice convergence failed")
    return {"coexistence_wait": a_x, "switch_grid": switch_grid, "continuum_convergence": conv}


def main():
    out = {
        "rational_witnesses": verify_rational_witnesses(),
        "cube_root_scaling": verify_cube_root_scaling(),
        "contacts_and_endpoints": verify_contacts_and_endpoints(),
        "near_wall_asymptotics": verify_near_wall(),
        "bigint_certificate": verify_bigint_certificate(),
        "lattice_verification": verify_lattice(),
    }
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
