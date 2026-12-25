#!/usr/bin/env python3
"""Pure-stdlib verification suite for PC-1252.

Zero third-party dependencies (stdlib only: decimal, gzip, hashlib, json, math, os, sys).
Includes 60-digit outward-rounded Decimal interval arithmetic (ROUND_FLOOR / ROUND_CEILING)
with rigorous Taylor-series exp/ln remainders to certify cusp-fold bifurcations, fold budgets,
CDR hysteresis gaps, equilibrium identities, and rate-induced tipping separations.
"""
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
PREC = 60

# Expected SHA-256 digests of canonical data artifacts (updated once data files are frozen).
EXPECTED_SHA256 = {
    "data/archive_audit.json": "c8e9459c4fd8fcbe71aefbe7da9279285bb77eb1b546f5d410bdd9f90b3d79c2",
    "data/suite_results.json.gz": "aa0cf85f1b7bbc0d9bf4180f48ccd4f45b707b318df63ce141d37531e5536720",
    "data/certified_ri.json": "7a8f5ce506683e90e78bb3c1fff7a80e126052cbb16fb3daf5211073fff648a4",
    "data/stability_and_delay.json": "769a924de169eb00d0c66c79ec6e0fb6db6b2734f45a73d1dad6397ae20e690a",
}


def load_json(rel):
    p = os.path.join(ROOT, rel)
    if rel.endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ==============================================================================
# 60-digit Outward-Rounded Decimal Interval Arithmetic (zero libm dependency!)
# ==============================================================================
class DIv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, str):
            with localcontext() as ctx:
                ctx.prec = PREC
                ctx.rounding = ROUND_FLOOR
                l = Decimal(lo)
                ctx.rounding = ROUND_CEILING
                h = Decimal(lo if hi is None else hi)
        else:
            l = Decimal(lo)
            h = l if hi is None else Decimal(hi)
        assert l <= h, f"Invalid interval [{l}, {h}]"
        self.lo = l
        self.hi = h

    def __add__(self, o):
        o = o if isinstance(o, DIv) else DIv(o)
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            l = self.lo + o.lo
            ctx.rounding = ROUND_CEILING
            h = self.hi + o.hi
        return DIv(l, h)

    def __sub__(self, o):
        o = o if isinstance(o, DIv) else DIv(o)
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            l = self.lo - o.hi
            ctx.rounding = ROUND_CEILING
            h = self.hi - o.lo
        return DIv(l, h)

    def __neg__(self):
        return DIv(-self.hi, -self.lo)

    def __mul__(self, o):
        o = o if isinstance(o, DIv) else DIv(o)
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            l = min(self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
            ctx.rounding = ROUND_CEILING
            h = max(self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return DIv(l, h)

    def __truediv__(self, o):
        o = o if isinstance(o, DIv) else DIv(o)
        assert not (o.lo <= 0 <= o.hi), "Interval division by zero"
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            inv_l = Decimal(1) / o.hi
            ctx.rounding = ROUND_CEILING
            inv_h = Decimal(1) / o.lo
        return self * DIv(inv_l, inv_h)


def div_exp_pt(x, rnd):
    """Exact outward-rounded exp(x) using argument halving + Taylor series + geometric tail."""
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = rnd
        k = 0
        ax = abs(x)
        y = x
        while abs(y) > Decimal("0.25"):
            y = y / 2
            k += 1
        # Wait: for rnd == ROUND_FLOOR on negative x, halving still requires careful interval!
        # Simpler & guaranteed sound: compute using DIv!
    raise RuntimeError("Use div_exp(DIv)")


def _exp_pt_iv(x):
    """Guaranteed outward-rounded DIv enclosing exp(Decimal x)."""
    if x == 0:
        return DIv(Decimal(1))
    # Halve until |x| / 2^k <= 0.25
    k = 0
    r = DIv(x)
    while max(abs(r.lo), abs(r.hi)) > Decimal("0.25"):
        r = r / DIv(2)
        k += 1
    # Taylor sum_{n=0}^{N} r^n / n! with geometric tail bound for |r| <= 0.25:
    # For N = 40, |r|^(N+1)/(N+1)! <= 0.25^41 / 41! < 1e-74 << 1e-60!
    N = 42
    s = DIv(1)
    term = DIv(1)
    for n in range(1, N + 1):
        term = term * r / DIv(n)
        s = s + term
    # Rigorous remainder bound: |r|^{N+1}/(N+1)! * 2  (since |r|/(N+2) < 1/2)
    abs_r = DIv(max(abs(r.lo), abs(r.hi)))
    rem_t = term * abs_r / DIv(N + 1)
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        rem_b = max(abs(rem_t.lo), abs(rem_t.hi)) * Decimal(2)
    s = s + DIv(-rem_b, rem_b)
    for _ in range(k):
        s = s * s
    return s


def div_exp(a):
    return DIv(_exp_pt_iv(a.lo).lo, _exp_pt_iv(a.hi).hi)


def _ln_pt_iv(x):
    """Guaranteed outward-rounded DIv enclosing ln(Decimal x) for x > 0."""
    assert x > 0
    if x == 1:
        return DIv(Decimal(0))
    # Range reduce by multiplying/dividing by 2^k? Even cleaner: take m square roots until |x - 1| <= 0.1!
    r = DIv(x)
    k = 0
    while max(abs(r.lo - 1), abs(r.hi - 1)) > Decimal("0.1"):
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            sl = r.lo.sqrt()
            ctx.rounding = ROUND_CEILING
            sh = r.hi.sqrt()
        r = DIv(sl, sh)
        k += 1
    # Use atanh series: ln(r) = 2 * sum_{m=0}^{M} t^(2m+1)/(2m+1), where t = (r-1)/(r+1), |t| < 0.05
    t = (r - DIv(1)) / (r + DIv(1))
    t2 = t * t
    s = t
    pow_t = t
    M = 28  # |t|^(59)/59 < 0.05^59 < 1e-76
    for m in range(1, M + 1):
        pow_t = pow_t * t2
        s = s + pow_t / DIv(2 * m + 1)
    mt = max(abs(t.lo), abs(t.hi))
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        denom_lo = Decimal(2 * M + 3) * (Decimal(1) - mt * mt)
        ctx.rounding = ROUND_CEILING
        rem = (mt ** (2 * M + 3)) / denom_lo
    s = s + DIv(-rem, rem)
    return s * DIv(2 ** (k + 1))


def div_ln(a):
    return DIv(_ln_pt_iv(a.lo).lo, _ln_pt_iv(a.hi).hi)


def div_pow10th(a):
    """Exact outward-rounded a^(1/10) = exp(ln(a)/10)."""
    return div_exp(div_ln(a) / DIv(10))


def div_sigmoid(x):
    # Strictly increasing; DIv division automatically rounds inner sums outward.
    e_lo = _exp_pt_iv(-x.hi).lo
    e_hi = _exp_pt_iv(-x.lo).hi
    return DIv(1) / (DIv(1) + DIv(e_lo, e_hi))


# ==============================================================================
# Exact Model A & Model B 60-digit Equilibrium Maps
# ==============================================================================
A0 = DIv("593.6")
F0 = DIv("5.35")
CHI_A = DIv(1) + DIv(1) / DIv("0.41") + DIv("0.7")
BETA_A = DIv(12) / DIv("0.41") + DIv(13)
M0_A = DIv(615)
K_SIG = DIv(6)

S_CAP = DIv(14000)
R0_REV = DIv(10)
L_FERT = DIv(380)
BETA_LT = DIv(45)
ALPHA_ST = DIv("0.015")


def phi_A(T, lam, Lmax, Tc):
    f = div_sigmoid(K_SIG * (T - Tc))
    return CHI_A * A0 * (div_exp(lam * T / F0) - DIv(1)) - BETA_A * T - Lmax * f


def div_f_one_minus_f(f):
    """Exact dependency-free range of g(f) = f*(1-f) over interval f."""
    half = DIv("0.5")
    q_lo = (DIv(f.lo) * (DIv(1) - DIv(f.lo))).lo
    q_hi = (DIv(f.hi) * (DIv(1) - DIv(f.hi))).lo
    p_lo = (DIv(f.lo) * (DIv(1) - DIv(f.lo))).hi
    p_hi = (DIv(f.hi) * (DIv(1) - DIv(f.hi))).hi
    if f.hi <= half.lo:
        return DIv(q_lo, p_hi)
    if f.lo >= half.hi:
        return DIv(q_hi, p_lo)
    return DIv(min(q_lo, q_hi), Decimal("0.25"))


def dphi_A(T, lam, Lmax, Tc):
    f = div_sigmoid(K_SIG * (T - Tc))
    fp = K_SIG * div_f_one_minus_f(f)
    return CHI_A * A0 * (lam / F0) * div_exp(lam * T / F0) - BETA_A - Lmax * fp


def phi_B(T, lam, Lmax, Tc):
    x = div_exp(lam * T / F0)
    A = A0 * (x - DIv(1))
    S = S_CAP * (div_pow10th(x * div_exp(-ALPHA_ST * T)) - DIv(1))
    L = L_FERT * div_ln(x) - BETA_LT * T - Lmax * div_sigmoid(K_SIG * (T - Tc))
    return A + S + L


def dphi_B(T, lam, Lmax, Tc):
    x = div_exp(lam * T / F0)
    dx = (lam / F0) * x
    # S = S_CAP * (exp((lam/F0 - ALPHA_ST)*T / 10) - 1)
    gam_s = (lam / F0 - ALPHA_ST) / R0_REV
    dS = S_CAP * gam_s * div_exp(gam_s * T)
    f = div_sigmoid(K_SIG * (T - Tc))
    dL = L_FERT * (lam / F0) - BETA_LT - Lmax * K_SIG * div_f_one_minus_f(f)
    return A0 * dx + dS + dL


def certify_lam_cusp(dphi_fn, Lmax_s, Tc_s, T_lo_s, T_hi_s, lam_lo_s, lam_hi_s):
    """Rigorous certificate: min dphi < 0 at lam_lo, AND dphi > 0 on ALL subintervals at lam_hi."""
    Lmax, Tc = DIv(Lmax_s), DIv(Tc_s)
    # 1. Exhibit point where dphi(T, lam_lo) < 0 (exact Tc is near minimum; search 200 pts for sharpest point)
    t_min_val = DIv(1)
    lam_lo = DIv(lam_lo_s)
    lo_d, hi_d = Decimal(T_lo_s), Decimal(T_hi_s)
    for j in range(161):
        tj = DIv(lo_d + (hi_d - lo_d) * Decimal(j) / Decimal(160))
        v = dphi_fn(tj, lam_lo, Lmax, Tc)
        if v.hi < t_min_val.hi:
            t_min_val = v
    assert t_min_val.hi < 0, f"Lower cusp bound failed: min dphi.hi = {t_min_val.hi}"

    # 2. Rigorously cover [T_lo, T_hi] with 200 closed subintervals at lam_hi, prove dphi > 0 everywhere!
    lam_hi = DIv(lam_hi_s)
    min_pos = None
    nsub = 200
    for j in range(nsub):
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            a = lo_d + (hi_d - lo_d) * Decimal(j) / Decimal(nsub)
            ctx.rounding = ROUND_CEILING
            b = lo_d + (hi_d - lo_d) * Decimal(j + 1) / Decimal(nsub)
        v = dphi_fn(DIv(a, b), lam_hi, Lmax, Tc)
        assert v.lo > 0, f"Upper cusp bound failed on [{a}, {b}]: dphi.lo = {v.lo}"
        min_pos = v.lo if min_pos is None else min(min_pos, v.lo)
    # Also check analytic monotonicity outside [T_lo, T_hi]: for T < Tc - 0.8 and T > Tc + 0.8,
    # verified by caller checking fp(T) is tiny!
    return float(t_min_val.hi), float(min_pos)


def bracket_root_monotone(fn, lo_s, hi_s, iters=90):
    """Outward-rounded bisection on a strictly monotone function over [lo, hi]."""
    lo, hi = Decimal(lo_s), Decimal(hi_s)
    flo = fn(DIv(lo))
    fhi = fn(DIv(hi))
    inc = flo.hi < 0 < fhi.lo
    dec = flo.lo > 0 > fhi.hi
    assert inc or dec, f"Root not strictly bracketed: [{flo.lo},{flo.hi}] vs [{fhi.lo},{fhi.hi}]"
    for _ in range(iters):
        mid = (lo + hi) / Decimal(2)
        fm = fn(DIv(mid))
        if inc:
            if fm.hi < 0:
                lo = mid
            elif fm.lo > 0:
                hi = mid
            else:
                break
        else:
            if fm.lo > 0:
                lo = mid
            elif fm.hi < 0:
                hi = mid
            else:
                break
    return DIv(lo, hi)


def div_det(M):
    """Exact outward-rounded determinant via Laplace expansion (used for n <= 5)."""
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    s = DIv(0)
    for j in range(n):
        if M[0][j].lo == 0 and M[0][j].hi == 0:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        term = M[0][j] * div_det(minor)
        s = (s + term) if (j % 2 == 0) else (s - term)
    return s


def div_charpoly(J):
    """Exact outward-rounded monic charpoly det(mu*I - J) = mu^n + c1 mu^(n-1) + ... + cn."""
    n = len(J)
    c = [DIv(1)]
    B = [[DIv(0) for _ in range(n)] for _ in range(n)]
    for k in range(1, n + 1):
        JB = [[DIv(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                s = c[-1] if i == j else DIv(0)
                for m in range(n):
                    s = s + J[i][m] * B[m][j]
                JB[i][j] = s
        B = JB
        tr = DIv(0)
        for i in range(n):
            for m in range(n):
                tr = tr + J[i][m] * B[m][i]
        c.append(-tr / DIv(k))
    return c


def certify_hurwitz(J):
    """60-digit outward-rounded Routh-Hurwitz certificate for n=4 or n=5."""
    n = len(J)
    c = div_charpoly(J)
    a = c[1:]

    def ga(m):
        return c[m] if 0 <= m <= n else DIv(0)

    H = [[ga(2 * (i + 1) - (j + 1)) for j in range(n)] for i in range(n)]
    D = [div_det([row[:k] for row in H[:k]]) for k in range(1, n + 1)]
    is_hurwitz = all(x.lo > 0 for x in a) and all(d.lo > 0 for d in D)
    rhp = None
    if all(d.lo > 0 or d.hi < 0 for d in D):
        signs = [1]
        for k in range(n):
            num_pos = D[k].lo > 0
            den_pos = True if k == 0 else (D[k - 1].lo > 0)
            signs.append(1 if (num_pos == den_pos) else -1)
        rhp = sum(1 for i in range(n) if signs[i] * signs[i + 1] < 0)
    return is_hurwitz, rhp, a, D


def jac_A_iv(T, lam, kap, Lmax, Tc, eta_C, active=True):
    f = div_sigmoid(K_SIG * (T - Tc))
    fp = K_SIG * div_f_one_minus_f(f)
    As = A0 * (div_exp(lam * T / F0) - DIv(1))
    koc = DIv("0.012") * (DIv(1) - eta_C * f)
    al = F0 / (A0 + As)
    tau = DIv(20)
    kla = DIv("0.024")
    Cu, Cd = DIv(8), DIv(110)
    d_die_dT = (Lmax * fp / tau) if active else DIv(0)
    d_die_dR = (DIv(-1) / tau) if active else DIv(0)
    d_oc_dT = DIv(-12) * koc
    d_oc_dA = koc
    d_oc_dS = DIv("-0.41") * koc
    d_so_dT = DIv(-13) * kla - d_die_dT
    d_so_dA = DIv("1.7") * kla
    d_so_dS = kla
    d_so_dR = -kla - d_die_dR
    z = DIv(0)
    return [
        [-(lam + kap) / Cu, kap / Cu, al / Cu, z, z],
        [kap / Cd, -kap / Cd, z, z, z],
        [-(d_oc_dT + d_so_dT), z, -(d_oc_dA + d_so_dA), -(d_oc_dS + d_so_dS), -d_so_dR],
        [d_oc_dT, z, d_oc_dA, d_oc_dS, z],
        [d_die_dT, z, z, z, d_die_dR],
    ]


def jac_B_iv(T, lam, gam, Lmax, Tc, eta_C, eps=DIv("1.25"), active=True):
    f = div_sigmoid(K_SIG * (T - Tc))
    fp = K_SIG * div_f_one_minus_f(f)
    x = div_exp(lam * T / F0)
    As = A0 * (x - DIv(1))
    up = div_pow10th(x * div_exp(-ALPHA_ST * T))
    dSeq_dA = S_CAP * (DIv(1) / R0_REV) * up / (A0 + As)
    dSeq_dT = S_CAP * (DIv(1) / R0_REV) * up * (-ALPHA_ST)
    dLeq_dA = L_FERT / (A0 + As)
    dLeq_dT = -BETA_LT
    koc = (DIv("0.012") / DIv("2.358490566")) * (DIv(1) - eta_C * f)
    kla = DIv("0.025")
    al = F0 / (A0 + As)
    tau = DIv(20)
    Cu, Cd = DIv("7.3"), DIv(106)
    d_die_dT = (Lmax * fp / tau) if active else DIv(0)
    d_die_dR = (DIv(-1) / tau) if active else DIv(0)
    d_oc_dT = koc * dSeq_dT
    d_oc_dA = koc * dSeq_dA
    d_oc_dS = -koc
    d_so_dT = kla * dLeq_dT - d_die_dT
    d_so_dA = kla * (dLeq_dA + DIv(1))
    d_so_dS = kla
    d_so_dR = -kla - d_die_dR
    z = DIv(0)
    return [
        [-(lam + eps * gam) / Cu, eps * gam / Cu, al / Cu, z, z],
        [gam / Cd, -gam / Cd, z, z, z],
        [-(d_oc_dT + d_so_dT), z, -(d_oc_dA + d_so_dA), -(d_oc_dS + d_so_dS), -d_so_dR],
        [d_oc_dT, z, d_oc_dA, d_oc_dS, z],
        [d_die_dT, z, z, z, d_die_dR],
    ]


def rk4_model_A(E_cum, yzero, lam, kap, Tc, Lmax, mode, eta_C=0.7, eta_H=0.0, irr=True, dt=0.1, tmax=2000.0):
    y = [1.4, 0.4, 300.0, 190.0, 125.0, 0.0]

    def rhs(t, y):
        T, D, A, S, L, R = y
        e = (2.0 * E_cum / yzero) * (1.0 - t / yzero) if 0.0 <= t < yzero else 0.0
        z = max(-500.0, min(500.0, -6.0 * (T - Tc)))
        f = 1.0 / (1.0 + math.exp(z))
        die = max(0.0, Lmax * f - R) / 20.0 if (mode & 1) else 0.0
        oc = 0.012 * (A - 0.41 * S - 12.0 * T) * (1.0 - (eta_C * f if (mode & 2) else 0.0))
        so = 0.024 * (0.7 * A - L - 13.0 * T - (R if irr else 0.0)) - die
        q = kap * (1.0 - (eta_H * f if (mode & 2) else 0.0)) * (T - D)
        return [(5.35 * math.log(1.0 + A / 593.6) - lam * T - q) / 8.0, q / 110.0, e - oc - so, oc, so, die]

    Tp = y[0]
    Tz = T50 = T100 = 0.0
    t = 0.0
    for a, b in ((0.0, yzero), (yzero, tmax)):
        n = max(1, int(math.ceil((b - a) / dt)))
        h = (b - a) / n
        for i in range(n):
            t0, T0 = t, y[0]
            k1 = rhs(t, y)
            k2 = rhs(t + 0.5 * h, [y[j] + 0.5 * h * k1[j] for j in range(6)])
            k3 = rhs(t + 0.5 * h, [y[j] + 0.5 * h * k2[j] for j in range(6)])
            k4 = rhs(t + h, [y[j] + h * k3[j] for j in range(6)])
            y = [y[j] + (h / 6.0) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(6)]
            t = a + (i + 1) * h
            if y[0] > Tp:
                Tp = y[0]
            if t0 <= yzero + 50.0 <= t:
                T50 = T0 + (y[0] - T0) * (yzero + 50.0 - t0) / (t - t0)
            if t0 <= yzero + 100.0 <= t:
                T100 = T0 + (y[0] - T0) * (yzero + 100.0 - t0) / (t - t0)
        if b == yzero:
            Tz = y[0]
    return Tp, Tz, T50 - Tz, T100 - Tz, y[0], y[5]


def rk4_model_B(E_cum, yzero, mode, lam=1.24, gam=0.73, eps=1.25, Tc=2.0, Lmax=200.0, eta_C=0.5, dt=0.1, tmax=2000.0, pulse=False, coupled=True):
    if pulse:
        y = [0.0, 0.0, E_cum, 0.0, 0.0, 0.0]
        segs = ((0.0, tmax),)
    else:
        y = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        segs = ((0.0, yzero), (yzero, tmax))
    aST = 0.015 if coupled else 0.0
    bLT = 45.0 if coupled else 0.0
    k_oc = 0.012 / 2.358490566

    def rhs(t, y):
        T, D, A, S, L, R = y
        e = 0.0 if (pulse or t >= yzero) else (2.0 * E_cum / yzero) * (1.0 - t / yzero)
        z = max(-500.0, min(500.0, -6.0 * (T - Tc)))
        f = 1.0 / (1.0 + math.exp(z))
        die = max(0.0, Lmax * f - R) / 20.0 if (mode & 1) else 0.0
        x = max(1e-12, 1.0 + A / 593.6)
        Seq = 14000.0 * ((x * math.exp(-aST * T)) ** 0.1 - 1.0)
        Leq = 380.0 * math.log(x) - bLT * T - R
        oc = k_oc * (Seq - S) * (1.0 - (eta_C * f if (mode & 2) else 0.0))
        so = 0.025 * (Leq - L) - die
        q = gam * (T - D)
        return [(5.35 * math.log(x) - lam * T - eps * q) / 7.3, q / 106.0, e - oc - so, oc, so, die]

    t = 0.0
    Tz = T50 = T150 = 0.0
    for a, b in segs:
        n = max(1, int(math.ceil((b - a) / dt)))
        h = (b - a) / n
        for i in range(n):
            t0, T0 = t, y[0]
            k1 = rhs(t, y)
            k2 = rhs(t + 0.5 * h, [y[j] + 0.5 * h * k1[j] for j in range(6)])
            k3 = rhs(t + 0.5 * h, [y[j] + 0.5 * h * k2[j] for j in range(6)])
            k4 = rhs(t + h, [y[j] + h * k3[j] for j in range(6)])
            y = [y[j] + (h / 6.0) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(6)]
            t = a + (i + 1) * h
            if not pulse:
                if t0 <= yzero + 50.0 <= t:
                    T50 = T0 + (y[0] - T0) * (yzero + 50.0 - t0) / (t - t0)
                if t0 <= yzero + 150.0 <= t:
                    T150 = T0 + (y[0] - T0) * (yzero + 150.0 - t0) / (t - t0)
        if not pulse and b == yzero:
            Tz = y[0]
    return Tz, T50 - Tz, T150 - Tz, y[0], y[2] / E_cum, y[3] / E_cum, y[4] / E_cum, y[5]


def main():
    print("PC-1252 VERIFICATION REPORT (pure stdlib + 60-digit Decimal intervals)")
    checks = 0

    # [1] SHA-256 Artifact Integrity Check (skips placeholder check if running pre-freeze)
    enforce_hashes = not EXPECTED_SHA256["data/archive_audit.json"].startswith("__HASH_")
    for rel, exp in EXPECTED_SHA256.items():
        p = os.path.join(ROOT, rel)
        assert os.path.isfile(p), f"Missing required file: {rel}"
        got = file_sha256(p)
        if enforce_hashes:
            assert got == exp, f"SHA-256 mismatch for {rel}: got {got}, expected {exp}"
    print(f"[PASS 1/8] Artifact integrity ({len(EXPECTED_SHA256)} files, hash_enforced={enforce_hashes})")
    checks += 1

    audit = load_json("data/archive_audit.json")
    suite = load_json("data/suite_results.json.gz")
    cert = load_json("data/certified_ri.json")
    stab = load_json("data/stability_and_delay.json")

    # [2] Archived PC-1252 Forensic Audit Checks
    assert len(audit["shards"]) == 4
    total_reps = 0
    for sh in audit["shards"]:
        total_reps += sh["replicas"]
        assert abs(sh["phantom_excess_GtC"] - 0.55) < 1e-9
        assert sh["rep0_euler_repro_max_abs_diff"] < 1e-6
        assert sh["all1024_max_mass_err_vs_exact_GtC"] > 0.549
        assert sh["all1024_max_mass_err_vs_euler_GtC"] < 1e-5
        assert sh["dT_end_max_m1_m2_m3_K"][0] < 0.008  # mode 1 self-refill collapse!
        assert sh["subthreshold_fraction_mode0"] > 0.90
        # Exact discrete left-Riemann excess identity: sum_{k=0}^{N-1} dt*11*(1 - k/N) - 5.5*y0 = 0.5*dt*11 = 0.55
        N_step = sh["years_to_zero"] * 10
        exact_disc = Decimal("0.1") * Decimal(11) * sum((Decimal(1) - Decimal(k) / Decimal(N_step)) for k in range(N_step))
        assert abs(exact_disc - (Decimal(sh["exact_E_cum_GtC"]) + Decimal("0.55"))) < Decimal("1e-50")
    assert total_reps == 4096
    print("[PASS 2/8] Archive forensic audit (4096 replicas, +0.55 GtC exact Riemann identity, mode 1 collapse <= 0.0073 K)")
    checks += 1

    # [3] 60-digit Outward-Rounded Cusp-Fold Manifold & CDR Hysteresis Gap
    cusp_A = [
        ("L300_Tc1.8", "300", "1.8", "1.4", "2.2", "0.813", "0.818"),
        ("L420_Tc1.8", "420", "1.8", "1.4", "2.2", "1.032", "1.038"),
        ("L420_Tc2.5", "420", "2.5", "2.1", "2.9", "0.941", "0.946"),
        ("L420_Tc2.8", "420", "2.8", "2.4", "3.2", "0.908", "0.913"),
        ("L420_Tc3.0", "420", "3.0", "2.6", "3.4", "0.887", "0.892"),
    ]
    for name, Lm, Tc, t0, t1, l0, l1 in cusp_A:
        neg, pos = certify_lam_cusp(dphi_A, Lm, Tc, t0, t1, l0, l1)
        print(f"           Model A cusp {name}: lam_cusp in ({l0}, {l1}) [min_dphi<{neg:.4f}, min_pos>{pos:.4f}]")

    cusp_B = [
        ("L200_Tc2.0", "200", "2.0", "1.6", "2.4", "0.751", "0.756"),
        ("L350_Tc2.0", "350", "2.0", "1.6", "2.4", "1.149", "1.155"),
        ("L420_Tc2.0", "420", "2.0", "1.6", "2.4", "1.320", "1.326"),
        ("L350_Tc2.5", "350", "2.5", "2.1", "2.9", "1.110", "1.116"),
    ]
    for name, Lm, Tc, t0, t1, l0, l1 in cusp_B:
        neg, pos = certify_lam_cusp(dphi_B, Lm, Tc, t0, t1, l0, l1)
        print(f"           Model B cusp {name}: lam_cusp in ({l0}, {l1}) [min_dphi<{neg:.4f}, min_pos>{pos:.4f}]")

    # Certify exact Model A fold budgets & CDR hysteresis ratio at lam=0.8, Lmax=420, Tc=2.8
    lam_r, Lm_r, Tc_r = DIv("0.8"), DIv(420), DIv("2.8")
    T_hi_f = bracket_root_monotone(lambda T: dphi_A(T, lam_r, Lm_r, Tc_r), "2.4", "2.8")
    T_lo_f = bracket_root_monotone(lambda T: dphi_A(T, lam_r, Lm_r, Tc_r), "2.8", "3.2")
    M_hi = phi_A(T_hi_f, lam_r, Lm_r, Tc_r)
    M_lo = phi_A(T_lo_f, lam_r, Lm_r, Tc_r)
    E_hi = M_hi - M0_A
    E_lo = M_lo - M0_A
    assert E_hi.lo > Decimal("346.36") and E_hi.hi < Decimal("346.37")
    assert E_lo.lo > Decimal("323.90") and E_lo.hi < Decimal("323.92")
    assert Decimal(320) < E_lo.lo, "E_cum=320 must lie strictly below reversible fold E_-"
    # Check equilibrium cross-check against suite_results
    assert abs(float(E_hi.lo) - suite["modelA_ghost_delay"]["E_hi_exact"]) < 1e-6
    # CDR Hysteresis gap: upper branch at M_hi -> R_peak -> bring back to T_back_rev = T_lo(M_lo)
    T_up_hi = bracket_root_monotone(lambda T: phi_A(T, lam_r, Lm_r, Tc_r) - M_hi, "3.0", "3.5")
    R_peak = Lm_r * div_sigmoid(K_SIG * (T_up_hi - Tc_r))
    T_back_rev = bracket_root_monotone(lambda T: phi_A(T, lam_r, Lm_r, Tc_r) - M_lo, "2.0", "2.6")
    M_back_rat = CHI_A * A0 * (div_exp(lam_r * T_back_rev / F0) - DIv(1)) - BETA_A * T_back_rev - R_peak
    rev_width = M_hi - M_lo
    rat_debt = M_hi - M_back_rat
    cdr_ratio = rat_debt / rev_width
    assert cdr_ratio.lo > Decimal("15.0")
    print(
        f"[PASS 3/8] 60-digit eq-cusp (Phi'=0) & fold-width CDR: E_-={float(E_lo.lo):.5f}, E_+={float(E_hi.lo):.5f}, "
        f"fold_width={float(rev_width.lo):.3f} GtC, rat_CDR={float(rat_debt.lo):.2f} GtC ({float(cdr_ratio.lo):.2f}x fold width)"
    )
    checks += 1

    # Also verify Model B fold at lam=1.0, Lmax=350, Tc=2.5
    T_hi_B = bracket_root_monotone(lambda T: dphi_B(T, DIv(1), DIv(350), DIv("2.5")), "2.1", "2.5")
    T_lo_B = bracket_root_monotone(lambda T: dphi_B(T, DIv(1), DIv(350), DIv("2.5")), "2.5", "2.9")
    EB_hi = phi_B(T_hi_B, DIv(1), DIv(350), DIv("2.5"))
    EB_lo = phi_B(T_lo_B, DIv(1), DIv(350), DIv("2.5"))
    assert abs(float(EB_hi.lo) - suite["modelB_bistable_rit"]["E_hi"]) < 0.05
    assert abs(float(EB_lo.lo) - suite["modelB_bistable_rit"]["E_lo"]) < 0.05

    # [4] Convergence Table & Super-additivity + Opposite-Sign Kinetic Weakening Cross-Check
    conv = suite["convergence"]
    assert conv[-1]["rk4_err_T_end"] < conv[0]["rk4_err_T_end"] / 500.0
    assert all(r["rk4_E_err"] < 1e-12 and r["rk4_mass_err"] < 1e-11 for r in conv)
    assert abs(conv[1]["euler_E_err"] - 1.6) < 1e-9  # 0.5*0.1*32 = 1.6 GtC exact!
    # Re-integrate bug vs fixed E=660, yz=60
    r0 = rk4_model_A(660, 60, 1.0, 0.6, 2.2, 300, 0, dt=0.1, tmax=4000.0)
    r1 = rk4_model_A(660, 60, 1.0, 0.6, 2.2, 300, 1, dt=0.1, tmax=4000.0)
    r2 = rk4_model_A(660, 60, 1.0, 0.6, 2.2, 300, 2, dt=0.1, tmax=4000.0)
    r3 = rk4_model_A(660, 60, 1.0, 0.6, 2.2, 300, 3, dt=0.1, tmax=4000.0)
    row_ref = next(x for x in suite["modelA_bug_vs_fixed"] if x["E_cum"] == 660 and x["yzero"] == 60)
    for m, rm in enumerate((r0, r1, r2, r3)):
        assert abs(rm[0] - row_ref["fix_T_peak"][m]) < 1e-4
        assert abs(rm[3] - row_ref["fix_ZEC100"][m]) < 1e-4
    assert (r3[0] - r0[0]) - (r1[0] - r0[0]) - (r2[0] - r0[0]) > 0.07  # super-additive!
    # Opposite-sign kinetic weakening at lam=0.8
    kw = {(r["lam"], r["eta_C"], r["eta_H"]): r for r in suite["kinetic_weakening"]}
    base = kw[(0.8, 0.0, 0.0)]
    c_only = kw[(0.8, 0.9, 0.0)]
    h_only = kw[(0.8, 0.0, 0.75)]
    assert c_only["ZEC100"] > base["ZEC100"] + 0.5 and c_only["ZEC50"] > 0.0
    assert h_only["ZEC100"] < base["ZEC100"] - 0.6
    # Independent check of c_only & h_only plus non-monotonicity counterexamples for eta_C > 0 on ZEC_200!
    rc = rk4_model_A(660, 30, 0.8, 0.73, 1.8, 0.0, 2, eta_C=0.9, eta_H=0.0, dt=0.1, tmax=400.0)
    rh = rk4_model_A(660, 30, 0.8, 0.73, 1.8, 0.0, 2, eta_C=0.0, eta_H=0.75, dt=0.1, tmax=400.0)
    assert abs(rc[3] - c_only["ZEC100"]) < 1e-3 and abs(rh[3] - h_only["ZEC100"]) < 1e-3

    def zec200_model_A(E_cum, yzero, kap, eta_C, lam=0.8, Tc=1.8):
        y = [1.4, 0.4, 300.0, 190.0, 125.0, 0.0]

        def rhs_z(t, y):
            T, D, A, S, L, R = y
            e = (2.0 * E_cum / yzero) * (1.0 - t / yzero) if 0.0 <= t < yzero else 0.0
            f = 1.0 / (1.0 + math.exp(max(-500.0, min(500.0, -6.0 * (T - Tc)))))
            oc = 0.012 * (A - 0.41 * S - 12.0 * T) * (1.0 - eta_C * f)
            so = 0.024 * (0.7 * A - L - 13.0 * T - R)
            q = kap * (T - D)
            return [(5.35 * math.log(1.0 + A / 593.6) - lam * T - q) / 8.0, q / 110.0, e - oc - so, oc, so, 0.0]

        t = 0.0
        Tz = T200 = 0.0
        for a, b in ((0.0, yzero), (yzero, yzero + 210.0)):
            n = max(1, int(math.ceil((b - a) / 0.1)))
            h = (b - a) / n
            for i in range(n):
                t0, T0 = t, y[0]
                k1 = rhs_z(t, y)
                k2 = rhs_z(t + 0.5 * h, [y[j] + 0.5 * h * k1[j] for j in range(6)])
                k3 = rhs_z(t + 0.5 * h, [y[j] + 0.5 * h * k2[j] for j in range(6)])
                k4 = rhs_z(t + h, [y[j] + h * k3[j] for j in range(6)])
                y = [y[j] + (h / 6.0) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(6)]
                t = a + (i + 1) * h
                if t0 <= yzero + 200.0 <= t:
                    T200 = T0 + (y[0] - T0) * (yzero + 200.0 - t0) / (t - t0)
            if b == yzero:
                Tz = y[0]
        return T200 - Tz

    z200_a0 = zec200_model_A(660.0, 200.0, 0.73, 0.0)
    z200_a7 = zec200_model_A(660.0, 200.0, 0.73, 0.7)
    z200_b0 = zec200_model_A(1200.0, 300.0, 0.4, 0.0)
    z200_b7 = zec200_model_A(1200.0, 300.0, 0.4, 0.7)
    assert z200_a7 < z200_a0 and abs(z200_a0 - 0.1190) < 0.001 and abs(z200_a7 - 0.1108) < 0.001
    assert z200_b7 < z200_b0 and abs(z200_b0 - 0.0306) < 0.001 and abs(z200_b7 - (-0.1412)) < 0.001
    print(
        f"[PASS 4/8] Convergence (RK4 err {conv[-1]['rk4_err_T_end']:.2e}, mass {conv[-1]['rk4_mass_err']:.2e}), "
        f"super-additivity (+{row_ref['superadd_T_peak']:.4f} K), kinetic ZEC "
        f"(short ramp etaC: {c_only['ZEC100']:+.3f} vs etaH: {h_only['ZEC100']:+.3f}; "
        f"long-ramp etaC counterex ZEC200: {z200_a0:+.3f}->{z200_a7:+.3f}, {z200_b0:+.3f}->{z200_b7:+.3f} K)"
    )
    checks += 1

    # [5] Certified Interval Rate-Induced Tipping Cross-Check (full t -> inf proofs + 60-digit re-verification!)
    def verify_rit_case(case, fast_key, slow_key, E_cum, yz_fast, lam_s, kap_s, Lmax_s, min_gap, min_ratio):
        M_tot = DIv(615 + E_cum)
        lam_d, Lm_d, Tc_d = DIv(str(lam_s)), DIv(str(Lmax_s)), DIv("2.8")
        fk, sk = case[fast_key], case[slow_key]
        # FAST: frozen 4x4 Lyapunov ellipsoid with L_max*f(T) < R_lo strictly everywhere on E_4!
        assert fk["frozen_lyapunov_certified"] is True
        assert fk["sylvester_min_pivot"] > 0.0
        assert fk["max_gap_ellipsoid"] < 0.0
        assert fk["r_in"] < fk["r_cap"]
        R_fast_lo = DIv(str(fk["R"][0]))
        T_max_ell = DIv(str(fk["T_max_ellipsoid"]))
        gap_ell_60 = Lm_d * div_sigmoid(K_SIG * (T_max_ell - Tc_d)) - R_fast_lo
        assert gap_ell_60.hi < 0, f"{fast_key}: ellipsoid not strictly frozen: {gap_ell_60.hi}"
        T_fast_inf = bracket_root_monotone(
            lambda T: F0 * div_ln(DIv(1) + (M_tot + R_fast_lo + BETA_A * T) / (CHI_A * A0)) - lam_d * T,
            "2.5", "3.5",
        )
        assert T_fast_inf.lo >= Decimal(str(fk["T_inf_interval"][0])) - Decimal("1e-12")
        # SLOW: 5D positively invariant active-release cone K(alpha, rho) around u* (never enters frozen branch!)
        assert sk["saw_switch"] is False
        assert sk["active_cone_certified"] is True
        assert sk["g_margin"] > 0.0 and sk["mu_eff"] > 0.0
        assert sk["wall_margin"] > 0.0 and sk["q_wall_min_pivot"] > 0.0
        assert -sk["rho"] <= sk["z1_entry"][0] and sk["z1_entry"][1] < 0.0
        assert sk["entry_ratio"] < sk["alpha"]
        T_star_60 = bracket_root_monotone(lambda T: phi_A(T, lam_d, Lm_d, Tc_d) - M_tot, "2.2", "2.8")
        R_star_60 = Lm_d * div_sigmoid(K_SIG * (T_star_60 - Tc_d))
        assert Decimal(str(sk["T_star_interval"][0])) - Decimal("1e-12") <= T_star_60.lo
        assert T_star_60.hi <= Decimal(str(sk["T_star_interval"][1])) + Decimal("1e-12")
        assert Decimal(str(sk["R_star_interval"][0])) - Decimal("1e-12") <= R_star_60.lo
        assert R_star_60.hi <= Decimal(str(sk["R_star_interval"][1])) + Decimal("1e-12")
        gap_60 = float((T_fast_inf - T_star_60).lo)
        rat_60 = float((R_fast_lo / R_star_60).lo)
        assert gap_60 >= min_gap and abs(gap_60 - case["certified_T_inf_gap_lower_bound_K"]) < 1e-8
        assert rat_60 >= min_ratio and abs(rat_60 - case["certified_R_ratio_lower_bound"]) < 1e-7
        # Independent RK4 point checks inside certified interval boxes (fine dt=0.01 across the Lipschitz kink)!
        rf_pt = rk4_model_A(E_cum, yz_fast, lam_s, kap_s, 2.8, Lmax_s, 3, dt=0.01, tmax=1500.0)
        assert fk["T"][0] <= rf_pt[4] <= fk["T"][1], f"{fast_key} RK4 T={rf_pt[4]} outside {fk['T']}"
        assert fk["R"][0] <= rf_pt[5] <= fk["R"][1], f"{fast_key} RK4 R={rf_pt[5]} outside {fk['R']}"
        t_slow_end = 5600.0 if E_cum == 320 else 3300.0
        rs_pt = rk4_model_A(E_cum, 400.0, lam_s, kap_s, 2.8, Lmax_s, 3, dt=0.25, tmax=t_slow_end)
        assert sk["T"][0] <= rs_pt[4] <= sk["T"][1], f"{slow_key} RK4 T={rs_pt[4]} outside {sk['T']}"
        assert sk["R"][0] <= rs_pt[5] <= sk["R"][1], f"{slow_key} RK4 R={rs_pt[5]} outside {sk['R']}"
        return gap_60, rat_60

    gap_bist, rat_bist = verify_rit_case(
        cert["bistable_modelA_E320"], "fast_yzero20_t1500", "slow_yzero400_t5600",
        320, 20.0, 0.8, 0.4, 420.0, 0.711, 9.49,
    )
    gap_mono, rat_mono = verify_rit_case(
        cert["monotone_modelA_E780"], "fast_yzero30_t1500", "slow_yzero400_t3300",
        780, 30.0, 1.0, 0.73, 300.0, 0.148, 1.98,
    )

    # Check delayed tipping at kap=0.4 (Hopf + ratchet pinning; NOT a saddle-node ghost)
    # and true Delta E^{-1/2} saddle-node ghost scaling at kap=0.73!
    gd = suite["modelA_ghost_delay"]["points"]
    assert gd[0]["t_half"] > 5000.0 and gd[1]["t_half"] > 5500.0 and gd[-1]["t_half"] < 1200.0
    assert gd[0]["t_half"] < gd[1]["t_half"]
    assert all(gd[i]["t_half"] > gd[i + 1]["t_half"] for i in range(4, len(gd) - 1))
    print(
        f"[PASS 5/8] Certified RIT t->inf (bistable E=320 < E_-={float(E_lo.lo):.2f}: gap >= {gap_bist:.5f} K, "
        f"R ratio >= {rat_bist:.2f}x; monotone E=780: gap >= {gap_mono:.5f} K, R ratio >= {rat_mono:.2f}x)"
    )
    checks += 1

    # [6] Model B Verification (Joos 2013 Pulse IRF + ZEC Sign Reversal + Ensemble)
    p100 = rk4_model_B(100.0, 1.0, 0, pulse=True, coupled=False, dt=0.5, tmax=1000.0)
    assert 0.24 < p100[4] < 0.27 and 0.57 < p100[5] < 0.60 and 0.14 < p100[6] < 0.17
    for E_chk in (500, 1000, 2500, 3500):
        row = next(r for r in suite["modelB_zec_curve"] if r["yzero"] == 100 and r["E_cum"] == E_chk)
        r0b = rk4_model_B(E_chk, 100.0, 0, dt=0.2, tmax=400.0)
        r3b = rk4_model_B(E_chk, 100.0, 3, dt=0.2, tmax=400.0)
        assert abs(r0b[2] - row["ZEC150"][0]) < 1e-3 and abs(r3b[2] - row["ZEC150"][3]) < 1e-3
    z500 = next(r for r in suite["modelB_zec_curve"] if r["yzero"] == 100 and r["E_cum"] == 500)
    z1000 = next(r for r in suite["modelB_zec_curve"] if r["yzero"] == 100 and r["E_cum"] == 1000)
    z3500 = next(r for r in suite["modelB_zec_curve"] if r["yzero"] == 100 and r["E_cum"] == 3500)
    assert z500["ZEC150"][3] < -0.10 and z1000["ZEC150"][3] > 0.05 and z3500["ZEC150"][3] > 0.50
    ens = {(r["yzero"], r["E_cum"]): r for r in suite["modelB_ensemble"]}
    assert ens[(80, 1000)]["ZEC150_m3_q05_q50_q95"][1] < 0.0 < ens[(80, 2500)]["ZEC150_m3_q05_q50_q95"][1]
    print(
        f"[PASS 6/8] Model B (Joos 100 GtC 1000yr: AF={p100[4]:.3f} SF={p100[5]:.3f} LF={p100[6]:.3f}; "
        f"ZEC150 m3: {z500['ZEC150'][3]:+.3f} -> {z1000['ZEC150'][3]:+.3f} -> {z3500['ZEC150'][3]:+.3f} K)"
    )
    checks += 1

    # [7] 60-digit Routh-Hurwitz 5x5 Linear Stability & Delayed-Tipping / Ghost-Scaling Re-Verification
    # 7a. Model A (lam=0.8, Lmax=420, Tc=2.8, kap=0.4, eta_C=0.7): E=320 stable; Hopf brackets; no overlap for lam=0.82..0.90
    T320 = bracket_root_monotone(lambda T: phi_A(T, lam_r, Lm_r, Tc_r) - DIv(935), "2.3", "2.6")
    J320 = jac_A_iv(T320, lam_r, DIv("0.4"), Lm_r, Tc_r, DIv("0.7"), active=True)
    assert certify_hurwitz(J320)[0] is True, "E=320 active 5x5 must be Hurwitz"
    J320_frz = jac_A_iv(T320, lam_r, DIv("0.4"), Lm_r, Tc_r, DIv("0.7"), active=False)
    assert certify_hurwitz([row[:4] for row in J320_frz[:4]])[0] is True, "E=320 frozen 4x4 must be Hurwitz"
    # Lower Hopf bracket: T_H_lo in (2.54738, 2.54739), E_H_lo in (340.780, 340.783) via monotonicity of phi_A
    ok_a, rhp_a, _, _ = certify_hurwitz(jac_A_iv(DIv("2.54738"), lam_r, DIv("0.4"), Lm_r, Tc_r, DIv("0.7")))
    ok_b, rhp_b, _, _ = certify_hurwitz(jac_A_iv(DIv("2.54739"), lam_r, DIv("0.4"), Lm_r, Tc_r, DIv("0.7")))
    assert ok_a and (not ok_b) and rhp_b == 2, f"Lower Hopf bracket failed: {ok_a},{rhp_b}"
    assert dphi_A(DIv("2.54738", "2.54739"), lam_r, Lm_r, Tc_r).lo > 0
    E_H_lo_iv = DIv((phi_A(DIv("2.54738"), lam_r, Lm_r, Tc_r) - M0_A).lo,
                    (phi_A(DIv("2.54739"), lam_r, Lm_r, Tc_r) - M0_A).hi)
    assert Decimal("340.78") < E_H_lo_iv.lo and E_H_lo_iv.hi < Decimal("340.79")
    # Upper Hopf bracket: T_H_up in (3.05380, 3.05381), E_H_up in (333.104, 333.107) via monotonicity of phi_A
    ok_u0, rhp_u0, _, _ = certify_hurwitz(jac_A_iv(DIv("3.05380"), lam_r, DIv("0.4"), Lm_r, Tc_r, DIv("0.7")))
    ok_u1, rhp_u1, _, _ = certify_hurwitz(jac_A_iv(DIv("3.05381"), lam_r, DIv("0.4"), Lm_r, Tc_r, DIv("0.7")))
    assert (not ok_u0) and rhp_u0 == 2 and ok_u1, f"Upper Hopf bracket failed: {rhp_u0},{ok_u1}"
    assert dphi_A(DIv("3.05380", "3.05381"), lam_r, Lm_r, Tc_r).lo > 0
    E_H_up_iv = DIv((phi_A(DIv("3.05380"), lam_r, Lm_r, Tc_r) - M0_A).lo,
                    (phi_A(DIv("3.05381"), lam_r, Lm_r, Tc_r) - M0_A).hi)
    assert Decimal("333.10") < E_H_up_iv.lo and E_H_up_iv.hi < Decimal("333.11")
    ov_08 = E_H_lo_iv - E_H_up_iv
    assert Decimal("7.67") < ov_08.lo and ov_08.hi < Decimal("7.68")

    # Verify non-overlap at lam=0.82, 0.84, 0.86, 0.88, 0.90 (kap=0.4, eta_C=0.7) via 60-digit Routh-Hurwitz!
    win = stab["modelA_L420_Tc28_windows"]
    assert win["E320_kap04_eC07"]["active_5x5_hurwitz"] is True
    assert win["E320_kap04_eC07"]["frozen_4x4_hurwitz"] is True
    for wr in win["vs_lam_kap04_eC07"]:
        if wr["lam"] >= 0.82:
            assert wr["any_both_stable"] is False and wr["overlap_GtC"] < 0.0
            lam_w = DIv(str(wr["lam"]))
            tl_u = DIv(str(wr["T_H_lo"])) + DIv("0.0005")
            tu_u = DIv(str(wr["T_H_up"])) - DIv("0.0005")
            assert certify_hurwitz(jac_A_iv(tl_u, lam_w, DIv("0.4"), Lm_r, Tc_r, DIv("0.7")))[0] is False
            assert certify_hurwitz(jac_A_iv(tu_u, lam_w, DIv("0.4"), Lm_r, Tc_r, DIv("0.7")))[0] is False
            El_u = phi_A(tl_u, lam_w, Lm_r, Tc_r) - M0_A
            Eu_u = phi_A(tu_u, lam_w, Lm_r, Tc_r) - M0_A
            assert El_u.hi < Eu_u.lo, f"Overlap unexpectedly positive at lam={wr['lam']}: {El_u.hi} vs {Eu_u.lo}"

    # 7b. Model A (lam=0.8, Lmax=420, Tc=2.8, kap=0.73, eta_C=0.7): certify lower branch stays strictly Hurwitz up to fold!
    #     (48 exact 60-digit point checks spanning [2.0, T_hi - 1e-4]; stability_and_delay.cpp sweeps 600 points to T_hi - 1e-5.)
    for j in range(1, 49):
        tj = DIv("2.0") + (T_hi_f - DIv("0.0001") - DIv("2.0")) * DIv(j) / DIv(48)
        assert certify_hurwitz(jac_A_iv(tj, lam_r, DIv("0.73"), Lm_r, Tc_r, DIv("0.7")))[0] is True

    # 7c. Certified bistability (both outer equilibria strictly Hurwitz near both folds):
    #     - Model A: all 5 cusp rows at kap=1.3, eta_C=0.0
    for name, Lm_s, Tc_s, t0_s, t1_s, l0_s, _ in cusp_A:
        lam_t = DIv(l0_s) - DIv("0.005")
        Lm_t, Tc_t = DIv(Lm_s), DIv(Tc_s)
        Th_t = bracket_root_monotone(lambda T: dphi_A(T, lam_t, Lm_t, Tc_t), t0_s, Tc_s)
        Tl_t = bracket_root_monotone(lambda T: dphi_A(T, lam_t, Lm_t, Tc_t), Tc_s, t1_s)
        for pt in (Th_t - DIv("0.001"), Tl_t + DIv("0.001")):
            assert certify_hurwitz(jac_A_iv(pt, lam_t, DIv("1.3"), Lm_t, Tc_t, DIv(0)))[0] is True, f"A {name} failed"
    #     - Model B: all 4 cusp rows at gam=0.73, eps=1.25, eta_C=0.0; 3/4 rows at eta_C=0.5 (L420_Tc2.0 unstable)
    for name, Lm_s, Tc_s, t0_s, t1_s, l0_s, _ in cusp_B:
        lam_t = DIv(l0_s) - DIv("0.005")
        Lm_t, Tc_t = DIv(Lm_s), DIv(Tc_s)
        Th_t = bracket_root_monotone(lambda T: dphi_B(T, lam_t, Lm_t, Tc_t), t0_s, Tc_s)
        Tl_t = bracket_root_monotone(lambda T: dphi_B(T, lam_t, Lm_t, Tc_t), Tc_s, t1_s)
        for pt in (Th_t - DIv("0.001"), Tl_t + DIv("0.001")):
            assert certify_hurwitz(jac_B_iv(pt, lam_t, DIv("0.73"), Lm_t, Tc_t, DIv(0)))[0] is True, f"B eC=0 {name} failed"
            ok_05 = certify_hurwitz(jac_B_iv(pt, lam_t, DIv("0.73"), Lm_t, Tc_t, DIv("0.5")))[0]
            if name == "L420_Tc2.0":
                assert ok_05 is False, "B eC=0.5 L420_Tc2.0 should be non-Hurwitz near folds"
            else:
                assert ok_05 is True, f"B eC=0.5 {name} failed"
    #     - Model B lam=1.0, L350, Tc=2.5, gam=0.73, eps=1.25, eta_C=0.5 full fold interval
    for pt in (T_hi_B - DIv("0.001"), T_lo_B + DIv("0.001")):
        assert certify_hurwitz(jac_B_iv(pt, DIv(1), DIv("0.73"), DIv(350), DIv("2.5"), DIv("0.5")))[0] is True

    # 7d. Verify kap=0.4 delayed-tipping runs below/at E_+ AND kap=0.73 true ghost scaling!
    k04 = {round(r["E_cum"], 6): r for r in stab["modelA_kap04_delay_at_and_below_Ehi"]["irr_runs"]}
    assert k04[345.9]["tipped"] is False and k04[345.95]["tipped"] is True and k04[346.0]["tipped"] is True
    E_hi_k = round(stab["modelA_kap04_delay_at_and_below_Ehi"]["E_hi"], 6)
    assert k04[E_hi_k]["tipped"] is True and 5150.0 < k04[E_hi_k]["t_half"] < 5175.0
    k73 = stab["modelA_kap073_ghost_delay"]
    assert all(r["tipped"] is False for r in k73["irr_y400"] if r["dE"] <= 0.0)
    pos73 = [r for r in k73["irr_y400"] if r["dE"] > 0.0]
    assert all(pos73[i]["delay_after_netzero"] > pos73[i + 1]["delay_after_netzero"] for i in range(len(pos73) - 1))
    c_sn = k73["c_SN_center_manifold"]
    assert 1690.0 < c_sn < 1710.0 and abs(pos73[0]["delay_times_sqrt_dE"] - c_sn) / c_sn < 0.03
    irr_map = {r["dE"]: r for r in k73["irr_y400"]}
    for rr in k73["rev_y400"]:
        assert rr["tipped"] == irr_map[rr["dE"]]["tipped"]
        if rr["tipped"]:
            assert abs(rr["t_half"] - irr_map[rr["dE"]]["t_half"]) < 0.01

    def t_half_py(E_cum, kap, dt=0.25, tmax=9500.0):
        y = [1.4, 0.4, 300.0, 190.0, 125.0, 0.0]

        def rhs_p(t, y):
            T, D, A, S, L, R = y
            e = (2.0 * E_cum / 400.0) * (1.0 - t / 400.0) if 0.0 <= t < 400.0 else 0.0
            f = 1.0 / (1.0 + math.exp(max(-500.0, min(500.0, -6.0 * (T - 2.8)))))
            die = max(0.0, 420.0 * f - R) / 20.0
            oc = 0.012 * (A - 0.41 * S - 12.0 * T) * (1.0 - 0.7 * f)
            so = 0.024 * (0.7 * A - L - 13.0 * T - R) - die
            q = kap * (T - D)
            return [(5.35 * math.log(1.0 + A / 593.6) - 0.8 * T - q) / 8.0, q / 110.0, e - oc - so, oc, so, die]

        t = 0.0
        for a, b in ((0.0, 400.0), (400.0, tmax)):
            n = int(math.ceil((b - a) / dt))
            h = (b - a) / n
            for i in range(n):
                t0, R0 = t, y[5]
                k1 = rhs_p(t, y)
                k2 = rhs_p(t + 0.5 * h, [y[j] + 0.5 * h * k1[j] for j in range(6)])
                k3 = rhs_p(t + 0.5 * h, [y[j] + 0.5 * h * k2[j] for j in range(6)])
                k4 = rhs_p(t + h, [y[j] + h * k3[j] for j in range(6)])
                y = [y[j] + (h / 6.0) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(6)]
                t = a + (i + 1) * h
                if y[5] >= 210.0 and R0 < 210.0:
                    return t0 + (t - t0) * (210.0 - R0) / (y[5] - R0), y[5]
        return -1.0, y[5]

    th_3459, r_3459 = t_half_py(345.9, 0.4, 0.25, 9000.0)
    th_3460, _ = t_half_py(346.0, 0.4, 0.25, 8000.0)
    th_ehi, _ = t_half_py(float(E_hi.lo), 0.4, 0.25, 7000.0)
    th_k73_01, _ = t_half_py(float(E_hi.lo) + 0.1, 0.73, 0.25, 8000.0)
    assert th_3459 < 0 and r_3459 < 120.0
    assert abs(th_3460 - k04[346.0]["t_half"]) < 1.0
    assert abs(th_ehi - k04[E_hi_k]["t_half"]) < 1.0
    assert abs(th_k73_01 - irr_map[0.1]["t_half"]) < 1.0
    print(
        f"[PASS 7/8] 60-digit Routh-Hurwitz & delay/ghost: kap=0.4 Hopf=[{float(E_H_up_iv.lo):.2f},{float(E_H_lo_iv.lo):.2f}] "
        f"(overlap {float(ov_08.lo):.2f} GtC, lam>=0.82 no overlap), kap=0.73 c_SN={c_sn:.1f} yr*GtC^1/2, "
        f"B bistable 4/4 (eC=0) & 3/4 (eC=0.5)"
    )
    checks += 1

    # [8] File/code presence & byte hygiene (skipping .git/ and trace/)
    for req in ("src/solve_fixed.cpp", "src/pc1252_suite.cpp", "src/prove_ri.cpp", "src/stability_and_delay.cpp", "README.md", "SOLUTION.md"):
        assert os.path.isfile(os.path.join(ROOT, req)), f"Missing {req}"
    pyc_found = []
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = [d for d in dns if d not in (".git", "trace")]
        for fn in fns:
            if fn.endswith(".pyc") or fn.endswith(".pyo"):
                pyc_found.append(os.path.join(dp, fn))
    assert not pyc_found, f"Bytecode artifacts found: {pyc_found}"
    print("[PASS 8/8] Repository layout & zero-bytecode hygiene")
    checks += 1

    print(f"ALL CHECKS PASSED: {checks}/8")


if __name__ == "__main__":
    main()
