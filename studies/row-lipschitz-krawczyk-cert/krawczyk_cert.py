#!/usr/bin/env python3
"""Exact rational row-Lipschitz Krawczyk certifier for CFRP-strengthened RC flexure.

Zero floating-point operations in the entire module (verified by AST scan).
Zero bare assert statements (identical behaviour under -I -B, -I -O -B, -I -B -W error).

Transfers the quadratic row-Lipschitz Krawczyk operator from planar framework
certification onto a 4-variable exact quadratic lift of ACI 440.2R-17 Chapter 10
rectangular reinforced-concrete flexure (both singly and doubly reinforced):

    u = (u0, u1, u2, u3) = (c / df,  kappa * df / ecu,  ec / ecu,  alpha1 * beta1)

Within every smooth constitutive regime (debonding / rupture-cap / crushing;
tension steel yielded / elastic; compression steel none / comp-yield / elastic /
tens-yield), the 4 governing equations are at most quadratic with constant
Hessians and closed-form row-Lipschitz constants w_k and quadratic bounds q_k = w_k / 2.
At piecewise regime kinks where the Jacobian jumps, smooth certification is
explicitly refused, the Clarke-hull contraction failure is computed, and an
exact rational equilibrium bracket with verified sign change and piecewise
monotonicity is emitted instead.

Usage:
    python3 -I -B krawczyk_cert.py --generate
    python3 -I -B krawczyk_cert.py --verify <certificate.txt>
"""
from __future__ import annotations

import hashlib
import json
import sys
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# Exact ACI 440.2R-17 / Track 1 rational constants
ECU = Q(3, 1000)
TENSION_LIM = Q(5, 1000)
PSI_F = Q(17, 20)
PHI_TENSION = Q(9, 10)
PHI_COMP = Q(13, 20)
CAP_FACTOR = Q(9, 10)
DEBOND_COEFF = Q(83, 1000)

SQRT_SCALE_EXP2 = 64
SQRT_SCALE = 1 << SQRT_SCALE_EXP2
CENTER_SCALE_EXP2 = 80
CENTER_SCALE = 1 << CENTER_SCALE_EXP2
Y_SCALE_EXP2 = 44
Y_SCALE = 1 << Y_SCALE_EXP2
BISECT_STEPS = 88
KINK_BRACKET_STEPS = 56
CANDIDATE_RAD_EXPS = (72, 64, 56, 48, 40, 32, 24, 20, 16)
ONE_SIDED_KINK_EXP2 = 24

LCG_SEED = 0x524C4B3230323601
LCG_A = 6364136223846793005
LCG_C = 1442695040888963407
LCG_MASK = (1 << 64) - 1


class CertError(ValueError):
    """Fail-closed certificate or mathematical invariant error."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise CertError(msg)


def _is_ascii_digits(s: str) -> bool:
    return bool(s) and all("0" <= ch <= "9" for ch in s)


def parse_rational(token: str) -> Q:
    if not isinstance(token, str) or not token:
        raise CertError("empty or non-string rational token")
    if "/" in token:
        parts = token.split("/")
        require(len(parts) == 2, f"malformed rational: {token}")
        num_s, den_s = parts[0], parts[1]
    else:
        num_s, den_s = token, "1"
    neg = num_s.startswith("-")
    mag_s = num_s[1:] if neg else num_s
    require(_is_ascii_digits(mag_s) and _is_ascii_digits(den_s),
            f"rejected non-exact rational token: {token}")
    num = int(mag_s)
    if neg:
        num = -num
    den = int(den_s)
    require(den > 0, f"nonpositive denominator: {token}")
    return Q(num, den)


def fmt_q(x: Q) -> str:
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def fmt_dec_floor(x: Q, digits: int) -> str:
    scale = 10**digits
    scaled = x.numerator * scale
    den = x.denominator
    # Exact floor division toward -infinity
    q = scaled // den
    neg = q < 0
    aq = -q if neg else q
    whole, frac = divmod(aq, scale)
    sign = "-" if neg else ""
    return f"{sign}{whole}.{frac:0{digits}d}"


def fmt_dec_ceil(x: Q, digits: int) -> str:
    scale = 10**digits
    scaled = x.numerator * scale
    den = x.denominator
    # Exact ceil division toward +infinity: -((-scaled) // den)
    q = -((-scaled) // den)
    neg = q < 0
    aq = -q if neg else q
    whole, frac = divmod(aq, scale)
    sign = "-" if neg else ""
    return f"{sign}{whole}.{frac:0{digits}d}"


def round_dyadic_half_up(x: Q, exp2: int) -> Q:
    """Deterministic exact rational rounding to integer / 2^exp2 (half away from zero)."""
    s = 1 << exp2
    p = x.numerator
    q = x.denominator
    neg = p < 0
    ap = -p if neg else p
    n = (2 * ap * s + q) // (2 * q)
    return Q(-n if neg else n, s)


@dataclass(frozen=True)
class QI:
    """Closed exact rational interval [lo, hi]."""
    lo: Q
    hi: Q

    def __post_init__(self) -> None:
        require(isinstance(self.lo, Q) and isinstance(self.hi, Q), "QI requires Fraction")
        require(self.lo <= self.hi, f"reversed interval [{self.lo}, {self.hi}]")

    @property
    def mid(self) -> Q:
        return (self.lo + self.hi) / 2

    @property
    def half_width(self) -> Q:
        return (self.hi - self.lo) / 2

    def __neg__(self) -> QI:
        return QI(-self.hi, -self.lo)

    def __add__(self, other: QI) -> QI:
        return QI(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: QI) -> QI:
        return QI(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other: QI) -> QI:
        prods = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return QI(min(prods), max(prods))

    def __truediv__(self, other: QI) -> QI:
        require(other.lo > 0 or other.hi < 0, "interval division by zero")
        return self * QI(Q(1, 1) / other.hi, Q(1, 1) / other.lo)


def qi_const(x: Q) -> QI:
    return QI(x, x)


def qi_min(a: QI, b: QI) -> QI:
    return QI(min(a.lo, b.lo), min(a.hi, b.hi))


def qi_max(a: QI, b: QI) -> QI:
    return QI(max(a.lo, b.lo), max(a.hi, b.hi))


def qi_clamp(x: QI, lo: Q, hi: Q) -> QI:
    return qi_max(qi_const(lo), qi_min(x, qi_const(hi)))


def isqrt_bracket(z: Q, scale_exp2: int = SQRT_SCALE_EXP2) -> Tuple[QI, bool]:
    """Exact rational sqrt enclosure for z >= 0. Returns (interval, is_exact_square)."""
    require(z >= 0, "negative radicand")
    if z == 0:
        return QI(Q(0), Q(0)), True
    an = isqrt(z.numerator)
    ad = isqrt(z.denominator)
    if an * an == z.numerator and ad * ad == z.denominator:
        exact = Q(an, ad)
        return QI(exact, exact), True
    scale = 1 << scale_exp2
    scaled_num = z.numerator * (scale * scale)
    n = isqrt(scaled_num // z.denominator)
    require(z.denominator * n * n < scaled_num < z.denominator * (n + 1) * (n + 1),
            "isqrt bracket post-condition failed")
    return QI(Q(n, scale), Q(n + 1, scale)), False


def mat_inv_exact(mat: Sequence[Sequence[Q]]) -> List[List[Q]]:
    """Exact Gauss-Jordan matrix inversion over Q (fail-closed on singularity)."""
    m = len(mat)
    aug = [list(mat[i]) + [Q(1) if i == j else Q(0) for j in range(m)] for i in range(m)]
    for col in range(m):
        piv = -1
        for r in range(col, m):
            if aug[r][col] != 0:
                piv = r
                break
        require(piv != -1, "singular Jacobian matrix")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for j in range(2 * m):
            aug[col][j] /= pv
        for r in range(m):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(2 * m):
                    aug[r][j] -= fac * aug[col][j]
    return [row[m:] for row in aug]


def build_preconditioner(J: Sequence[Sequence[Q]], exp2: int = Y_SCALE_EXP2) -> List[List[Q]]:
    inv = mat_inv_exact(J)
    return [[round_dyadic_half_up(v, exp2) for v in row] for row in inv]


def mat_mul_q(A: Sequence[Sequence[Q]], B: Sequence[Sequence[Q]]) -> List[List[Q]]:
    m = len(A)
    return [
        [sum(A[i][k] * B[k][j] for k in range(m)) for j in range(m)]
        for i in range(m)
    ]


def inf_norm_I_minus_YJ(Y: Sequence[Sequence[Q]], J: Sequence[Sequence[Q]]) -> Q:
    m = len(Y)
    YJ = mat_mul_q(Y, J)
    best = Q(0)
    for i in range(m):
        row_sum = sum(abs((Q(1) if i == j else Q(0)) - YJ[i][j]) for j in range(m))
        if row_sum > best:
            best = row_sum
    return best


@dataclass(frozen=True)
class KrawczykCert:
    certified: bool
    kappa_max: Q
    rho_over_r_max: Q
    alpha: Tuple[Q, ...]
    kappa: Tuple[Q, ...]
    rho: Tuple[Q, ...]
    enclosure: Tuple[QI, ...]


def check_row_lipschitz_krawczyk(
    u0: Sequence[Q],
    r: Q,
    F0: Sequence[Q],
    J0: Sequence[Sequence[Q]],
    Y: Sequence[Sequence[Q]],
    w: Sequence[Q],
    q: Sequence[Q],
    eta: Optional[Sequence[Q]] = None,
) -> KrawczykCert:
    """Exact-Q Row-Lipschitz Krawczyk operator transferred from rigid-realizations.

    For F(u0 + d) = F(u0) + J0 d + Q(d) with |Q_k(d)| <= q_k r^2,
    ||grad F_k(u0 + d) - grad F_k(u0)||_1 <= w_k r on ||d||_inf <= r,
    and parameter-interval residual slack |delta F_k| <= eta_k:
      alpha_i = sum_j |delta_ij - (Y J0)_ij|
      kappa_i = alpha_i + r * sum_k |Y_ik| w_k
      rho_i   = |(Y F0)_i| + sum_k |Y_ik| eta_k + alpha_i * r + r^2 * sum_k |Y_ik| q_k
    Certifies strict existence, uniqueness, and nonsingularity iff
    max_i kappa_i < 1 AND max_i rho_i < r.
    """
    m = len(u0)
    require(r > 0, "box radius must be positive")
    require(len(F0) == m and len(J0) == m and len(Y) == m and len(w) == m and len(q) == m,
            "dimension mismatch")
    eta_vec = tuple(Q(0) for _ in range(m)) if eta is None else tuple(eta)
    require(len(eta_vec) == m, "eta dimension mismatch")
    for k in range(m):
        require(w[k] >= 0 and q[k] >= 0 and eta_vec[k] >= 0, "negative bound constant")
        require(2 * q[k] >= w[k], "quadratic remainder bound q_k < w_k/2 violates MVT")

    alphas: List[Q] = []
    kappas: List[Q] = []
    rhos: List[Q] = []
    boxes: List[QI] = []
    for i in range(m):
        alpha_i = Q(0)
        for j in range(m):
            yj = sum(Y[i][k] * J0[k][j] for k in range(m))
            alpha_i += abs((Q(1) if i == j else Q(0)) - yj)
        yw_sum = sum(abs(Y[i][k]) * w[k] for k in range(m))
        yq_sum = sum(abs(Y[i][k]) * q[k] for k in range(m))
        yeta_sum = sum(abs(Y[i][k]) * eta_vec[k] for k in range(m))
        yf_i = abs(sum(Y[i][k] * F0[k] for k in range(m)))
        kappa_i = alpha_i + r * yw_sum
        rho_i = yf_i + yeta_sum + alpha_i * r + r * r * yq_sum
        alphas.append(alpha_i)
        kappas.append(kappa_i)
        rhos.append(rho_i)
        boxes.append(QI(u0[i] - rho_i, u0[i] + rho_i))

    kappa_max = max(kappas)
    rho_max = max(rhos)
    certified = (kappa_max < Q(1)) and (rho_max < r)
    return KrawczykCert(
        certified=certified,
        kappa_max=kappa_max,
        rho_over_r_max=rho_max / r,
        alpha=tuple(alphas),
        kappa=tuple(kappas),
        rho=tuple(rhos),
        enclosure=tuple(boxes),
    )


@dataclass(frozen=True)
class SectionSpec:
    name: str
    b: Q
    d: Q
    dp: Q          # compression steel depth d' (ignored if As_p == 0)
    df: Q
    h: Q
    As: Q
    As_p: Q        # compression steel area A'_s (>= 0)
    fy: Q
    Es: Q
    fc: Q
    Ec: Q
    ebi: Q
    n_plies: int
    tf: Q
    wf: Q
    Ef: Q
    CE: Q
    efu_star: Q
    ffu_star: Q


@dataclass(frozen=True)
class DerivedMaterial:
    Af: Q
    ecp: Q
    P0: Q
    F_ref: Q
    delta: Q
    delta_p: Q
    ey: Q
    ey_bar: Q
    ebi_bar: Q
    efd_raw: QI
    efd_exact_sq: bool
    efd_cap: Q
    efd_lim: QI
    cap_status: str     # "raw", "capped", or "boundary"
    L0: QI


def derive_material(s: SectionSpec) -> DerivedMaterial:
    require(s.b > 0 and s.d > 0 and s.df > s.d and s.h >= s.df, "invalid geometry")
    require(s.As > 0 and s.As_p >= 0 and s.fy > 0 and s.Es > 0, "invalid steel")
    if s.As_p > 0:
        require(0 < s.dp < s.d, "invalid compression steel depth d'")
    require(s.fc > 0 and s.Ec > 0 and s.ebi >= 0, "invalid concrete/ebi")
    require(s.n_plies >= 1 and s.tf > 0 and s.wf > 0 and s.wf <= s.b, "invalid FRP geom")
    require(s.Ef > 0 and 0 < s.CE <= 1 and s.efu_star > 0 and s.ffu_star > 0, "invalid FRP mat")
    ey = s.fy / s.Es
    require(ey < TENSION_LIM, "yield strain must be < 0.005")

    Af = Q(s.n_plies) * s.tf * s.wf
    ecp = Q(17, 10) * s.fc / s.Ec
    P0 = ecp / ECU
    F_ref = s.b * s.fc * s.df
    delta = s.d / s.df
    delta_p = s.dp / s.df
    ey_bar = ey / ECU
    ebi_bar = s.ebi / ECU

    radicand = s.fc / (Q(s.n_plies) * s.Ef * s.tf)
    rt, exact_sq = isqrt_bracket(radicand, SQRT_SCALE_EXP2)
    efd_raw = QI(DEBOND_COEFF * rt.lo, DEBOND_COEFF * rt.hi)
    efd_cap = CAP_FACTOR * s.CE * s.efu_star
    efd_lim = qi_min(efd_raw, qi_const(efd_cap))

    if efd_raw.hi < efd_cap:
        cap_status = "raw"
    elif efd_raw.lo > efd_cap:
        cap_status = "capped"
    else:
        cap_status = "boundary"

    L0 = QI((efd_lim.lo + s.ebi) / ECU, (efd_lim.hi + s.ebi) / ECU)

    # Exact global concrete compression slope monotonicity check on debonding branch:
    # C'(c) / (b fc r) >= 1 - R/3 + min(0, 1 - 2R/3) * (1 + ecu / y_min) > 0
    R = ECU / ecp
    y_min = efd_lim.lo + s.ebi
    mono_lb = Q(1) - R / 3 + min(Q(0), Q(1) - 2 * R / 3) * (Q(1) + ECU / y_min)
    require(y_min > 0 and mono_lb > 0 and R < 3, "global monotonicity bound failed")

    return DerivedMaterial(
        Af=Af, ecp=ecp, P0=P0, F_ref=F_ref, delta=delta, delta_p=delta_p,
        ey=ey, ey_bar=ey_bar, ebi_bar=ebi_bar, efd_raw=efd_raw,
        efd_exact_sq=exact_sq, efd_cap=efd_cap, efd_lim=efd_lim,
        cap_status=cap_status, L0=L0,
    )


def force_balance_1d_point(s: SectionSpec, m: DerivedMaterial, c: Q, efd_val: Q) -> Q:
    """Exact 1D equilibrium force g(c) = C + Cs - Ts - Tf at exact rational c and efd_val."""
    curv_crush = ECU / c
    curv_deb = (efd_val + s.ebi) / (s.df - c)
    curv = min(curv_crush, curv_deb)
    ec = curv * c
    r_c = ec / m.ecp
    C = s.b * s.fc * c * r_c * (Q(1) - r_c / 3)

    es = curv * (s.d - c)
    fs = max(-s.fy, min(s.fy, s.Es * es))
    Ts = s.As * fs

    if s.As_p > 0:
        es_p = curv * (c - s.dp)
        fs_p = max(-s.fy, min(s.fy, s.Es * es_p))
        Cs = s.As_p * fs_p
    else:
        Cs = Q(0)

    efe = curv * (s.df - c) - s.ebi
    Tf = m.Af * s.Ef * efe
    return C + Cs - Ts - Tf


def force_balance_1d_interval(s: SectionSpec, m: DerivedMaterial, c: Q) -> QI:
    """Enclose g(c; efd) over efd in [efd_lim.lo, efd_lim.hi].

    Note: on crushing branch, g is independent of efd; on debonding branch,
    curv = (efd + ebi)/(df - c) increases with efd, while C + Cs - Ts - Tf
    could depend on efd monotonically or non-monotonically, so evaluate via
    sound closed interval arithmetic over efd_lim.
    """
    c_i = qi_const(c)
    df_c = qi_const(s.df - c)
    curv = qi_min(qi_const(ECU / c), (m.efd_lim + qi_const(s.ebi)) / df_c)
    ec = curv * c_i
    r_c = ec / qi_const(m.ecp)
    # Exact monotonic enclosure for r*(1 - r/3) since r < 3/2 or use exact interval:
    # r*(1 - r/3) = 3/4 - (r - 3/2)^2 / 3 (tight single-occurrence quadratic!)
    t_lo = r_c.lo - Q(3, 2)
    t_hi = r_c.hi - Q(3, 2)
    if t_lo <= 0 <= t_hi:
        t2 = QI(Q(0), max(t_lo * t_lo, t_hi * t_hi))
    else:
        t2 = QI(min(t_lo * t_lo, t_hi * t_hi), max(t_lo * t_lo, t_hi * t_hi))
    block = qi_const(Q(3, 4)) - t2 / qi_const(Q(3))
    C = qi_const(s.b * s.fc * c) * block

    es = curv * qi_const(s.d - c)
    fs = qi_clamp(es * qi_const(s.Es), -s.fy, s.fy)
    Ts = qi_const(s.As) * fs

    if s.As_p > 0:
        es_p = curv * qi_const(c - s.dp)
        fs_p = qi_clamp(es_p * qi_const(s.Es), -s.fy, s.fy)
        Cs = qi_const(s.As_p) * fs_p
    else:
        Cs = qi_const(Q(0))

    efe = curv * df_c - qi_const(s.ebi)
    Tf = qi_const(m.Af * s.Ef) * efe
    return C + Cs - Ts - Tf


def seed_neutral_axis(s: SectionSpec, m: DerivedMaterial) -> Q:
    """Exact rational bisection for neutral axis c in (0, d) using midpoint efd."""
    efd_mid = m.efd_lim.mid
    lo = Q(0)
    hi = s.d
    for _ in range(BISECT_STEPS):
        mid = (lo + hi) / 2
        g = force_balance_1d_point(s, m, mid, efd_mid)
        if g == 0:
            return mid
        if g > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def state_from_c(s: SectionSpec, m: DerivedMaterial, c: Q, efd_val: Q) -> Tuple[Q, Q, Q, Q]:
    curv = min(ECU / c, (efd_val + s.ebi) / (s.df - c))
    u0 = c / s.df
    u1 = curv * s.df / ECU
    u2 = curv * c / ECU
    rc = u2 / m.P0
    u3 = rc * (Q(1) - rc / 3)
    return (u0, u1, u2, u3)


def eval_4d_system(
    s: SectionSpec,
    m: DerivedMaterial,
    u: Sequence[Q],
    mode_branch: str,    # "debonding" or "crushing"
    ts_branch: str,      # "ts_yield" or "ts_elastic"
    cs_branch: str,      # "cs_none", "cs_yield_comp", "cs_elastic", "cs_yield_tens"
    L0_val: Q,
) -> Tuple[List[Q], List[List[Q]], List[Q], List[Q], List[Q]]:
    """Evaluate exact 4D quadratic system F(u), DF(u), w, q, eta for a smooth regime."""
    u0, u1, u2, u3 = u[0], u[1], u[2], u[3]
    P0 = m.P0
    F_ref = m.F_ref
    delta = m.delta
    delta_p = m.delta_p
    k_ts = s.As * s.Es * ECU / F_ref
    k_cs = s.As_p * s.Es * ECU / F_ref
    k_tf = m.Af * s.Ef * ECU / F_ref

    # Equation 0: governing strain limit (linear => w0=0, q0=0)
    if mode_branch == "crushing":
        F0 = u2 - Q(1)
        J0 = [Q(0), Q(0), Q(1), Q(0)]
        eta0 = Q(0)
    elif mode_branch == "debonding":
        F0 = u1 - u2 - L0_val
        J0 = [Q(0), Q(1), Q(-1), Q(0)]
        eta0 = m.L0.half_width
    else:
        raise CertError(f"unknown mode_branch: {mode_branch}")

    # Equation 1: u0 * u1 - u2 = 0 (exact quadratic => w1=2, q1=1)
    F1 = u0 * u1 - u2
    J1 = [u1, u0, Q(-1), Q(0)]

    # Equation 2: u3 - u2/P0 + u2^2 / (3 P0^2) = 0 (exact quadratic => w2=2/(3P0^2), q2=1/(3P0^2))
    invP = Q(1) / P0
    inv3P2 = Q(1) / (Q(3) * P0 * P0)
    F2 = u3 - u2 * invP + u2 * u2 * inv3P2
    J2 = [Q(0), Q(0), -invP + Q(2) * u2 * inv3P2, Q(1)]

    # Equation 3: u0 * u3 + Cs/F_ref - Ts/F_ref - Tf/F_ref = 0 (exact quadratic => w3=2, q3=1)
    F3 = u0 * u3
    J3 = [u3, Q(0), Q(0), u0]

    # Compression steel contribution (+Cs / F_ref)
    if cs_branch == "cs_none":
        pass
    elif cs_branch == "cs_yield_comp":
        F3 += s.As_p * s.fy / F_ref
    elif cs_branch == "cs_yield_tens":
        F3 -= s.As_p * s.fy / F_ref
    elif cs_branch == "cs_elastic":
        F3 += k_cs * (u2 - delta_p * u1)
        J3[1] -= k_cs * delta_p
        J3[2] += k_cs
    else:
        raise CertError(f"unknown cs_branch: {cs_branch}")

    # Tension steel contribution (-Ts / F_ref)
    if ts_branch == "ts_yield":
        F3 -= s.As * s.fy / F_ref
    elif ts_branch == "ts_elastic":
        F3 -= k_ts * (delta * u1 - u2)
        J3[1] -= k_ts * delta
        J3[2] += k_ts
    else:
        raise CertError(f"unknown ts_branch: {ts_branch}")

    # FRP contribution (-Tf / F_ref)
    if mode_branch == "debonding":
        efd_eff_bar = L0_val - m.ebi_bar
        F3 -= k_tf * efd_eff_bar
        eta3 = k_tf * m.L0.half_width
    else:
        F3 -= k_tf * (u1 - u2 - m.ebi_bar)
        J3[1] -= k_tf
        J3[2] += k_tf
        eta3 = Q(0)

    w = [Q(0), Q(2), Q(2) * inv3P2, Q(2)]
    q = [Q(0), Q(1), inv3P2, Q(1)]
    eta = [eta0, Q(0), Q(0), eta3]
    return [F0, F1, F2, F3], [J0, J1, J2, J3], w, q, eta


def check_regime_interior(
    s: SectionSpec,
    m: DerivedMaterial,
    u0: Sequence[Q],
    r: Q,
    mode_branch: str,
    ts_branch: str,
    cs_branch: str,
) -> Tuple[bool, List[str]]:
    """Verify every linear regime inequality holds STRICTLY across B(u0, r)."""
    issues: List[str] = []
    # Basic physical geometry on B(u0, r)
    if not (u0[0] - r > 0 and u0[0] + r < m.delta):
        issues.append("GEOM_C_BOUNDS")
    if not (u0[1] - r > 0 and u0[2] - r > 0 and u0[2] + r < Q(3) * m.P0):
        issues.append("GEOM_STRAIN_BOUNDS")

    # FRP cap boundary check when debonding/rupture controls
    if mode_branch == "debonding":
        if m.cap_status == "boundary":
            issues.append("KINK_FRP_RUPTURE_CAP")
        # Require ec < ecu strictly on entire box => u2 + r < 1.
        # Because any crushing-branch solution satisfies u2 = 1 exactly,
        # u2 + r < 1 strictly excludes the crushing branch on all of B(u0, r).
        if not (u0[2] + r < Q(1)):
            issues.append("KINK_DEBOND_CRUSH")
        if not (m.efd_lim.lo > 0):
            issues.append("FRP_NONPOSITIVE")
    elif mode_branch == "crushing":
        # Require efe < efd_lim strictly on entire box => (u1 - u2) + 2r < L0.lo
        if not ((u0[1] - u0[2]) + Q(2) * r < m.L0.lo):
            issues.append("KINK_DEBOND_CRUSH")
        # Require efe > 0 strictly on entire box => (u1 - u2) - 2r > ebi_bar
        if not ((u0[1] - u0[2]) - Q(2) * r > m.ebi_bar):
            issues.append("FRP_COMPRESSION")
    else:
        issues.append("BAD_MODE")

    # Tension steel strain es / ecu = delta * u1 - u2
    es_bar_lo = m.delta * (u0[1] - r) - (u0[2] + r)
    es_bar_hi = m.delta * (u0[1] + r) - (u0[2] - r)
    if ts_branch == "ts_yield":
        if not (es_bar_lo > m.ey_bar):
            issues.append("KINK_TENSION_STEEL_YIELD")
    elif ts_branch == "ts_elastic":
        if not (es_bar_hi < m.ey_bar and es_bar_lo > -m.ey_bar):
            issues.append("KINK_TENSION_STEEL_YIELD")
    else:
        issues.append("BAD_TS")

    # Compression steel strain es' / ecu = u2 - delta_p * u1
    if s.As_p == 0:
        if cs_branch != "cs_none":
            issues.append("BAD_CS")
    else:
        esp_bar_lo = (u0[2] - r) - m.delta_p * (u0[1] + r)
        esp_bar_hi = (u0[2] + r) - m.delta_p * (u0[1] - r)
        if cs_branch == "cs_yield_comp":
            if not (esp_bar_lo > m.ey_bar):
                issues.append("KINK_COMP_STEEL_YIELD")
        elif cs_branch == "cs_elastic":
            if not (esp_bar_hi < m.ey_bar and esp_bar_lo > -m.ey_bar):
                issues.append("KINK_COMP_STEEL_YIELD")
        elif cs_branch == "cs_yield_tens":
            if not (esp_bar_hi < -m.ey_bar):
                issues.append("KINK_COMP_STEEL_YIELD")
        else:
            issues.append("BAD_CS")

    return (len(issues) == 0), issues


def classify_point_branches(
    s: SectionSpec, m: DerivedMaterial, u: Sequence[Q]
) -> Tuple[str, str, str]:
    # Mode: compare distance to crushing limit (1 - u2) vs debonding limit (L0.mid - (u1 - u2))
    gap_crush = Q(1) - u[2]
    gap_deb = m.L0.mid - (u[1] - u[2])
    mode_b = "debonding" if gap_crush > gap_deb else "crushing"

    # Tension steel
    es_bar = m.delta * u[1] - u[2]
    ts_b = "ts_yield" if es_bar >= m.ey_bar else "ts_elastic"

    # Compression steel
    if s.As_p == 0:
        cs_b = "cs_none"
    else:
        esp_bar = u[2] - m.delta_p * u[1]
        if esp_bar >= m.ey_bar:
            cs_b = "cs_yield_comp"
        elif esp_bar <= -m.ey_bar:
            cs_b = "cs_yield_tens"
        else:
            cs_b = "cs_elastic"
    return mode_b, ts_b, cs_b


def compute_capacity_intervals(
    s: SectionSpec, m: DerivedMaterial, c_box: QI
) -> Dict[str, object]:
    """Compute exact rational enclosures for strains, stress block, Mn, phi, phiMn."""
    df_c = qi_const(s.df) - c_box
    curv = qi_min(qi_const(ECU) / c_box, (m.efd_lim + qi_const(s.ebi)) / df_c)
    ec = curv * c_box
    es = curv * (qi_const(s.d) - c_box)
    efe = curv * df_c - qi_const(s.ebi)
    fs = qi_clamp(es * qi_const(s.Es), -s.fy, s.fy)
    Ts = qi_const(s.As) * fs
    Tf = qi_const(m.Af * s.Ef) * efe

    if s.As_p > 0:
        es_p = curv * (c_box - qi_const(s.dp))
        fs_p = qi_clamp(es_p * qi_const(s.Es), -s.fy, s.fy)
        Cs = qi_const(s.As_p) * fs_p
    else:
        es_p = qi_const(Q(0))
        fs_p = qi_const(Q(0))
        Cs = qi_const(Q(0))

    r_c = ec / qi_const(m.ecp)
    # beta1(r) = (4 - r)/(6 - 2r) = 1/2 + 1/(6 - 2r) (strictly increasing in r for r < 3)
    beta1 = QI(
        (Q(4) - r_c.lo) / (Q(6) - Q(2) * r_c.lo),
        (Q(4) - r_c.hi) / (Q(6) - Q(2) * r_c.hi),
    )
    z = c_box * beta1 / qi_const(Q(2))

    # Nominal moment (kip-ft):
    # Mn = [Ts * (d - z) + Cs * (z - dp) + psi_f * Tf * (df - z)] / 12
    Mn_in = Ts * (qi_const(s.d) - z) + qi_const(PSI_F) * Tf * (qi_const(s.df) - z)
    if s.As_p > 0:
        Mn_in = Mn_in + Cs * (z - qi_const(s.dp))
    Mn = Mn_in / qi_const(Q(12))

    # Strength reduction factor phi(es)
    frac = qi_clamp((es - qi_const(m.ey)) / qi_const(TENSION_LIM - m.ey), Q(0), Q(1))
    phi = qi_const(PHI_COMP) + frac / qi_const(Q(4))
    phiMn = phi * Mn

    if es.lo >= TENSION_LIM:
        ductility = "tension"
    elif es.hi <= m.ey:
        ductility = "compression"
    elif es.lo > m.ey and es.hi < TENSION_LIM:
        ductility = "transition"
    else:
        ductility = "boundary"

    return {
        "c": c_box,
        "ec": ec,
        "es": es,
        "es_p": es_p,
        "efe": efe,
        "beta1": beta1,
        "Mn": Mn,
        "phi": phi,
        "phiMn": phiMn,
        "ductility": ductility,
    }


def exact_1d_slope(
    s: SectionSpec,
    m: DerivedMaterial,
    c: Q,
    mode_branch: str,
    ts_branch: str,
    cs_branch: str,
    efd_val: Q,
) -> Q:
    """Exact 1D equilibrium derivative g'(c) on a specified smooth constitutive branch."""
    y = efd_val + s.ebi
    if mode_branch == "crushing":
        ec = ECU
        dec = Q(0)
        des = -ECU * s.d / (c * c)
        des_p = ECU * s.dp / (c * c)
        defe = -ECU * s.df / (c * c)
    else:
        denom = (s.df - c) * (s.df - c)
        ec = y * c / (s.df - c)
        dec = y * s.df / denom
        des = y * (s.d - s.df) / denom
        des_p = y * (s.df - s.dp) / denom
        defe = Q(0)

    r_c = ec / m.ecp
    block = r_c * (Q(1) - r_c / 3)
    dC = s.b * s.fc * (block + c * (Q(1) - Q(2) * r_c / 3) * dec / m.ecp)
    dTs = s.As * s.Es * des if ts_branch == "ts_elastic" else Q(0)
    dCs = s.As_p * s.Es * des_p if (s.As_p > 0 and cs_branch == "cs_elastic") else Q(0)
    dTf = m.Af * s.Ef * defe
    return dC + dCs - dTs - dTf


@dataclass(frozen=True)
class SectionCert:
    spec: SectionSpec
    mat: DerivedMaterial
    status: str                  # "CERTIFIED_SMOOTH" or "KINK_STRADDLING"
    mode_label: str              # "debonding", "rupture_cap", "crushing", or kink tag
    ts_branch: str
    cs_branch: str
    u0: Tuple[Q, Q, Q, Q]
    r_exp2: int
    kappa_max: Q
    rho_over_r_max: Q
    kink_type: str               # "NONE" or KINK_*
    kink_slope_left: Q
    kink_slope_right: Q
    kink_clarke_q_max: Q         # max(||I - Y_L J_R||_inf, ||I - Y_R J_L||_inf)
    kink_left_kappa: Q           # one-sided smooth extension Krawczyk kappa (left)
    kink_right_kappa: Q          # one-sided smooth extension Krawczyk kappa (right)
    c_box: QI
    exact_root_on_kink: bool
    cap: Dict[str, object]


def certify_section(s: SectionSpec) -> SectionCert:
    m = derive_material(s)
    c_seed = seed_neutral_axis(s, m)
    u_exact = state_from_c(s, m, c_seed, m.efd_lim.mid)
    u0 = tuple(round_dyadic_half_up(v, CENTER_SCALE_EXP2) for v in u_exact)
    mode_b, ts_b, cs_b = classify_point_branches(s, m, u0)

    # Attempt smooth interior row-Lipschitz Krawczyk certification across candidate radii
    last_issues: List[str] = []
    for k_exp in CANDIDATE_RAD_EXPS:
        r = Q(1, 1 << k_exp)
        ok_int, issues = check_regime_interior(s, m, u0, r, mode_b, ts_b, cs_b)
        if not ok_int:
            last_issues = issues
            continue
        F0, J0, w, q, eta = eval_4d_system(s, m, u0, mode_b, ts_b, cs_b, m.L0.mid)
        Y = build_preconditioner(J0, Y_SCALE_EXP2)
        kc = check_row_lipschitz_krawczyk(u0, r, F0, J0, Y, w, q, eta)
        if kc.certified:
            c_box = QI(s.df * kc.enclosure[0].lo, s.df * kc.enclosure[0].hi)
            cap = compute_capacity_intervals(s, m, c_box)
            mode_label = mode_b
            if mode_b == "debonding" and m.cap_status == "capped":
                mode_label = "rupture_cap"
            return SectionCert(
                spec=s, mat=m, status="CERTIFIED_SMOOTH", mode_label=mode_label,
                ts_branch=ts_b, cs_branch=cs_b, u0=u0, r_exp2=k_exp,
                kappa_max=kc.kappa_max, rho_over_r_max=kc.rho_over_r_max,
                kink_type="NONE", kink_slope_left=Q(0), kink_slope_right=Q(0),
                kink_clarke_q_max=Q(0), kink_left_kappa=Q(0), kink_right_kappa=Q(0),
                c_box=c_box, exact_root_on_kink=False, cap=cap,
            )

    # Smooth certification refused because box straddles a piecewise regime kink!
    kink_types = [t for t in last_issues if t.startswith("KINK_")]
    require(len(kink_types) >= 1, f"failed to certify smooth or identify kink: {last_issues}")
    kink_type = kink_types[0]

    # Check if the root sits at the exact closed-form rational kink depth c_kink
    c_kink: Optional[Q] = None
    if kink_type == "KINK_DEBOND_CRUSH" and m.efd_lim.lo == m.efd_lim.hi:
        c_kink = ECU * s.df / (ECU + m.efd_lim.lo + s.ebi)
    elif kink_type == "KINK_TENSION_STEEL_YIELD":
        if mode_b == "crushing":
            c_kink = ECU * s.d / (ECU + m.ey)
        elif m.efd_lim.lo == m.efd_lim.hi:
            y = m.efd_lim.lo + s.ebi
            if y != m.ey:
                c_kink = (y * s.d - m.ey * s.df) / (y - m.ey)
    elif kink_type == "KINK_COMP_STEEL_YIELD":
        if mode_b == "crushing":
            c_kink = ECU * s.dp / (ECU - m.ey)
        elif m.efd_lim.lo == m.efd_lim.hi:
            y = m.efd_lim.lo + s.ebi
            c_kink = (y * s.dp + m.ey * s.df) / (y + m.ey)

    if c_kink is not None and 0 < c_kink < s.d:
        g_kink = force_balance_1d_interval(s, m, c_kink)
        if g_kink.lo == 0 and g_kink.hi == 0:
            c_seed = c_kink
            u_exact = state_from_c(s, m, c_seed, m.efd_lim.mid)
            u0 = tuple(round_dyadic_half_up(v, CENTER_SCALE_EXP2) for v in u_exact)

    # Identify left (smaller c) and right (larger c) smooth branch tuples meeting at kink
    if kink_type == "KINK_DEBOND_CRUSH":
        left_b = ("debonding", ts_b, cs_b)
        right_b = ("crushing", ts_b, cs_b)
    elif kink_type == "KINK_TENSION_STEEL_YIELD":
        left_b = (mode_b, "ts_yield", cs_b)
        right_b = (mode_b, "ts_elastic", cs_b)
    elif kink_type == "KINK_COMP_STEEL_YIELD":
        # As c increases, es' = curv*(c - dp) increases: left is elastic, right is comp-yielded
        left_b = (mode_b, ts_b, "cs_elastic")
        right_b = (mode_b, ts_b, "cs_yield_comp")
    elif kink_type == "KINK_FRP_RUPTURE_CAP":
        left_b = ("debonding", ts_b, cs_b)
        right_b = ("debonding", ts_b, cs_b)
    else:
        raise CertError(f"unsupported kink type: {kink_type}")

    # Compute exact 1D left/right slopes and 4D Clarke-hull Jacobian jump at u0
    slope_L = exact_1d_slope(s, m, c_seed, left_b[0], left_b[1], left_b[2], m.efd_lim.mid)
    slope_R = exact_1d_slope(s, m, c_seed, right_b[0], right_b[1], right_b[2], m.efd_lim.mid)
    require(slope_L > 0 and slope_R > 0, "nonpositive one-sided slope at kink")

    F_L, J_L, w_L, q_L, eta_L = eval_4d_system(s, m, u0, left_b[0], left_b[1], left_b[2], m.L0.mid)
    F_R, J_R, w_R, q_R, eta_R = eval_4d_system(s, m, u0, right_b[0], right_b[1], right_b[2], m.L0.mid)
    Y_L = build_preconditioner(J_L, Y_SCALE_EXP2)
    Y_R = build_preconditioner(J_R, Y_SCALE_EXP2)
    clarke_q = max(inf_norm_I_minus_YJ(Y_L, J_R), inf_norm_I_minus_YJ(Y_R, J_L))

    # Certify both smooth one-sided extensions at r = 2^-24
    r_side = Q(1, 1 << ONE_SIDED_KINK_EXP2)
    kc_L = check_row_lipschitz_krawczyk(u0, r_side, F_L, J_L, Y_L, w_L, q_L, eta_L)
    kc_R = check_row_lipschitz_krawczyk(u0, r_side, F_R, J_R, Y_R, w_R, q_R, eta_R)
    require(kc_L.certified and kc_R.certified, "one-sided smooth extension Krawczyk failed at kink")

    # Exact rational equilibrium bracket [c_lo, c_hi]
    g_at_seed = force_balance_1d_interval(s, m, c_seed)
    exact_on_kink = (g_at_seed.lo == 0 and g_at_seed.hi == 0)
    if exact_on_kink:
        # Also verify strict sign change on a small neighbourhood around c_seed
        eps = Q(1, 1 << 20)
        g_minus = force_balance_1d_interval(s, m, c_seed - eps)
        g_plus = force_balance_1d_interval(s, m, c_seed + eps)
        require(g_minus.hi < 0 and g_plus.lo > 0, "kink sign change check failed")
        c_box = QI(c_seed, c_seed)
    else:
        lo_b = max(Q(1, 1000), c_seed - Q(1, 1 << 16))
        hi_b = min(s.d - Q(1, 1000), c_seed + Q(1, 1 << 16))
        require(force_balance_1d_interval(s, m, lo_b).hi < 0, "bracket lo not negative")
        require(force_balance_1d_interval(s, m, hi_b).lo > 0, "bracket hi not positive")
        for _ in range(KINK_BRACKET_STEPS):
            mid = (lo_b + hi_b) / 2
            gm = force_balance_1d_interval(s, m, mid)
            if gm.hi < 0:
                lo_b = mid
            elif gm.lo > 0:
                hi_b = mid
            else:
                break
        require(force_balance_1d_interval(s, m, lo_b).hi < 0 and
                force_balance_1d_interval(s, m, hi_b).lo > 0,
                "final kink bracket sign change failed")
        c_box = QI(lo_b, hi_b)

    cap = compute_capacity_intervals(s, m, c_box)
    return SectionCert(
        spec=s, mat=m, status="KINK_STRADDLING", mode_label=kink_type,
        ts_branch=ts_b, cs_branch=cs_b, u0=u0, r_exp2=ONE_SIDED_KINK_EXP2,
        kappa_max=clarke_q, rho_over_r_max=Q(1),
        kink_type=kink_type, kink_slope_left=slope_L, kink_slope_right=slope_R,
        kink_clarke_q_max=clarke_q, kink_left_kappa=kc_L.kappa_max,
        kink_right_kappa=kc_R.kappa_max, c_box=c_box,
        exact_root_on_kink=exact_on_kink, cap=cap,
    )


def build_section_suite() -> List[SectionSpec]:
    """12 exact-Q CFRP structural test sections spanning every regime and kink."""
    def base(**kw: object) -> SectionSpec:
        d: Dict[str, object] = dict(
            name="",
            b=Q(14), d=Q(24), dp=Q(5, 2), df=Q(27), h=Q(27),
            As=Q(4), As_p=Q(0), fy=Q(60), Es=Q(29000),
            fc=Q(4), Ec=Q(3605), ebi=Q(13, 10000),
            n_plies=1, tf=Q(8, 100), wf=Q(12), Ef=Q(14200),
            CE=Q(85, 100), efu_star=Q(9, 1000), ffu_star=Q(128),
        )
        d.update(kw)
        return SectionSpec(**d)  # type: ignore[arg-type]

    return [
        # 1. Track 1 worked example (singly reinforced, debonding, tension steel yielded)
        base(name="01_track1_standard"),
        # 2. Heavy tension steel (singly reinforced, concrete crushing, tension steel yielded)
        base(name="02_track1_heavy_steel_crushing", As=Q(8)),
        # 3. Thin low-modulus FRP (0.9 efu rupture cap active, tension steel yielded)
        base(name="03_track1_rupture_cap", tf=Q(1, 100), Ef=Q(5000)),
        # 4. Doubly reinforced: compression steel yielded, debonding
        base(name="04_doubly_reinf_comp_yield",
             As=Q(7), As_p=Q(2), dp=Q(2), fc=Q(4), Ec=Q(3605), wf=Q(12)),
        # 5. Doubly reinforced: compression steel elastic (deep d'), debonding
        base(name="05_doubly_reinf_comp_elastic",
             As=Q(4), As_p=Q(2), dp=Q(9, 2), fc=Q(5), Ec=Q(4030), wf=Q(10)),
        # 6. Over-reinforced doubly reinforced: crushing + tension steel elastic (brittle phi=0.65)
        base(name="06_over_reinf_tension_elastic",
             As=Q(15), As_p=Q(3, 2), dp=Q(5, 2), fc=Q(4), Ec=Q(3605), n_plies=2, wf=Q(12)),
        # 7. Near simultaneous debonding/crushing kink: debonding side (w = 12 - 1/10000)
        base(name="07_near_debond_crush_debond_side",
             fc=Q(6), Ec=Q(5100), tf=Q(6889, 85200), ebi=Q(1125, 1000000),
             As=Q("7.0222"), wf=Q(119999, 10000)),
        # 8. Near simultaneous debonding/crushing kink: crushing side (w = 12 + 1/10000)
        base(name="08_near_debond_crush_crush_side",
             fc=Q(6), Ec=Q(5100), tf=Q(6889, 85200), ebi=Q(1125, 1000000),
             As=Q("7.0222"), wf=Q(120001, 10000)),
        # 9. Exact simultaneous debonding + crushing kink (c = 8 in, C = T = 504 kips)
        base(name="09_exact_kink_debond_crush",
             fc=Q(6), Ec=Q(5100), tf=Q(6889, 85200), ebi=Q(1125, 1000000),
             As=Q("7.0222"), wf=Q(12)),
        # 10. Exact tension steel yield kink (c = 15 in, es = ey = 0.002, C = T = 945 kips)
        base(name="10_exact_kink_tension_yield",
             d=Q(25), df=Q(30), h=Q(30), fc=Q(6), Ec=Q(5100), Es=Q(30000),
             As=Q("13.25"), ebi=Q(5, 10000), n_plies=3, tf=Q(1, 10), wf=Q(40, 3), Ef=Q(15000)),
        # 11. Exact compression steel yield kink (c = 9 in, es' = ey = 0.002, C + Cs = 747 kips)
        base(name="11_exact_kink_comp_steel_yield",
             d=Q(25), dp=Q(3), df=Q(27), h=Q(27), fc=Q(6), Ec=Q(5100), Es=Q(30000),
             As=Q("11.74"), As_p=Q(3), ebi=Q(1, 1000), n_plies=1, tf=Q(5, 100), wf=Q(12)),
        # 12. Precision cliff just below tension-controlled ductility es = 0.005
        # (ebi = 0.0014375 - 3e-20 gives es < 0.005 strictly, phi < 0.90!)
        base(name="12_near_phi_transition_precision",
             fc=Q("6.75"), Ec=Q(2754), As=Q("4.848"), tf=Q(1, 10), wf=Q(10),
             Ef=Q(16000), CE=Q(4, 5), efu_star=Q("0.00625"), ffu_star=Q(100),
             ebi=Q("0.0014375") - Q(3, 10**20)),
    ]


class DetLCG:
    """Deterministic 64-bit integer LCG matching C11 uint64_t arithmetic bit-for-bit."""

    def __init__(self, seed: int = LCG_SEED) -> None:
        self.state = seed & LCG_MASK

    def next_u64(self) -> int:
        self.state = (self.state * LCG_A + LCG_C) & LCG_MASK
        return self.state

    def randint(self, lo: int, hi: int) -> int:
        span = hi - lo + 1
        return lo + ((self.next_u64() >> 33) % span)


@dataclass(frozen=True)
class NullSystemCert:
    sys_id: str
    category: str       # "pos_well_cond", "neg_inflated_r", "neg_ill_cond", "neg_displaced_c"
    expected_cert: bool
    certified: bool
    root_contained: bool
    r: Q
    kappa_max: Q
    rho_over_r_max: Q
    x0: Tuple[Q, Q, Q, Q]
    x_star: Tuple[Q, Q, Q, Q]


def eval_generic_quadratic(
    A: Sequence[Sequence[Q]],
    Qten: Sequence[Sequence[Sequence[Q]]],
    x_star: Sequence[Q],
    x0: Sequence[Q],
) -> Tuple[List[Q], List[List[Q]], List[Q], List[Q]]:
    """Evaluate F_k(x) = sum_j A_kj (x-x*)_j + sum_{a<=b} Q_{k,a,b} (x-x*)_a (x-x*)_b."""
    m = len(x_star)
    dx = [x0[j] - x_star[j] for j in range(m)]
    F: List[Q] = []
    J: List[List[Q]] = []
    w: List[Q] = []
    q: List[Q] = []
    for k in range(m):
        fk = sum(A[k][j] * dx[j] for j in range(m))
        jk = [A[k][j] for j in range(m)]
        qk = Q(0)
        for a in range(m):
            for b in range(a, m):
                c = Qten[k][a][b]
                if c != 0:
                    fk += c * dx[a] * dx[b]
                    if a == b:
                        jk[a] += Q(2) * c * dx[a]
                    else:
                        jk[a] += c * dx[b]
                        jk[b] += c * dx[a]
                    qk += abs(c)
        F.append(fk)
        J.append(jk)
        q.append(qk)
        w.append(Q(2) * qk)
    return F, J, w, q


def run_matched_null_suite() -> List[NullSystemCert]:
    """65 deterministic 4D quadratic systems: 50 positive + 15 matched negative controls."""
    rng = DetLCG(LCG_SEED)
    out: List[NullSystemCert] = []

    def gen_quad(q_scale_den: int) -> List[List[List[Q]]]:
        Qten = [[[Q(0)] * 4 for _ in range(4)] for _ in range(4)]
        for k in range(4):
            for a in range(4):
                for b in range(a, 4):
                    Qten[k][a][b] = Q(rng.randint(-4, 4), q_scale_den)
        return Qten

    def gen_diag_dom_A() -> List[List[Q]]:
        A = [[Q(0)] * 4 for _ in range(4)]
        for k in range(4):
            for j in range(4):
                if k == j:
                    sgn = 1 if rng.randint(0, 1) == 1 else -1
                    A[k][j] = Q(sgn * rng.randint(12, 20), 4)
                else:
                    A[k][j] = Q(rng.randint(-3, 3), 8)
        return A

    # 50 well-conditioned positive systems
    for idx in range(50):
        x_star = tuple(Q(rng.randint(-3, 3), 8) for _ in range(4))
        A = gen_diag_dom_A()
        Qten = gen_quad(16)
        r = Q(1, 256)
        delta = tuple(Q(rng.randint(-1, 1), 2048) for _ in range(4))
        x0 = tuple(x_star[i] + delta[i] for i in range(4))
        F0, J0, w, q = eval_generic_quadratic(A, Qten, x_star, x0)
        Y = build_preconditioner(J0, Y_SCALE_EXP2)
        kc = check_row_lipschitz_krawczyk(x0, r, F0, J0, Y, w, q)
        contained = all(kc.enclosure[i].lo <= x_star[i] <= kc.enclosure[i].hi for i in range(4))
        require(kc.certified and contained, f"positive null system {idx} failed")
        out.append(NullSystemCert(
            sys_id=f"pos_{idx:02d}", category="pos_well_cond",
            expected_cert=True, certified=kc.certified, root_contained=contained,
            r=r, kappa_max=kc.kappa_max, rho_over_r_max=kc.rho_over_r_max,
            x0=x0, x_star=x_star,
        ))

    # 5 inflated-radius negative controls (kappa >= 1)
    for idx in range(5):
        x_star = tuple(Q(rng.randint(-3, 3), 8) for _ in range(4))
        A = gen_diag_dom_A()
        Qten = gen_quad(16)
        # Guarantee nonzero quadratic term on row 0 so inflated radius always triggers kappa >= 1
        Qten[0][0][0] = Q(1, 2)
        r = Q(4, 1)
        delta = tuple(Q(rng.randint(-1, 1), 2048) for _ in range(4))
        x0 = tuple(x_star[i] + delta[i] for i in range(4))
        F0, J0, w, q = eval_generic_quadratic(A, Qten, x_star, x0)
        Y = build_preconditioner(J0, Y_SCALE_EXP2)
        kc = check_row_lipschitz_krawczyk(x0, r, F0, J0, Y, w, q)
        require((not kc.certified) and kc.kappa_max >= 1, f"neg_rad {idx} unexpectedly certified")
        out.append(NullSystemCert(
            sys_id=f"neg_rad_{idx:02d}", category="neg_inflated_r",
            expected_cert=False, certified=kc.certified, root_contained=False,
            r=r, kappa_max=kc.kappa_max, rho_over_r_max=kc.rho_over_r_max,
            x0=x0, x_star=x_star,
        ))

    # 5 ill-conditioned / near-singular negative controls (kappa >= 1)
    for idx in range(5):
        x_star = tuple(Q(rng.randint(-3, 3), 8) for _ in range(4))
        A = gen_diag_dom_A()
        # Make row 3 almost collinear with row 0 (perturbation 2^-12)
        A[3] = [A[0][j] for j in range(4)]
        A[3][3] += Q(1, 4096)
        Qten = gen_quad(4)
        Qten[3][0][0] = Q(1, 1)
        r = Q(1, 16)
        delta = tuple(Q(rng.randint(-1, 1), 4096) for _ in range(4))
        x0 = tuple(x_star[i] + delta[i] for i in range(4))
        F0, J0, w, q = eval_generic_quadratic(A, Qten, x_star, x0)
        Y = build_preconditioner(J0, Y_SCALE_EXP2)
        kc = check_row_lipschitz_krawczyk(x0, r, F0, J0, Y, w, q)
        require((not kc.certified) and kc.kappa_max >= 1, f"neg_ill {idx} unexpectedly certified")
        out.append(NullSystemCert(
            sys_id=f"neg_ill_{idx:02d}", category="neg_ill_cond",
            expected_cert=False, certified=kc.certified, root_contained=False,
            r=r, kappa_max=kc.kappa_max, rho_over_r_max=kc.rho_over_r_max,
            x0=x0, x_star=x_star,
        ))

    # 5 displaced-centre negative controls (kappa < 1, but x* outside box => rho >= r)
    for idx in range(5):
        x_star = tuple(Q(rng.randint(-3, 3), 8) for _ in range(4))
        A = gen_diag_dom_A()
        Qten = gen_quad(16)
        r = Q(1, 256)
        x0 = (x_star[0] + Q(3) * r, x_star[1], x_star[2], x_star[3])
        F0, J0, w, q = eval_generic_quadratic(A, Qten, x_star, x0)
        Y = build_preconditioner(J0, Y_SCALE_EXP2)
        kc = check_row_lipschitz_krawczyk(x0, r, F0, J0, Y, w, q)
        require((not kc.certified) and kc.kappa_max < 1 and kc.rho_over_r_max >= 1,
                f"neg_disp {idx} unexpected result")
        out.append(NullSystemCert(
            sys_id=f"neg_disp_{idx:02d}", category="neg_displaced_c",
            expected_cert=False, certified=kc.certified, root_contained=False,
            r=r, kappa_max=kc.kappa_max, rho_over_r_max=kc.rho_over_r_max,
            x0=x0, x_star=x_star,
        ))

    return out


def generate_certificate_lines() -> List[str]:
    lines: List[str] = []
    lines.append("CFRP_ROW_LIPSCHITZ_KRAWCZYK_CERT_V1")
    lines.append(f"CONSTANTS sqrt_exp2={SQRT_SCALE_EXP2} center_exp2={CENTER_SCALE_EXP2} "
                 f"y_exp2={Y_SCALE_EXP2} bisect={BISECT_STEPS}")

    sections = [certify_section(spec) for spec in build_section_suite()]
    smooth_cnt = sum(1 for sc in sections if sc.status == "CERTIFIED_SMOOTH")
    kink_cnt = sum(1 for sc in sections if sc.status == "KINK_STRADDLING")
    lines.append(f"SECTIONS count={len(sections)} smooth={smooth_cnt} kink={kink_cnt}")

    for sc in sections:
        c_box: QI = sc.cap["c"]  # type: ignore[assignment]
        es_box: QI = sc.cap["es"]  # type: ignore[assignment]
        Mn_box: QI = sc.cap["Mn"]  # type: ignore[assignment]
        phi_box: QI = sc.cap["phi"]  # type: ignore[assignment]
        phiMn_box: QI = sc.cap["phiMn"]  # type: ignore[assignment]
        duct: str = sc.cap["ductility"]  # type: ignore[assignment]
        lines.append(
            f"SEC {sc.spec.name} status={sc.status} mode={sc.mode_label} "
            f"ts={sc.ts_branch} cs={sc.cs_branch} duct={duct} "
            f"r_exp2={sc.r_exp2} kink={sc.kink_type} exact_kink={1 if sc.exact_root_on_kink else 0}"
        )
        lines.append(
            f"  KRAW kappa_dec={fmt_dec_ceil(sc.kappa_max, 15)} "
            f"rho_over_r_dec={fmt_dec_ceil(sc.rho_over_r_max, 15)} "
            f"clarke_q_dec={fmt_dec_ceil(sc.kink_clarke_q_max, 15)} "
            f"kink_L_k={fmt_dec_ceil(sc.kink_left_kappa, 15)} "
            f"kink_R_k={fmt_dec_ceil(sc.kink_right_kappa, 15)}"
        )
        lines.append(
            f"  SLOPE left_dec={fmt_dec_floor(sc.kink_slope_left, 9)} "
            f"right_dec={fmt_dec_floor(sc.kink_slope_right, 9)}"
        )
        lines.append(
            f"  BOX_DEC c=[{fmt_dec_floor(c_box.lo, 12)},{fmt_dec_ceil(c_box.hi, 12)}] "
            f"es=[{fmt_dec_floor(es_box.lo, 22)},{fmt_dec_ceil(es_box.hi, 22)}] "
            f"phi=[{fmt_dec_floor(phi_box.lo, 22)},{fmt_dec_ceil(phi_box.hi, 22)}] "
            f"Mn=[{fmt_dec_floor(Mn_box.lo, 12)},{fmt_dec_ceil(Mn_box.hi, 12)}] "
            f"phiMn=[{fmt_dec_floor(phiMn_box.lo, 12)},{fmt_dec_ceil(phiMn_box.hi, 12)}]"
        )
        lines.append(
            f"  EXACT_Q u0={fmt_q(sc.u0[0])},{fmt_q(sc.u0[1])},{fmt_q(sc.u0[2])},{fmt_q(sc.u0[3])} "
            f"efd={fmt_q(sc.mat.efd_lim.lo)},{fmt_q(sc.mat.efd_lim.hi)} "
            f"c={fmt_q(c_box.lo)},{fmt_q(c_box.hi)} "
            f"kappa={fmt_q(sc.kappa_max)} rho_r={fmt_q(sc.rho_over_r_max)}"
        )

    nulls = run_matched_null_suite()
    pos_cnt = sum(1 for n in nulls if n.expected_cert and n.certified and n.root_contained)
    neg_cnt = sum(1 for n in nulls if (not n.expected_cert) and (not n.certified))
    lines.append(f"NULL_SUITE count={len(nulls)} pos_certified={pos_cnt} neg_rejected={neg_cnt}")
    for nc in nulls:
        lines.append(
            f"NULL {nc.sys_id} cat={nc.category} exp={1 if nc.expected_cert else 0} "
            f"cert={1 if nc.certified else 0} cont={1 if nc.root_contained else 0} "
            f"r={fmt_q(nc.r)} kappa_dec={fmt_dec_ceil(nc.kappa_max, 12)} "
            f"rho_r_dec={fmt_dec_ceil(nc.rho_over_r_max, 12)} "
            f"kappa={fmt_q(nc.kappa_max)} rho_r={fmt_q(nc.rho_over_r_max)}"
        )

    lines.append(
        f"SUMMARY sections={len(sections)} smooth={smooth_cnt} kink={kink_cnt} "
        f"null_pos={pos_cnt}/50 null_neg={neg_cnt}/15 verdict=PASS"
    )
    return lines


def parse_kv(tokens: Sequence[str], expected_keys: Optional[Sequence[str]] = None) -> Dict[str, str]:
    kv: Dict[str, str] = {}
    for tok in tokens:
        require("=" in tok, f"missing '=' in token: {tok}")
        k, v = tok.split("=", 1)
        require(k not in kv, f"duplicate key: {k}")
        kv[k] = v
    if expected_keys is not None:
        require(set(kv.keys()) == set(expected_keys),
                f"key set mismatch: got {sorted(kv.keys())}, expected {sorted(expected_keys)}")
    return kv


def verify_certificate_text(text: str) -> str:
    """Fail-closed independent structural & semantic verifier for certificate.txt."""
    require("\r" not in text, "CR byte forbidden in canonical certificate")
    require(text.isascii(), "non-ASCII byte forbidden in canonical certificate")
    lines = text.splitlines()
    require(len(lines) >= 10, "certificate too short")
    require(lines[0] == "CFRP_ROW_LIPSCHITZ_KRAWCZYK_CERT_V1", "bad header")
    require(
        lines[1] == (f"CONSTANTS sqrt_exp2={SQRT_SCALE_EXP2} center_exp2={CENTER_SCALE_EXP2} "
                     f"y_exp2={Y_SCALE_EXP2} bisect={BISECT_STEPS}"),
        "constants line mismatch",
    )

    sec_hdr = parse_kv(lines[2].split()[1:], ("count", "smooth", "kink"))
    require(lines[2].startswith("SECTIONS "), "missing SECTIONS header")
    specs = {sp.name: sp for sp in build_section_suite()}
    require(int(sec_hdr["count"]) == len(specs), "section count mismatch")

    idx = 3
    seen_secs: set[str] = set()
    smooth_seen = 0
    kink_seen = 0
    for _ in range(len(specs)):
        require(idx + 4 < len(lines), "truncated section block")
        l_sec = lines[idx].split()
        l_kraw = lines[idx + 1].split()
        l_slope = lines[idx + 2].split()
        l_box = lines[idx + 3].split()
        l_exq = lines[idx + 4].split()
        idx += 5

        require(l_sec[0] == "SEC", f"expected SEC, got {l_sec[0]}")
        require(l_kraw[0] == "KRAW" and l_slope[0] == "SLOPE"
                and l_box[0] == "BOX_DEC" and l_exq[0] == "EXACT_Q",
                "malformed section sublines")
        name = l_sec[1]
        require(name in specs and name not in seen_secs, f"unknown/duplicate section {name}")
        seen_secs.add(name)

        kv_sec = parse_kv(
            l_sec[2:], ("status", "mode", "ts", "cs", "duct", "r_exp2", "kink", "exact_kink")
        )
        kv_kraw = parse_kv(
            l_kraw[1:], ("kappa_dec", "rho_over_r_dec", "clarke_q_dec", "kink_L_k", "kink_R_k")
        )
        kv_slope = parse_kv(l_slope[1:], ("left_dec", "right_dec"))
        kv_box = parse_kv(l_box[1:], ("c", "es", "phi", "Mn", "phiMn"))
        kv_exq = parse_kv(l_exq[1:], ("u0", "efd", "c", "kappa", "rho_r"))

        # Re-verify section independently from exact-Q equations
        spec = specs[name]
        mat = derive_material(spec)

        # Parse and independently check efd bracket from certificate
        efd_parts = kv_exq["efd"].split(",")
        require(len(efd_parts) == 2, "bad efd pair")
        efd_lo = parse_rational(efd_parts[0])
        efd_hi = parse_rational(efd_parts[1])
        require(efd_lo == mat.efd_lim.lo and efd_hi == mat.efd_lim.hi,
                f"{name}: efd bracket mismatch")

        # Parse u0, c_box, kappa, rho_r
        u0_parts = kv_exq["u0"].split(",")
        require(len(u0_parts) == 4, "bad u0 tuple")
        u0 = tuple(parse_rational(t) for t in u0_parts)
        c_parts = kv_exq["c"].split(",")
        require(len(c_parts) == 2, "bad c pair")
        c_lo = parse_rational(c_parts[0])
        c_hi = parse_rational(c_parts[1])
        require(0 < c_lo <= c_hi < spec.d, f"{name}: invalid c bracket")
        kappa_claimed = parse_rational(kv_exq["kappa"])
        rho_r_claimed = parse_rational(kv_exq["rho_r"])
        r_exp2 = int(kv_sec["r_exp2"])
        require(1 <= r_exp2 <= 80, f"{name}: invalid r_exp2")
        r = Q(1, 1 << r_exp2)

        status = kv_sec["status"]
        mode_lbl = kv_sec["mode"]
        ts_b = kv_sec["ts"]
        cs_b = kv_sec["cs"]

        if status == "CERTIFIED_SMOOTH":
            smooth_seen += 1
            require(kv_sec["kink"] == "NONE", f"{name}: smooth status has kink tag")
            mode_b = "debonding" if mode_lbl in ("debonding", "rupture_cap") else mode_lbl
            require(mode_b in ("debonding", "crushing"), f"{name}: invalid smooth mode")
            if mode_lbl == "rupture_cap":
                require(mat.cap_status == "capped", f"{name}: false rupture_cap claim")
            elif mode_lbl == "debonding":
                require(mat.cap_status == "raw", f"{name}: false raw debonding claim")
            ok_int, issues = check_regime_interior(spec, mat, u0, r, mode_b, ts_b, cs_b)
            require(ok_int, f"{name}: smooth box violates regime interior {issues}")
            F0, J0, w, q, eta = eval_4d_system(spec, mat, u0, mode_b, ts_b, cs_b, mat.L0.mid)
            Y = build_preconditioner(J0, Y_SCALE_EXP2)
            kc = check_row_lipschitz_krawczyk(u0, r, F0, J0, Y, w, q, eta)
            require(kc.certified, f"{name}: row-Lipschitz Krawczyk failed")
            require(kappa_claimed < Q(1) and rho_r_claimed < Q(1),
                    f"{name}: non-contractive claimed bounds")
            require(kappa_claimed == kc.kappa_max and rho_r_claimed == kc.rho_over_r_max,
                    f"{name}: kappa/rho_r mismatch")
            require(c_lo == spec.df * kc.enclosure[0].lo and c_hi == spec.df * kc.enclosure[0].hi,
                    f"{name}: c enclosure mismatch")
        elif status == "KINK_STRADDLING":
            kink_seen += 1
            kink_tag = kv_sec["kink"]
            require(kink_tag.startswith("KINK_") and mode_lbl == kink_tag,
                    f"{name}: bad kink tag")
            # Confirm smooth interior truly fails at r = 2^-72
            mode_pt, ts_pt, cs_pt = classify_point_branches(spec, mat, u0)
            ok_int, _ = check_regime_interior(spec, mat, u0, Q(1, 1 << 72), mode_pt, ts_pt, cs_pt)
            require(not ok_int, f"{name}: falsely marked KINK_STRADDLING on smooth point")
            if kv_sec["exact_kink"] == "1":
                require(c_lo == c_hi, f"{name}: exact_kink requires c_lo == c_hi")
                g0 = force_balance_1d_interval(spec, mat, c_lo)
                require(g0.lo == 0 and g0.hi == 0, f"{name}: exact_kink residual nonzero")
                eps = Q(1, 1 << 20)
                require(force_balance_1d_interval(spec, mat, c_lo - eps).hi < 0 and
                        force_balance_1d_interval(spec, mat, c_hi + eps).lo > 0,
                        f"{name}: kink sign change failed")
            else:
                require(c_lo < c_hi, f"{name}: non-exact kink requires c_lo < c_hi")
                require(force_balance_1d_interval(spec, mat, c_lo).hi < 0 and
                        force_balance_1d_interval(spec, mat, c_hi).lo > 0,
                        f"{name}: kink bracket sign change failed")
        else:
            raise CertError(f"{name}: unknown status {status}")

        # Independently recompute reference cert and verify full exact & decimal match
        ref = certify_section(spec)
        require(ref.status == status and ref.mode_label == mode_lbl,
                f"{name}: status/mode diverges from recomputed reference")
        require(ref.ts_branch == ts_b and ref.cs_branch == cs_b,
                f"{name}: steel branch diverges from recomputed reference")
        require(ref.r_exp2 == r_exp2, f"{name}: r_exp2 diverges from reference")
        require(kv_sec["kink"] == ref.kink_type, f"{name}: kink tag diverges from reference")
        require(kv_sec["exact_kink"] == ("1" if ref.exact_root_on_kink else "0"),
                f"{name}: exact_kink flag diverges from reference")
        require(u0 == ref.u0, f"{name}: u0 diverges from reference")
        require(c_lo == ref.c_box.lo and c_hi == ref.c_box.hi,
                f"{name}: exact c_box diverges from reference")
        require(kappa_claimed == ref.kappa_max and rho_r_claimed == ref.rho_over_r_max,
                f"{name}: exact kappa/rho_r diverges from reference")
        require(ref.cap["ductility"] == kv_sec["duct"], f"{name}: ductility mismatch")
        ref_Mn: QI = ref.cap["Mn"]  # type: ignore[assignment]
        ref_phi: QI = ref.cap["phi"]  # type: ignore[assignment]
        ref_phiMn: QI = ref.cap["phiMn"]  # type: ignore[assignment]
        ref_es: QI = ref.cap["es"]  # type: ignore[assignment]
        ref_c: QI = ref.cap["c"]  # type: ignore[assignment]
        require(kv_box["c"] == f"[{fmt_dec_floor(ref_c.lo, 12)},{fmt_dec_ceil(ref_c.hi, 12)}]",
                f"{name}: c_dec mismatch")
        require(kv_box["es"] == f"[{fmt_dec_floor(ref_es.lo, 22)},{fmt_dec_ceil(ref_es.hi, 22)}]",
                f"{name}: es_dec mismatch")
        require(kv_box["phi"] == f"[{fmt_dec_floor(ref_phi.lo, 22)},{fmt_dec_ceil(ref_phi.hi, 22)}]",
                f"{name}: phi_dec mismatch")
        require(kv_box["Mn"] == f"[{fmt_dec_floor(ref_Mn.lo, 12)},{fmt_dec_ceil(ref_Mn.hi, 12)}]",
                f"{name}: Mn_dec mismatch")
        require(kv_box["phiMn"] == f"[{fmt_dec_floor(ref_phiMn.lo, 12)},{fmt_dec_ceil(ref_phiMn.hi, 12)}]",
                f"{name}: phiMn_dec mismatch")
        require(kv_kraw["kappa_dec"] == fmt_dec_ceil(ref.kappa_max, 15) and
                kv_kraw["rho_over_r_dec"] == fmt_dec_ceil(ref.rho_over_r_max, 15) and
                kv_kraw["clarke_q_dec"] == fmt_dec_ceil(ref.kink_clarke_q_max, 15) and
                kv_kraw["kink_L_k"] == fmt_dec_ceil(ref.kink_left_kappa, 15) and
                kv_kraw["kink_R_k"] == fmt_dec_ceil(ref.kink_right_kappa, 15),
                f"{name}: KRAW line mismatch")
        require(kv_slope["left_dec"] == fmt_dec_floor(ref.kink_slope_left, 9) and
                kv_slope["right_dec"] == fmt_dec_floor(ref.kink_slope_right, 9),
                f"{name}: SLOPE line mismatch")

    require(smooth_seen == int(sec_hdr["smooth"]) and kink_seen == int(sec_hdr["kink"]),
            "section smooth/kink summary count mismatch")

    # Verify matched null suite
    require(idx < len(lines) and lines[idx].startswith("NULL_SUITE "), "missing NULL_SUITE header")
    ns_hdr = parse_kv(lines[idx].split()[1:], ("count", "pos_certified", "neg_rejected"))
    idx += 1
    ref_nulls = run_matched_null_suite()
    require(int(ns_hdr["count"]) == len(ref_nulls), "null suite count mismatch")

    pos_ok = 0
    neg_ok = 0
    for ref_nc in ref_nulls:
        require(idx < len(lines), "truncated NULL_SUITE")
        toks = lines[idx].split()
        idx += 1
        require(toks[0] == "NULL" and toks[1] == ref_nc.sys_id, f"null row mismatch: {toks[:2]}")
        kv = parse_kv(
            toks[2:], ("cat", "exp", "cert", "cont", "r", "kappa_dec", "rho_r_dec", "kappa", "rho_r")
        )
        require(kv["cat"] == ref_nc.category, f"{ref_nc.sys_id}: category mismatch")
        exp_flag = int(kv["exp"])
        cert_flag = int(kv["cert"])
        cont_flag = int(kv["cont"])
        r_val = parse_rational(kv["r"])
        k_val = parse_rational(kv["kappa"])
        rr_val = parse_rational(kv["rho_r"])
        require(r_val == ref_nc.r and k_val == ref_nc.kappa_max and rr_val == ref_nc.rho_over_r_max,
                f"{ref_nc.sys_id}: exact rational Krawczyk mismatch")
        require(kv["kappa_dec"] == fmt_dec_ceil(ref_nc.kappa_max, 12) and
                kv["rho_r_dec"] == fmt_dec_ceil(ref_nc.rho_over_r_max, 12),
                f"{ref_nc.sys_id}: decimal Krawczyk mismatch")
        if exp_flag == 1:
            require(cert_flag == 1 and cont_flag == 1 and k_val < 1 and rr_val < 1,
                    f"{ref_nc.sys_id}: positive null failed")
            pos_ok += 1
        else:
            require(exp_flag == 0 and cert_flag == 0 and cont_flag == 0 and
                    (k_val >= 1 or rr_val >= 1),
                    f"{ref_nc.sys_id}: negative null accepted")
            neg_ok += 1

    require(pos_ok == int(ns_hdr["pos_certified"]) == 50, "positive null count mismatch")
    require(neg_ok == int(ns_hdr["neg_rejected"]) == 15, "negative null count mismatch")

    require(idx == len(lines) - 1, "trailing or missing SUMMARY line")
    expected_summary = (
        f"SUMMARY sections={len(specs)} smooth={smooth_seen} kink={kink_seen} "
        f"null_pos={pos_ok}/50 null_neg={neg_ok}/15 verdict=PASS"
    )
    require(lines[idx] == expected_summary, "SUMMARY mismatch")
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def main(argv: Sequence[str]) -> int:
    if len(argv) == 2 and argv[1] == "--generate":
        out = "\n".join(generate_certificate_lines()) + "\n"
        sys.stdout.write(out)
        return 0
    if len(argv) == 3 and argv[1] == "--verify":
        try:
            raw = Path(argv[2]).read_bytes()
            require(b"\r" not in raw, "CR byte forbidden in canonical certificate")
            text = raw.decode("ascii")
            digest = verify_certificate_text(text)
        except (OSError, UnicodeDecodeError, CertError, ValueError, KeyError, IndexError) as exc:
            sys.stderr.write(f"FAIL: {exc}\n")
            return 1
        sys.stdout.write(f"VERIFIED sha256={digest}\n")
        return 0
    sys.stderr.write("Usage: krawczyk_cert.py --generate | --verify <certificate.txt>\n")
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
