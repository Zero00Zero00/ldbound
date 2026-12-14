"""Core frequency-constrained LD direction bound calculations for 2-variant conditional analysis."""
from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import product
from statistics import NormalDist
from typing import Optional, Tuple

Z_BONF_95 = NormalDist().inv_cdf(1.0 - 0.05 / 4.0)  # 2.497705474...


@dataclass(frozen=True)
class PairInput:
    """Harmonized marginal summary statistics for a linked two-variant cis pair."""
    beta1: float
    se1: float
    eaf1: float
    beta2: float
    se2: float
    eaf2: float
    r_ref: Optional[float] = None
    s_ref: Optional[float] = None


@dataclass(frozen=True)
class PairResult:
    """Frequency-constrained direction bounds and pre-COJO diagnostic gate status."""
    r_min: float
    r_max: float
    s_raw: float
    stable1: bool
    stable2: bool
    sign1: int  # -1, 0 (unstable), +1
    sign2: int
    r_point1: Optional[float]
    r_point2: Optional[float]
    r_zero_interval1: Optional[Tuple[float, float]]
    r_zero_interval2: Optional[Tuple[float, float]]
    ref_oob: Optional[bool]
    ref_s_mismatch: Optional[bool]
    gate_status1: str
    gate_status2: str


def frequency_bounds(p1: float, p2: float) -> Tuple[float, float, float]:
    """Return (r_min, r_max, s_raw) under random haplotype pairing for effect-allele frequencies (p1, p2)."""
    if not (0.0 < p1 < 1.0 and 0.0 < p2 < 1.0):
        raise ValueError(f"Allele frequencies must be in (0, 1); got ({p1}, {p2})")
    denom = math.sqrt(p1 * (1.0 - p1) * p2 * (1.0 - p2))
    r_min = (max(0.0, p1 + p2 - 1.0) - p1 * p2) / denom
    r_max = (min(p1, p2) - p1 * p2) / denom
    s_raw = math.sqrt((p2 * (1.0 - p2)) / (p1 * (1.0 - p1)))
    return r_min, r_max, s_raw


def conditional_2snp(beta1: float, beta2: float, r: float, s: float) -> Tuple[float, float]:
    """Exact 2-variant joint additive coefficients from marginal effects (beta1, beta2) and (r, s)."""
    if abs(r) >= 1.0:
        raise ValueError(f"Signed dosage correlation |r| must be < 1; got {r}")
    denom = 1.0 - r * r
    theta1 = (beta1 - r * s * beta2) / denom
    theta2 = (beta2 - r * (beta1 / s)) / denom
    return theta1, theta2


def _analyze_one(beta: Tuple[float, float], se: Tuple[float, float], s: float,
                 bounds: Tuple[float, float], idx: int, z: float):
    lo, hi = bounds
    other = 1 - idx
    k = s if idx == 0 else 1.0 / s
    ci = [(beta[0] - z * se[0], beta[0] + z * se[0]),
          (beta[1] - z * se[1], beta[1] + z * se[1])]
    terms = [(b[idx], -k * b[other]) for b in product(*ci)]
    r_point = (beta[idx] / (k * beta[other])) if beta[other] != 0.0 else None
    if r_point is not None and not (lo <= r_point <= hi):
        r_point_in = None
    else:
        r_point_in = r_point

    cand_pts = sorted({lo, hi, *(-a / b for a, b in terms if b != 0.0 and lo < -a / b < hi)})
    eps_pts = [max(-0.9999999, min(0.9999999, x)) for x in cand_pts]

    def env(r_val: float) -> Tuple[float, float]:
        vals = [a + b * r_val for a, b in terms]
        return min(vals), max(vals)

    zero_pts = []
    signs = set()
    for r_val in eps_pts:
        mn, mx = env(r_val)
        if mn <= 0.0 <= mx:
            signs.add(0)
            zero_pts.append(r_val)
        elif mx < 0.0:
            signs.add(-1)
        else:
            signs.add(1)

    # Also check midpoints between critical points
    for a_r, b_r in zip(eps_pts[:-1], eps_pts[1:]):
        mid = 0.5 * (a_r + b_r)
        mn, mx = env(mid)
        if mn <= 0.0 <= mx:
            signs.add(0)
            zero_pts.append(a_r)
            zero_pts.append(b_r)

    is_stable = (len(signs) == 1 and 0 not in signs)
    sign_val = next(iter(signs)) if is_stable else 0
    zero_iv = (min(zero_pts), max(zero_pts)) if zero_pts else None
    return is_stable, sign_val, r_point_in, zero_iv


def evaluate_pair(inp: PairInput, alpha: float = 0.05, n_tests: int = 2, s_ratio_tol: float = 1.25) -> PairResult:
    """Run two-gate pre-COJO frequency-constrained direction diagnostic on a variant pair."""
    z = NormalDist().inv_cdf(1.0 - alpha / (2.0 * n_tests))
    r_min, r_max, s_raw = frequency_bounds(inp.eaf1, inp.eaf2)
    st1, sg1, rp1, ziv1 = _analyze_one(
        (inp.beta1, inp.beta2), (inp.se1, inp.se2), s_raw, (r_min, r_max), 0, z
    )
    st2, sg2, rp2, ziv2 = _analyze_one(
        (inp.beta1, inp.beta2), (inp.se1, inp.se2), s_raw, (r_min, r_max), 1, z
    )

    if math.isclose(r_min, -1.0, rel_tol=0.0, abs_tol=1e-12) or math.isclose(r_max, 1.0, rel_tol=0.0, abs_tol=1e-12):
        st1, st2, sg1, sg2 = False, False, 0, 0

    ref_oob = None
    ref_s_mismatch = None
    if inp.r_ref is not None and not math.isnan(inp.r_ref):
        ref_oob = (inp.r_ref < r_min - 1e-6) or (inp.r_ref > r_max + 1e-6)
    if inp.s_ref is not None and not math.isnan(inp.s_ref) and inp.s_ref > 0:
        ratio = inp.s_ref / s_raw
        ref_s_mismatch = (ratio > s_ratio_tol) or (ratio < 1.0 / s_ratio_tol)

    def label(is_stable: bool) -> str:
        if not is_stable:
            return "WARN_UNSTABLE"
        return "PASS_STABLE"

    return PairResult(
        r_min=r_min,
        r_max=r_max,
        s_raw=s_raw,
        stable1=st1,
        stable2=st2,
        sign1=sg1,
        sign2=sg2,
        r_point1=rp1,
        r_point2=rp2,
        r_zero_interval1=ziv1,
        r_zero_interval2=ziv2,
        ref_oob=ref_oob,
        ref_s_mismatch=ref_s_mismatch,
        gate_status1=label(st1),
        gate_status2=label(st2),
    )
