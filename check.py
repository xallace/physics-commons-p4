#!/usr/bin/env python3
"""
Exact rational + Sturm-sequence verifier for OpenRSI Physics Commons candidate:
  LBM-D3-M9-R6-Q150
  Maximum continuous thermal stability ratio T_max / T_min of a compact
  O_h-symmetric 3D on-lattice 9th-order Gauss-Hermite velocity set (R <= 6, Q <= 150).

Zero floating-point arithmetic is used in the mathematical proof of validity:
every moment matrix entry is an exact integer, every basis inverse is solved
exactly over Q[T] via fractions.Fraction, and non-negativity of all 11 degree-4
weight polynomials on every closed sub-interval [t_r, t_{r+1}] (with rational
or exact isolated algebraic endpoints) is proved via square-free decomposition
and Sturm's theorem.

Usage:
  python check.py submission.json
  python check.py --selftest
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Pinned problem constants
# ---------------------------------------------------------------------------
INSTANCE_ID = "LBM-D3-M9-R6-Q150"
MAX_RADIUS = 6
MAX_Q = 150
QUADRATURE_DEGREE = 9
MAX_SEGMENTS = 64
MAX_RATIONAL_DIGITS = 80
CLAIMED_RATIO_TOL = 1e-6

# Current certified baseline record (verified by exact Sturm certificate in record_submission.json)
RECORD_RATIO = 3.49565008  # Q=147, 13 shells, R=6, K=5 exact algebraic segments
RECORD_MARGIN = 1e-4

# The 11 independent even O_h-invariant monomials (p, q, r) up to degree 8
# and their exact Gaussian moment coefficients (p-1)!! (q-1)!! (r-1)!! * T^((p+q+r)/2)
MOMENTS: List[Tuple[int, int, int, int, int]] = [
    # (p, q, r, coeff, degree_in_T)
    (0, 0, 0, 1, 0),
    (2, 0, 0, 1, 1),
    (4, 0, 0, 3, 2),
    (2, 2, 0, 1, 2),
    (6, 0, 0, 15, 3),
    (4, 2, 0, 3, 3),
    (2, 2, 2, 1, 3),
    (8, 0, 0, 105, 4),
    (6, 2, 0, 15, 4),
    (4, 4, 0, 9, 4),
    (4, 2, 2, 3, 4),
]
N_EQ = len(MOMENTS)  # 11


# ---------------------------------------------------------------------------
# Exact O_h shell geometry
# ---------------------------------------------------------------------------
def shell_orbit(a: int, b: int, c: int) -> List[Tuple[int, int, int]]:
    pts = set()
    for perm in itertools.permutations((a, b, c)):
        for sx in (-1, 1):
            for sy in (-1, 1):
                for sz in (-1, 1):
                    pts.add((sx * perm[0], sy * perm[1], sz * perm[2]))
    return sorted(pts)


def shell_moment_column(a: int, b: int, c: int) -> Tuple[int, List[int]]:
    pts = shell_orbit(a, b, c)
    col = []
    for p, q, r, _, _ in MOMENTS:
        s = 0
        for x, y, z in pts:
            s += (x ** p) * (y ** q) * (z ** r)
        col.append(s)
    return len(pts), col


# ---------------------------------------------------------------------------
# Exact univariate polynomial arithmetic over Q[T]
# Representation: list of Fraction [c0, c1, ..., cd], trimmed so cd != 0 (or [] for 0)
# ---------------------------------------------------------------------------
Poly = List[Fraction]


def poly_trim(p: Sequence[Fraction]) -> Poly:
    res = list(p)
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_deg(p: Poly) -> int:
    return len(p) - 1


def poly_eval(p: Poly, x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_add(a: Poly, b: Poly) -> Poly:
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return poly_trim(res)


def poly_sub(a: Poly, b: Poly) -> Poly:
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    return poly_trim(res)


def poly_neg(a: Poly) -> Poly:
    return [-c for c in a]


def poly_mul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb == 0:
                continue
            res[i + j] += ca * cb
    return poly_trim(res)


def poly_scale(a: Poly, s: Fraction) -> Poly:
    if s == 0 or not a:
        return []
    return [c * s for c in a]


def poly_monic(a: Poly) -> Poly:
    a = poly_trim(a)
    if not a:
        return []
    inv = Fraction(1, 1) / a[-1]
    return [c * inv for c in a]


def poly_divmod(a: Poly, b: Poly) -> Tuple[Poly, Poly]:
    a = poly_trim(a)
    b = poly_trim(b)
    if not b:
        raise ZeroDivisionError("Polynomial division by zero")
    da = poly_deg(a)
    db = poly_deg(b)
    if da < db:
        return [], a
    rem = list(a)
    quot = [Fraction(0)] * (da - db + 1)
    lb = b[-1]
    for k in range(da - db, -1, -1):
        coeff = rem[k + db] / lb
        quot[k] = coeff
        if coeff != 0:
            for j in range(db + 1):
                rem[k + j] -= coeff * b[j]
    return poly_trim(quot), poly_trim(rem)


def poly_gcd(a: Poly, b: Poly) -> Poly:
    a = poly_monic(a)
    b = poly_monic(b)
    while b:
        _, r = poly_divmod(a, b)
        a, b = b, poly_monic(r)
    return a


def poly_deriv(a: Poly) -> Poly:
    if len(a) <= 1:
        return []
    return poly_trim([a[i] * i for i in range(1, len(a))])


def poly_squarefree_part(a: Poly) -> Poly:
    a = poly_trim(a)
    if not a:
        return []
    g = poly_gcd(a, poly_deriv(a))
    q, r = poly_divmod(a, g)
    assert not r
    return poly_monic(q)


def poly_odd_multiplicity_part(a: Poly) -> Tuple[int, Poly]:
    """
    Factor a(T) = c * prod_k g_k(T)^k (g_k monic square-free pairwise coprime).
    Returns (sign_of_leading_coeff, h) where h = prod_{k odd} g_k(T) is monic
    square-free. Then a(T) has the exact same sign as sign_lead * h(T) at every
    point where a(T) != 0, and a(T) >= 0 on an interval iff a(T) >= 0 at one
    non-root test point and h has no roots in the open interval.
    """
    a = poly_trim(a)
    if not a:
        return 0, []
    lead_sign = 1 if a[-1] > 0 else -1
    f = poly_monic(a)
    h: Poly = [Fraction(1)]
    while poly_deg(f) > 0:
        sf = poly_squarefree_part(f)
        # Divide out all powers of sf, counting multiplicity per factor via gcd
        # More cleanly: Yun/repeated squarefree peel
        f_next, rem = poly_divmod(f, sf)
        assert not rem
        # Factors appearing in sf but NOT in f_next have multiplicity 1 in current f.
        # In general, peel layer by layer: f = prod_{i>=1} sf_i where sf_1 >= sf_2 >= ...
        # A root has multiplicity m iff it divides sf_1, ..., sf_m.
        # So parity of m is XOR of membership across layers!
        # Maintain h_cur = squarefree product of factors with odd count so far:
        # symmetric difference of sets S(h) and S(sf) = (h / g) * (sf / g), g = gcd(h, sf).
        g = poly_gcd(h, sf)
        h1, r1 = poly_divmod(h, g)
        s1, r2 = poly_divmod(sf, g)
        assert not r1 and not r2
        h = poly_monic(poly_mul(h1, s1))
        f = f_next
    return lead_sign, h


def sturm_chain(p: Poly) -> List[Poly]:
    """Sturm sequence for a square-free non-constant polynomial p."""
    p0 = poly_monic(p)
    p1 = poly_deriv(p0)
    chain = [p0]
    if p1:
        chain.append(p1)
    while len(chain) >= 2 and poly_deg(chain[-1]) > 0:
        _, rem = poly_divmod(chain[-2], chain[-1])
        if not rem:
            break
        # Normalize remainder by positive scalar to keep Fraction bit-length tiny
        neg_rem = poly_neg(rem)
        scale = abs(neg_rem[-1])
        chain.append([c / scale for c in neg_rem])
    return chain


def sturm_variations(chain: List[Poly], x: Fraction) -> int:
    signs = []
    for p in chain:
        v = poly_eval(p, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    changes = 0
    for i in range(len(signs) - 1):
        if signs[i] != signs[i + 1]:
            changes += 1
    return changes


def count_real_roots_open_closed(p_sf: Poly, lo: Fraction, hi: Fraction) -> int:
    """
    Exact number of real roots of square-free p_sf in the half-open interval (lo, hi],
    assuming p_sf(lo) != 0 and p_sf(hi) != 0 (so (lo, hi) == (lo, hi] == [lo, hi]).
    """
    if lo >= hi:
        return 0
    if poly_deg(p_sf) <= 0:
        return 0
    assert poly_eval(p_sf, lo) != 0 and poly_eval(p_sf, hi) != 0
    chain = sturm_chain(p_sf)
    return sturm_variations(chain, lo) - sturm_variations(chain, hi)


def count_real_roots_open_rational(p_sf: Poly, a: Fraction, b: Fraction) -> int:
    """Exact number of real roots of square-free p_sf in the open interval (a, b)."""
    if a >= b or poly_deg(p_sf) <= 0:
        return 0
    q = poly_monic(p_sf)
    if poly_eval(q, a) == 0:
        q, rem = poly_divmod(q, [-a, Fraction(1)])
        assert not rem
    if poly_eval(q, b) == 0:
        q, rem = poly_divmod(q, [-b, Fraction(1)])
        assert not rem
    if poly_deg(q) <= 0:
        return 0
    return count_real_roots_open_closed(q, a, b)


# ---------------------------------------------------------------------------
# Exact real-algebraic number representation (rational or isolated root)
# ---------------------------------------------------------------------------
class ExactReal:
    """
    Represents either:
      - an exact rational (is_rational=True, lo=hi=value, poly=[-value, 1]), or
      - the unique real root of a monic square-free polynomial `poly` in (lo, hi),
        guaranteed with poly(lo) * poly(hi) < 0 and Sturm root count == 1.
    """

    def __init__(self, poly: Poly, lo: Fraction, hi: Fraction, is_rational: bool = False):
        self.poly = poly_monic(poly)
        self.lo = lo
        self.hi = hi
        self.is_rational = is_rational

    @classmethod
    def from_rational(cls, val: Fraction) -> "ExactReal":
        return cls([-val, Fraction(1)], val, val, is_rational=True)

    @classmethod
    def from_isolated_root(cls, poly: Poly, lo: Fraction, hi: Fraction) -> "ExactReal":
        if lo >= hi:
            raise ValueError("Algebraic root bracket must satisfy lo < hi")
        sf = poly_squarefree_part(poly)
        if poly_deg(sf) <= 0:
            raise ValueError("Algebraic defining polynomial is constant")
        # If root happens to equal lo or hi, reject ambiguous open bracket
        vlo = poly_eval(sf, lo)
        vhi = poly_eval(sf, hi)
        if vlo == 0 or vhi == 0:
            raise ValueError("Algebraic defining polynomial vanishes at bracket endpoint; use rational breakpoint or tighten bracket")
        n_roots = count_real_roots_open_closed(sf, lo, hi)
        if n_roots != 1:
            raise ValueError(f"Algebraic bracket ({lo}, {hi}) must isolate exactly 1 real root, found {n_roots}")
        if (vlo > 0 and vhi > 0) or (vlo < 0 and vhi < 0):
            raise ValueError("Square-free defining polynomial must change sign across bracket")
        return cls(sf, lo, hi, is_rational=False)

    def refine_once(self) -> None:
        if self.is_rational:
            return
        mid = (self.lo + self.hi) / 2
        vm = poly_eval(self.poly, mid)
        if vm == 0:
            self.lo = mid
            self.hi = mid
            self.poly = [-mid, Fraction(1)]
            self.is_rational = True
            return
        vlo = poly_eval(self.poly, self.lo)
        if (vlo < 0 < vm) or (vlo > 0 > vm):
            self.hi = mid
        else:
            self.lo = mid

    def refine_to_width(self, max_width: Fraction) -> None:
        while not self.is_rational and (self.hi - self.lo) > max_width:
            self.refine_once()

    def is_zero_of(self, p: Poly) -> bool:
        p = poly_trim(p)
        if not p:
            return True
        if self.is_rational:
            return poly_eval(p, self.lo) == 0
        g = poly_gcd(p, self.poly)
        if poly_deg(g) == 0:
            return False
        # g divides self.poly, so g(lo) != 0 and g(hi) != 0 (since self.poly has no roots at lo/hi)
        return count_real_roots_open_closed(g, self.lo, self.hi) == 1

    def strictly_less_than(self, other: "ExactReal") -> bool:
        # First check exact equality
        if self.is_rational and other.is_rational:
            return self.lo < other.lo
        if self.hi < other.lo:
            return True
        if other.hi < self.lo:
            return False
        # Could they be equal? Check if gcd(self.poly, other.poly) has a root in intersection!
        g = poly_gcd(self.poly, other.poly)
        if poly_deg(g) > 0:
            # Refine until either separated or proven equal
            for _ in range(256):
                if self.hi < other.lo:
                    return True
                if other.hi < self.lo:
                    return False
                if self.is_rational and other.is_rational:
                    return self.lo < other.lo
                # Check if g has a root in overlap (max(lo), min(hi))
                a = max(self.lo, other.lo)
                b = min(self.hi, other.hi)
                if a == b and poly_eval(g, a) == 0:
                    return False
                if a < b:
                    # If g has 1 root in (self.lo, self.hi) AND 1 root in (other.lo, other.hi)
                    # AND g has 1 root in (a, b) (or at endpoint), they are the SAME root!
                    # Even simpler: check if self.is_zero_of(other.poly) and overlap isolates 1 root of g
                    if poly_eval(g, a) != 0 and poly_eval(g, b) != 0:
                        if count_real_roots_open_closed(g, a, b) == 1:
                            # Since self.poly has only 1 root in (self.lo, self.hi) and g|self.poly,
                            # that root MUST be in (a, b), same for other -> EQUAL!
                            return False
                self.refine_once()
                other.refine_once()
            return False
        # Coprime polynomials -> distinct roots; refine until brackets are disjoint
        while not (self.hi < other.lo or other.hi < self.lo):
            self.refine_once()
            other.refine_once()
        return self.hi < other.lo

    def isolate_away_from_poly(self, p_sf: Poly) -> None:
        """
        Assuming p_sf is square-free and p_sf(self) != 0, refine self's bracket
        until p_sf has ZERO roots in [self.lo, self.hi].
        """
        if self.is_rational:
            assert poly_eval(p_sf, self.lo) != 0
            return
        if poly_deg(p_sf) <= 0:
            return
        while True:
            if poly_eval(p_sf, self.lo) != 0 and poly_eval(p_sf, self.hi) != 0:
                if count_real_roots_open_closed(p_sf, self.lo, self.hi) == 0:
                    return
            self.refine_once()


def poly_nonnegative_on_exact_interval(p: Poly, alpha: ExactReal, beta: ExactReal) -> bool:
    """
    Mathematically EXACT decision procedure: returns True iff p(T) >= 0
    for EVERY real number T in the closed interval [alpha, beta] (assuming alpha < beta).
    """
    p = poly_trim(p)
    if not p:
        return True
    lead_sign, h = poly_odd_multiplicity_part(p)
    if poly_deg(h) == 0:
        return lead_sign > 0

    # Remove factors vanishing at alpha or beta from the square-free odd-multiplicity part h,
    # producing h_inner which does not vanish at alpha or beta and has the exact same
    # roots in the OPEN interval (alpha, beta) as h.
    h_inner = h
    if alpha.is_zero_of(h_inner):
        g = poly_gcd(h_inner, alpha.poly)
        h_inner, rem = poly_divmod(h_inner, g)
        assert not rem
        h_inner = poly_monic(h_inner)
    if beta.is_zero_of(h_inner):
        g = poly_gcd(h_inner, beta.poly)
        h_inner, rem = poly_divmod(h_inner, g)
        assert not rem
        h_inner = poly_monic(h_inner)

    # Separate alpha and beta brackets strictly: alpha.hi < beta.lo
    while not (alpha.hi < beta.lo):
        alpha.refine_once()
        beta.refine_once()

    # Isolate both brackets away from h_inner so h_inner has 0 roots in [alpha.lo, alpha.hi]
    # and 0 roots in [beta.lo, beta.hi].
    alpha.isolate_away_from_poly(h_inner)
    beta.isolate_away_from_poly(h_inner)
    while not (alpha.hi < beta.lo):
        alpha.refine_once()
        beta.refine_once()

    # Now all roots of h_inner in (alpha, beta) lie strictly inside (alpha.hi, beta.lo)!
    if poly_deg(h_inner) > 0:
        roots_inside = count_real_roots_open_closed(h_inner, alpha.hi, beta.lo)
        if roots_inside > 0:
            return False

    # Since h has NO sign-changing roots in (alpha, beta), p(T) has constant sign on (alpha, beta)
    # (except possibly isolated even-multiplicity zeros). Evaluate p at rational test points in (alpha.hi, beta.lo).
    a_r, b_r = alpha.hi, beta.lo
    for k in range(1, poly_deg(p) + 3):
        m = a_r + (b_r - a_r) * Fraction(k, poly_deg(p) + 4)
        val = poly_eval(p, m)
        if val != 0:
            return val > 0
    return True


# ---------------------------------------------------------------------------
# Exact rational linear system solver: B * W(T) = mu(T)
# ---------------------------------------------------------------------------
def solve_basis_polynomials(basis_cols: List[List[int]]) -> Optional[List[Poly]]:
    """
    Given 11 integer columns (length 11 each), solves B * W = C_rhs exactly over Q,
    where C_rhs[i, d] is the exact coefficient of T^d in moment i (d = 0..4).
    Returns list of 11 exact degree-<=4 polynomials w_j(T) in Q[T], or None if singular.
    """
    n = N_EQ
    assert len(basis_cols) == n
    # Augmented matrix: n rows x (n + 5) cols
    aug: List[List[Fraction]] = []
    for i in range(n):
        row = [Fraction(basis_cols[j][i]) for j in range(n)]
        rhs_row = [Fraction(0)] * 5
        _, _, _, coeff, deg_t = MOMENTS[i]
        rhs_row[deg_t] = Fraction(coeff)
        aug.append(row + rhs_row)

    # Exact Gauss-Jordan elimination over Q
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if aug[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return None
        if pivot != col:
            aug[col], aug[pivot] = aug[pivot], aug[col]
        pv = aug[col][col]
        row_c = aug[col]
        for j in range(col, n + 5):
            row_c[j] /= pv
        for r in range(n):
            if r == col:
                continue
            factor = aug[r][col]
            if factor != 0:
                row_r = aug[r]
                for j in range(col, n + 5):
                    row_r[j] -= factor * row_c[j]

    return [poly_trim(aug[j][n : n + 5]) for j in range(n)]


# ---------------------------------------------------------------------------
# Input parsing & full verification
# ---------------------------------------------------------------------------
def parse_exact_fraction(val: Any, label: str) -> Fraction:
    if isinstance(val, bool):
        raise ValueError(f"{label}: boolean not allowed as rational")
    if isinstance(val, int):
        f = Fraction(val)
    elif isinstance(val, str):
        s = val.strip()
        if not s:
            raise ValueError(f"{label}: empty string")
        f = Fraction(s)
    else:
        raise ValueError(f"{label}: must be integer or exact decimal/fraction string (not float)")
    if len(str(abs(f.numerator))) > MAX_RATIONAL_DIGITS or len(str(abs(f.denominator))) > MAX_RATIONAL_DIGITS:
        raise ValueError(f"{label}: rational exceeds {MAX_RATIONAL_DIGITS}-digit cap")
    return f


def verify_submission(data: Dict[str, Any]) -> Dict[str, Any]:
    def reject(reason: str) -> Dict[str, Any]:
        return {
            "valid": False,
            "instance": INSTANCE_ID,
            "error": reason,
        }

    try:
        if not isinstance(data, dict):
            return reject("Submission root must be a JSON object")
        if data.get("instance") != INSTANCE_ID:
            return reject(f"Expected instance '{INSTANCE_ID}', got '{data.get('instance')}'")

        # 1. Validate shells
        raw_shells = data.get("shells")
        if not isinstance(raw_shells, list) or len(raw_shells) < N_EQ:
            return reject(f"'shells' must be a list of at least {N_EQ} canonical O_h shells")

        shells: List[Tuple[int, int, int]] = []
        seen_shells = set()
        shell_sizes: List[int] = []
        shell_cols: List[List[int]] = []
        total_q = 0
        for idx, item in enumerate(raw_shells):
            if (
                not isinstance(item, list)
                or len(item) != 3
                or not all(isinstance(v, int) and not isinstance(v, bool) for v in item)
            ):
                return reject(f"shells[{idx}] must be a list of 3 integers [a, b, c]")
            a, b, c = item
            if not (0 <= a <= b <= c <= MAX_RADIUS):
                return reject(
                    f"shells[{idx}]={item} violates canonical radius rule 0 <= a <= b <= c <= {MAX_RADIUS}"
                )
            key = (a, b, c)
            if key in seen_shells:
                return reject(f"Duplicate shell {item}")
            seen_shells.add(key)
            sz, col = shell_moment_column(a, b, c)
            shells.append(key)
            shell_sizes.append(sz)
            shell_cols.append(col)
            total_q += sz

        if total_q > MAX_Q:
            return reject(f"Total velocity count Q={total_q} exceeds budget MAX_Q={MAX_Q}")

        # 2. Validate bases
        raw_bases = data.get("bases")
        if not isinstance(raw_bases, list) or not (1 <= len(raw_bases) <= MAX_SEGMENTS):
            return reject(f"'bases' must contain between 1 and {MAX_SEGMENTS} basis lists")

        K = len(raw_bases)
        basis_polys: List[List[Poly]] = []
        for r, b in enumerate(raw_bases):
            if (
                not isinstance(b, list)
                or len(b) != N_EQ
                or not all(isinstance(i, int) and not isinstance(i, bool) for i in b)
            ):
                return reject(f"bases[{r}] must be a list of {N_EQ} distinct integer shell indices")
            if len(set(b)) != N_EQ:
                return reject(f"bases[{r}] contains duplicate indices")
            if any(i < 0 or i >= len(shells) for i in b):
                return reject(f"bases[{r}] contains out-of-range shell index")
            polys = solve_basis_polynomials([shell_cols[i] for i in b])
            if polys is None:
                return reject(f"bases[{r}] moment matrix is singular")
            basis_polys.append(polys)

        # 3. Validate breakpoints (K + 1 strictly increasing positive ExactReal values)
        raw_bps = data.get("breakpoints")
        if not isinstance(raw_bps, list) or len(raw_bps) != K + 1:
            return reject(f"'breakpoints' must have length len(bases)+1 = {K + 1}")

        bps: List[ExactReal] = []
        for k, bp in enumerate(raw_bps):
            if not isinstance(bp, dict):
                return reject(f"breakpoints[{k}] must be an object")
            btype = bp.get("type")
            if btype == "rational":
                val = parse_exact_fraction(bp.get("value"), f"breakpoints[{k}].value")
                if val <= 0:
                    return reject(f"breakpoints[{k}] must be strictly positive, got {val}")
                bps.append(ExactReal.from_rational(val))
            elif btype == "algebraic":
                lo = parse_exact_fraction(bp.get("lo"), f"breakpoints[{k}].lo")
                hi = parse_exact_fraction(bp.get("hi"), f"breakpoints[{k}].hi")
                if lo <= 0:
                    return reject(f"breakpoints[{k}].lo must be strictly positive")
                if "poly" in bp:
                    raw_poly = bp["poly"]
                    if not isinstance(raw_poly, list) or not (2 <= len(raw_poly) <= 5):
                        return reject(f"breakpoints[{k}].poly must have 2..5 coefficients (degree 1..4)")
                    poly = [parse_exact_fraction(c, f"breakpoints[{k}].poly[{j}]") for j, c in enumerate(raw_poly)]
                elif "basis_index" in bp and "shell_pos" in bp:
                    bi = bp["basis_index"]
                    sp = bp["shell_pos"]
                    if (
                        not isinstance(bi, int)
                        or isinstance(bi, bool)
                        or not (0 <= bi < K)
                        or not isinstance(sp, int)
                        or isinstance(sp, bool)
                        or not (0 <= sp < N_EQ)
                    ):
                        return reject(f"breakpoints[{k}] has invalid basis_index or shell_pos")
                    poly = basis_polys[bi][sp]
                else:
                    return reject(
                        f"breakpoints[{k}] algebraic spec needs either 'poly' or ('basis_index' and 'shell_pos')"
                    )
                bps.append(ExactReal.from_isolated_root(poly, lo, hi))
            else:
                return reject(f"breakpoints[{k}].type must be 'rational' or 'algebraic', got '{btype}'")

        for k in range(K):
            if not bps[k].strictly_less_than(bps[k + 1]):
                return reject(f"breakpoints[{k}] is not strictly less than breakpoints[{k + 1}]")

        # 4. Exact Sturm-sequence proof on every segment [bps[r], bps[r+1]]
        for r in range(K):
            a_pt = bps[r]
            b_pt = bps[r + 1]
            for j, w_poly in enumerate(basis_polys[r]):
                if not poly_nonnegative_on_exact_interval(w_poly, a_pt, b_pt):
                    sh = shells[raw_bases[r][j]]
                    return reject(
                        f"Segment {r}: weight polynomial for shell {list(sh)} (pos {j}) "
                        f"takes negative values on [t_{r}, t_{r+1}]"
                    )

        # 5. Refine endpoints to 10^-14 width to compute exact certified ratio enclosure
        eps = Fraction(1, 10 ** 14)
        bps[0].refine_to_width(eps)
        bps[-1].refine_to_width(eps)
        t_min_lo, t_min_hi = bps[0].lo, bps[0].hi
        t_max_lo, t_max_hi = bps[-1].lo, bps[-1].hi
        ratio_lo = float(t_max_lo / t_min_hi)
        ratio_hi = float(t_max_hi / t_min_lo)
        ratio_mid = 0.5 * (ratio_lo + ratio_hi)

        # 6. Optional claimed_ratio consistency check
        if "claimed_ratio" in data and data["claimed_ratio"] is not None:
            claimed = float(data["claimed_ratio"])
            if not math.isfinite(claimed) or abs(claimed - ratio_mid) > CLAIMED_RATIO_TOL:
                return reject(
                    f"claimed_ratio={claimed} disagrees with certified ratio={ratio_mid:.10f} "
                    f"(tol={CLAIMED_RATIO_TOL})"
                )

        record_cutoff = round(RECORD_RATIO + RECORD_MARGIN, 8)
        beats_record = round(ratio_lo, 8) >= record_cutoff

        return {
            "valid": True,
            "instance": INSTANCE_ID,
            "Q": total_q,
            "num_shells": len(shells),
            "num_segments": K,
            "T_min": round(float(t_min_lo), 10),
            "T_max": round(float(t_max_hi), 10),
            "certified_ratio_lo": round(ratio_lo, 10),
            "certified_ratio_hi": round(ratio_hi, 10),
            "score": round(ratio_lo, 8),
            "record_ratio": RECORD_RATIO,
            "record_cutoff": record_cutoff,
            "beats_record": beats_record,
        }
    except Exception as exc:
        return reject(f"Verification exception: {exc}")


# ---------------------------------------------------------------------------
# Comprehensive deterministic self-test suite
# ---------------------------------------------------------------------------
def run_selftest() -> int:
    passed = 0

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal passed
        if not cond:
            print(f"[FAIL] {name}: {detail}")
            raise AssertionError(f"Self-test failed: {name}: {detail}")
        passed += 1
        print(f"[PASS] {name}")

    # 1. Orbit sizes
    check("orbit (0,0,0) == 1", len(shell_orbit(0, 0, 0)) == 1)
    check("orbit (0,0,1) == 6", len(shell_orbit(0, 0, 1)) == 6)
    check("orbit (1,1,1) == 8", len(shell_orbit(1, 1, 1)) == 8)
    check("orbit (0,1,1) == 12", len(shell_orbit(0, 1, 1)) == 12)
    check("orbit (0,1,2) == 24", len(shell_orbit(0, 1, 2)) == 24)
    check("orbit (1,2,3) == 48", len(shell_orbit(1, 2, 3)) == 48)

    # 2. Universal Z^3 lower bound theorem: P(x) = x^2(x^2-1)(x^2-4)(x^2-9) >= 0 on Z
    #    => E[P(X)] = T(105 T^3 - 210 T^2 + 147 T - 36) >= 0 => T >= T* = 0.697953322019687...
    t_star_poly = [Fraction(-36), Fraction(147), Fraction(-210), Fraction(105)]
    t_star = ExactReal.from_isolated_root(t_star_poly, Fraction(69795, 100000), Fraction(69796, 100000))
    t_star.refine_to_width(Fraction(1, 10 ** 14))
    check(
        "universal T* root precision",
        abs(float(t_star.lo) - 0.6979533220196872) < 1e-12,
        f"got {float(t_star.lo)}",
    )

    # 3. Interior tangent zero p(T) = (T - 1)^2 >= 0 on [0, 2] MUST PASS
    p_tang = [Fraction(1), Fraction(-2), Fraction(1)]
    check(
        "Sturm accepts interior tangent zero (T-1)^2 on [0,2]",
        poly_nonnegative_on_exact_interval(p_tang, ExactReal.from_rational(Fraction(0)), ExactReal.from_rational(Fraction(2))),
    )

    # 4. Tiny negative dip p(T) = (T - 1)^2 - 10^-30 on [0, 2] MUST FAIL
    p_dip = [Fraction(1) - Fraction(1, 10 ** 30), Fraction(-2), Fraction(1)]
    check(
        "Sturm rejects micro negative dip -10^-30 on [0,2]",
        not poly_nonnegative_on_exact_interval(p_dip, ExactReal.from_rational(Fraction(0)), ExactReal.from_rational(Fraction(2))),
    )

    # 5. Spiller & Duenweg (2020) Table 2: 113-speed R=4 model (exact algebraic endpoints!)
    #    Shells: (0,0,0),(0,0,1),(0,1,1),(1,1,1),(0,0,2),(1,1,2),(0,2,2),(0,0,3),(1,1,3),(0,0,4),(3,3,3)
    sd113_shells = [
        [0, 0, 0], [0, 0, 1], [0, 1, 1], [1, 1, 1], [0, 0, 2],
        [1, 1, 2], [0, 2, 2], [0, 0, 3], [1, 1, 3], [0, 0, 4], [3, 3, 3],
    ]
    sd113_sub = {
        "instance": INSTANCE_ID,
        "shells": sd113_shells,
        "bases": [list(range(11))],
        "breakpoints": [
            {"type": "algebraic", "basis_index": 0, "shell_pos": 9, "lo": "69795/100000", "hi": "69796/100000"},
            {"type": "algebraic", "basis_index": 0, "shell_pos": 7, "lo": "94707/100000", "hi": "94708/100000"},
        ],
    }
    v_sd = verify_submission(sd113_sub)
    check(
        "Spiller & Duenweg (2020) Q=113 exact algebraic verification",
        v_sd["valid"] and v_sd["Q"] == 113 and abs(v_sd["certified_ratio_lo"] - 1.35693106) < 1e-6,
        str(v_sd),
    )

    # 6. Spiller & Duenweg Q=113 extended 10^-12 past upper root MUST FAIL
    sd113_over = {
        "instance": INSTANCE_ID,
        "shells": sd113_shells,
        "bases": [list(range(11))],
        "breakpoints": [
            {"type": "rational", "value": "70/100"},
            {"type": "rational", "value": "9470746/10000000"},
        ],
    }
    check("Spiller & Duenweg Q=113 past upper root rejected", not verify_submission(sd113_over)["valid"])

    # 7. Below universal T* MUST FAIL
    sd113_below = {
        "instance": INSTANCE_ID,
        "shells": sd113_shells,
        "bases": [list(range(11))],
        "breakpoints": [
            {"type": "rational", "value": "69795/100000"},
            {"type": "rational", "value": "90/100"},
        ],
    }
    check("Below universal T* rejected", not verify_submission(sd113_below)["valid"])

    # 8. Multi-segment (K=2) exact irrational simplex-pivot handoff MUST PASS!
    #    12-shell R=5 model (Q=121):
    #    Basis b0 (drops [0,3,3]) is valid on [0.72, pivot] where shell [0,0,3] vanishes;
    #    Basis b1 (drops [0,0,3]) takes over at the exact irrational pivot root and holds on [pivot, 1.20].
    r5_shells = [
        [0, 0, 0], [0, 0, 1], [0, 0, 2], [0, 0, 3], [0, 0, 5], [0, 1, 2],
        [0, 2, 2], [0, 3, 3], [1, 1, 1], [1, 1, 3], [2, 2, 2], [5, 5, 5],
    ]
    b0 = [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11]  # drops idx 7 = [0,3,3]; pos 3 is [0,0,3]
    b1 = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11]  # drops idx 3 = [0,0,3]; pos 6 is [0,3,3]
    cols_r5 = [shell_moment_column(*s)[1] for s in r5_shells]
    p_b0 = solve_basis_polynomials([cols_r5[i] for i in b0])
    p_b1 = solve_basis_polynomials([cols_r5[i] for i in b1])
    check("Multi-basis matrices invertible", p_b0 is not None and p_b1 is not None)
    multi_sub = {
        "instance": INSTANCE_ID,
        "shells": r5_shells,
        "bases": [b0, b1],
        "breakpoints": [
            {"type": "rational", "value": "72/100"},
            {"type": "algebraic", "basis_index": 0, "shell_pos": 3, "lo": "96/100", "hi": "97/100"},
            {"type": "rational", "value": "120/100"},
        ],
    }
    v_multi = verify_submission(multi_sub)
    check(
        "2-segment irrational simplex-pivot certificate accepted",
        v_multi["valid"] and v_multi["num_segments"] == 2 and v_multi["Q"] == 121,
        str(v_multi),
    )

    # 9. Adversarial rejections
    # Budget overflow (add (1,2,3) with 48 velocities to Q=113 -> Q=161 > 150)
    sub_over_q = dict(sd113_sub, shells=sd113_shells + [[1, 2, 3]])
    check("Reject Q > 150", not verify_submission(sub_over_q)["valid"])

    # Radius overflow
    sub_over_r = dict(sd113_sub, shells=sd113_shells + [[0, 0, 7]])
    check("Reject R > 6", not verify_submission(sub_over_r)["valid"])

    # Duplicate shell
    sub_dup = dict(sd113_sub, shells=sd113_shells + [[0, 0, 0]])
    check("Reject duplicate shell", not verify_submission(sub_dup)["valid"])

    # Unsorted shell coordinates
    sub_unsorted = dict(sd113_sub, shells=[[1, 0, 0]] + sd113_shells[1:])
    check("Reject non-canonical shell [1,0,0]", not verify_submission(sub_unsorted)["valid"])

    # Wrong instance ID
    sub_inst = dict(sd113_sub, instance="WRONG-ID")
    check("Reject wrong instance ID", not verify_submission(sub_inst)["valid"])

    # Non-increasing breakpoints
    sub_bp_order = dict(
        sd113_sub,
        breakpoints=[
            {"type": "rational", "value": "85/100"},
            {"type": "rational", "value": "80/100"},
        ],
    )
    check("Reject decreasing breakpoints", not verify_submission(sub_bp_order)["valid"])

    # Equal breakpoints
    sub_bp_eq = dict(
        sd113_sub,
        breakpoints=[
            {"type": "rational", "value": "80/100"},
            {"type": "rational", "value": "80/100"},
        ],
    )
    check("Reject equal breakpoints", not verify_submission(sub_bp_eq)["valid"])

    # Invalid float breakpoint (must be exact string/int)
    sub_float = dict(
        sd113_sub,
        breakpoints=[
            {"type": "rational", "value": 0.75},
            {"type": "rational", "value": "85/100"},
        ],
    )
    check("Reject float breakpoint", not verify_submission(sub_float)["valid"])

    # Singular 11x11 basis (every 11-shell subset of R <= 3 is rank <= 10!)
    sing_shells = [
        [0, 0, 0], [0, 0, 1], [0, 1, 1], [1, 1, 1], [0, 0, 2],
        [0, 1, 2], [0, 2, 2], [1, 1, 2], [1, 2, 2], [2, 2, 2], [0, 0, 3],
    ]
    sub_sing = {
        "instance": INSTANCE_ID,
        "shells": sing_shells,
        "bases": [list(range(11))],
        "breakpoints": [{"type": "rational", "value": "70/100"}, {"type": "rational", "value": "80/100"}],
    }
    v_sing = verify_submission(sub_sing)
    check("Reject singular 11x11 basis (R<=3)", not v_sing["valid"] and "singular" in v_sing["error"], str(v_sing))

    # Wrong basis length
    sub_badlen = dict(sd113_sub, bases=[list(range(10))])
    check("Reject basis length != 11", not verify_submission(sub_badlen)["valid"])

    # Bad claimed_ratio
    sub_claim = dict(sd113_sub, claimed_ratio=2.5)
    check("Reject mismatched claimed_ratio", not verify_submission(sub_claim)["valid"])

    # Algebraic bracket with 0 roots
    sub_bad_alg = dict(
        sd113_sub,
        breakpoints=[
            {"type": "algebraic", "basis_index": 0, "shell_pos": 9, "lo": "75/100", "hi": "76/100"},
            {"type": "rational", "value": "90/100"},
        ],
    )
    check("Reject algebraic bracket with 0 roots", not verify_submission(sub_bad_alg)["valid"])

    print(f"\nALL {passed} SELF-TESTS PASSED.")
    return 0


def main() -> int:
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        return run_selftest()
    if len(sys.argv) != 2:
        print("Usage: python check.py <submission.json> | --selftest", file=sys.stderr)
        return 2
    path = Path(sys.argv[1])
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        verdict = {"valid": False, "instance": INSTANCE_ID, "error": f"Failed to read JSON: {exc}"}
        print(json.dumps(verdict))
        return 1
    verdict = verify_submission(data)
    print(json.dumps(verdict))
    return 0 if verdict.get("valid") else 1


if __name__ == "__main__":
    sys.exit(main())
