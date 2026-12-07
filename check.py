#!/usr/bin/env python3
"""
Exact rational + Sturm-sequence verifier for OpenRSI Physics Commons problem:
  LBM-D3-M9-R6-Q150
  Maximum continuous thermal stability ratio T_max / T_min of a compact
  O_h-symmetric 3D on-lattice 9th-order Gauss-Hermite velocity set (R <= 6, Q <= 150).

Zero floating-point arithmetic is used anywhere in verification or scoring:
  - Optimization domain: all non-empty budget-admissible O_h shell subsets in [-6, 6]^3
    with Q(S) = sum |O_h(s)| <= 150 (18,103,066,527 non-empty subsets).
  - Rank-appropriate certificates: on each segment [t_r, t_{r+1}], a basis B_r of
    m_r linearly independent shell columns (1 <= m_r <= 11; necessarily 5 <= m_r <= 11
    for any non-degenerate interval) is solved exactly over Q[T] via Gauss-Jordan
    elimination, checking exact consistency of all 11 moment equations M_{B_r} w(T) = mu(T).
  - Exact Sturm non-negativity: interior sign-changing roots of each degree-<=4 weight
    polynomial w_j(T) on (t_r, t_{r+1}) are counted via the isolating intervals of t_r
    and t_{r+1}, so ONLY roots equal to the actual segment endpoints t_r or t_{r+1} are
    excluded (never Galois conjugates of t_r or t_{r+1}).
  - Exact rational ratio bounds, strictly outward-rounded 10-decimal display bounds,
    and exact 8-decimal floor scoring score_units = floor(10^8 * (t_K / t_0)) with
    exact algebraic tie resolution at 10^-8 boundaries and tie-inclusive cutoff
    score_units >= RECORD_CUTOFF_UNITS.

Usage:
  python check.py submission.json
  python check.py --selftest
"""

from __future__ import annotations

import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Pinned problem & certificate format constants
# ---------------------------------------------------------------------------
INSTANCE_ID = "LBM-D3-M9-R6-Q150"
MAX_RADIUS = 6
MAX_Q = 150
QUADRATURE_DEGREE = 9

# Certificate format limits (implementation caps, not proved universal bounds)
MAX_SEGMENTS = 64
MAX_RATIONAL_DIGITS = 80

# Exact rational tolerance for optional claimed_ratio consistency check
CLAIMED_RATIO_TOL = Fraction(1, 10 ** 6)

# Exact 8-decimal floor scoring & record cutoff (in integer units of 10^-8)
SCORE_DECIMALS = 8
DISPLAY_DECIMALS = 10
SCORE_SCALE = 10 ** SCORE_DECIMALS
RECORD_SCORE_UNITS = 349565007  # exact floor(10^8 * rho) of record_submission.json (3.49565007788...)
RECORD_MARGIN_UNITS = 10000     # exact 10^-4 improvement margin
RECORD_CUTOFF_UNITS = RECORD_SCORE_UNITS + RECORD_MARGIN_UNITS  # 349575007 -> "3.49575007"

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
# Exact rational decimal formatting (strictly outward floor / ceil, zero float)
# ---------------------------------------------------------------------------
def fraction_floor_units(f: Fraction, decimals: int) -> int:
    """Exact integer floor(f * 10**decimals)."""
    scale = 10 ** decimals
    return (f.numerator * scale) // f.denominator


def fraction_ceil_units(f: Fraction, decimals: int) -> int:
    """Exact integer ceil(f * 10**decimals)."""
    scale = 10 ** decimals
    return -((-f.numerator * scale) // f.denominator)


def format_units(units: int, decimals: int) -> str:
    """Format an exact integer multiple of 10**(-decimals) as a fixed-width decimal string."""
    sign = "-" if units < 0 else ""
    u = abs(units)
    scale = 10 ** decimals
    return f"{sign}{u // scale}.{u % scale:0{decimals}d}"


def format_fraction_exact(f: Fraction) -> str:
    return f"{f.numerator}/{f.denominator}"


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
    point where a(T) != 0, and a(T) >= 0 on [alpha, beta] iff a(T) > 0 at one
    non-root interior test point and h has no roots in the open interval (alpha, beta).
    """
    a = poly_trim(a)
    if not a:
        return 0, []
    lead_sign = 1 if a[-1] > 0 else -1
    f = poly_monic(a)
    h: Poly = [Fraction(1)]
    while poly_deg(f) > 0:
        sf = poly_squarefree_part(f)
        f_next, rem = poly_divmod(f, sf)
        assert not rem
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
    Exact number of real roots of square-free p_sf in (lo, hi],
    assuming p_sf(lo) != 0 and p_sf(hi) != 0 (so (lo, hi) == (lo, hi] == [lo, hi]).
    """
    if lo >= hi or poly_deg(p_sf) <= 0:
        return 0
    assert poly_eval(p_sf, lo) != 0 and poly_eval(p_sf, hi) != 0
    chain = sturm_chain(p_sf)
    return sturm_variations(chain, lo) - sturm_variations(chain, hi)


def count_real_roots_open_rational(p_sf: Poly, a: Fraction, b: Fraction) -> int:
    """Exact number of real roots of square-free p_sf in the open rational interval (a, b)."""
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

    def clone(self) -> "ExactReal":
        return ExactReal(list(self.poly), self.lo, self.hi, self.is_rational)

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
        vlo = poly_eval(sf, lo)
        vhi = poly_eval(sf, hi)
        if vlo == 0 or vhi == 0:
            raise ValueError(
                "Algebraic defining polynomial vanishes at bracket endpoint; "
                "use rational breakpoint or tighten bracket"
            )
        n_roots = count_real_roots_open_closed(sf, lo, hi)
        if n_roots != 1:
            raise ValueError(f"Algebraic bracket ({lo}, {hi}) must isolate exactly 1 real root, found {n_roots}")
        if (vlo > 0 and vhi > 0) or (vlo < 0 and vhi < 0):
            raise ValueError("Square-free defining polynomial must change sign across bracket")
        return cls(sf, lo, hi, is_rational=False)

    def scale_positive(self, c: Fraction) -> "ExactReal":
        """Exact representation of c * self for rational c > 0."""
        if c <= 0:
            raise ValueError("Scale factor must be strictly positive")
        if self.is_rational:
            return ExactReal.from_rational(c * self.lo)
        # If self is the unique root of P(x) = sum p_i x^i in (lo, hi),
        # then y = c * self is the unique root of Q(y) = sum (p_i / c^i) y^i in (c*lo, c*hi).
        inv_c = Fraction(1, 1) / c
        pow_inv = Fraction(1, 1)
        q_poly: Poly = []
        for coeff in self.poly:
            q_poly.append(coeff * pow_inv)
            pow_inv *= inv_c
        return ExactReal(q_poly, c * self.lo, c * self.hi, is_rational=False)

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
        # g divides self.poly, so g(lo) != 0 and g(hi) != 0
        return count_real_roots_open_closed(g, self.lo, self.hi) == 1

    def compare_to(self, other: "ExactReal") -> int:
        """Exact trichotomy: returns -1 if self < other, 0 if self == other, +1 if self > other."""
        a = self.clone()
        b = other.clone()
        if a.is_rational and b.is_rational:
            if a.lo < b.lo:
                return -1
            return 1 if a.lo > b.lo else 0
        if a.hi < b.lo:
            return -1
        if b.hi < a.lo:
            return 1

        g = poly_gcd(a.poly, b.poly)
        if poly_deg(g) > 0:
            while True:
                if a.is_rational and b.is_rational:
                    if a.lo < b.lo:
                        return -1
                    return 1 if a.lo > b.lo else 0
                if a.hi < b.lo:
                    return -1
                if b.hi < a.lo:
                    return 1
                ov_lo = max(a.lo, b.lo)
                ov_hi = min(a.hi, b.hi)
                if ov_lo == ov_hi:
                    if poly_eval(g, ov_lo) == 0:
                        # Unique root of a.poly in [a.lo, a.hi] and of b.poly in [b.lo, b.hi]
                        return 0
                else:
                    if poly_eval(g, ov_lo) != 0 and poly_eval(g, ov_hi) != 0:
                        if count_real_roots_open_closed(g, ov_lo, ov_hi) == 1:
                            # Both a and b isolate at most 1 root of g; overlap has 1 -> identical root
                            return 0
                a.refine_once()
                b.refine_once()

        # Coprime defining polynomials -> strictly distinct roots; refine until brackets separate
        while True:
            if a.hi < b.lo:
                return -1
            if b.hi < a.lo:
                return 1
            a.refine_once()
            b.refine_once()

    def strictly_less_than(self, other: "ExactReal") -> bool:
        return self.compare_to(other) < 0


def poly_nonnegative_on_exact_interval(p: Poly, alpha_in: ExactReal, beta_in: ExactReal) -> bool:
    """
    Mathematically EXACT decision procedure: returns True iff p(T) >= 0
    for EVERY real number T in the closed interval [alpha, beta] (assuming alpha < beta).

    Counts interior sign-changing roots of p in (alpha, beta) directly via the isolating
    intervals of alpha and beta, so ONLY roots equal to the actual segment endpoints
    alpha or beta are excluded—never Galois conjugates of alpha or beta.
    """
    p = poly_trim(p)
    if not p:
        return True
    lead_sign, h = poly_odd_multiplicity_part(p)
    if poly_deg(h) == 0:
        return lead_sign > 0

    alpha = alpha_in.clone()
    beta = beta_in.clone()

    # 1. Strictly separate the isolating brackets so alpha.hi < beta.lo.
    while not (alpha.hi < beta.lo):
        alpha.refine_once()
        beta.refine_once()

    # 2. Isolate alpha against h:
    #    - if h(alpha) == 0, refine until h has exactly 1 root in [alpha.lo, alpha.hi] (namely alpha);
    #    - if h(alpha) != 0, refine until h has 0 roots in [alpha.lo, alpha.hi].
    #    In every case (rational or irrational), h has ZERO roots in (alpha, alpha.hi].
    if not alpha.is_rational:
        target_a = 1 if alpha.is_zero_of(h) else 0
        while not alpha.is_rational:
            if poly_eval(h, alpha.lo) != 0 and poly_eval(h, alpha.hi) != 0:
                if count_real_roots_open_closed(h, alpha.lo, alpha.hi) == target_a:
                    break
            alpha.refine_once()

    # 3. Symmetrically isolate beta against h so h has ZERO roots in [beta.lo, beta).
    if not beta.is_rational:
        target_b = 1 if beta.is_zero_of(h) else 0
        while not beta.is_rational:
            if poly_eval(h, beta.lo) != 0 and poly_eval(h, beta.hi) != 0:
                if count_real_roots_open_closed(h, beta.lo, beta.hi) == target_b:
                    break
            beta.refine_once()

    assert alpha.hi < beta.lo

    # 4. Since (alpha, beta) = (alpha, alpha.hi] U (alpha.hi, beta.lo) U [beta.lo, beta)
    #    and h has 0 roots in (alpha, alpha.hi] and 0 roots in [beta.lo, beta),
    #    the interior sign-changing roots of p in (alpha, beta) are precisely the roots
    #    of square-free h in the open rational interval (alpha.hi, beta.lo).
    roots_inside = count_real_roots_open_rational(h, alpha.hi, beta.lo)
    if roots_inside > 0:
        return False

    # 5. With zero sign-changing roots in (alpha, beta), p has constant sign on (alpha, beta)
    #    outside at most deg(p) isolated even-multiplicity zeros. Evaluate at deg(p)+1 points.
    a_r, b_r = alpha.hi, beta.lo
    d = poly_deg(p)
    for k in range(1, d + 2):
        m = a_r + (b_r - a_r) * Fraction(k, d + 3)
        val = poly_eval(p, m)
        if val != 0:
            return val > 0
    raise RuntimeError("Nonzero polynomial vanished at deg(p)+1 distinct interior points")


def exact_ratio_floor_units(t_min: ExactReal, t_max: ExactReal, decimals: int = SCORE_DECIMALS) -> int:
    """
    Compute the EXACT integer floor(10**decimals * (t_max / t_min)) with zero approximation
    and exact algebraic tie resolution when t_max / t_min lies on a 10**(-decimals) grid point.
    """
    a = t_min.clone()
    b = t_max.clone()
    scale = 10 ** decimals
    while True:
        r_lo = b.lo / a.hi
        r_hi = b.hi / a.lo
        u_lo = (r_lo.numerator * scale) // r_lo.denominator
        u_hi = (r_hi.numerator * scale) // r_hi.denominator
        if u_lo == u_hi:
            return u_lo
        if u_hi - u_lo == 1:
            # Unique grid boundary inside [r_lo, r_hi] is c = u_hi / scale.
            # Decide t_max >= c * t_min exactly!
            c = Fraction(u_hi, scale)
            cmp = b.compare_to(a.scale_positive(c))
            return u_hi if cmp >= 0 else u_lo
        a.refine_once()
        b.refine_once()


# ---------------------------------------------------------------------------
# Exact rational linear system solver: M_B * W(T) = mu(T) (rank-appropriate)
# ---------------------------------------------------------------------------
def solve_basis_polynomials(basis_cols: List[List[int]]) -> Tuple[Optional[List[Poly]], Optional[str]]:
    """
    Given m integer columns of length N_EQ = 11 (1 <= m <= 11), solves the exact
    11 x m system M_B * W(T) = mu(T) over Q[T] via Gauss-Jordan elimination over Fraction,
    where C_rhs[i, d] is the exact coefficient of T^d in moment i (d = 0..4).

    Returns (polys, None) iff:
      1. M_B has full column rank m (all m columns are linearly independent), AND
      2. All 11 - m consistency rows vanish identically in Q[T] (so M_B * w(T) = mu(T)
         holds for every real T in R).
    Otherwise returns (None, reason).
    """
    m = len(basis_cols)
    n = N_EQ
    if not (1 <= m <= n):
        return None, f"basis size must be between 1 and {n}, got {m}"
    if any(len(col) != n for col in basis_cols):
        return None, f"every basis column must have length {n}"

    # Augmented matrix: n rows x (m + 5) cols
    aug: List[List[Fraction]] = []
    rhs_orig: List[List[Fraction]] = []
    for i in range(n):
        row = [Fraction(basis_cols[j][i]) for j in range(m)]
        rhs_row = [Fraction(0)] * 5
        _, _, _, coeff, deg_t = MOMENTS[i]
        rhs_row[deg_t] = Fraction(coeff)
        rhs_orig.append(list(rhs_row))
        aug.append(row + rhs_row)

    # Exact Gauss-Jordan elimination over first m columns
    for col in range(m):
        pivot = None
        for r in range(col, n):
            if aug[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return None, f"moment matrix is rank-deficient (rank < {m}, singular basis)"
        if pivot != col:
            aug[col], aug[pivot] = aug[pivot], aug[col]
        pv = aug[col][col]
        row_c = aug[col]
        for j in range(col, m + 5):
            row_c[j] /= pv
        for r in range(n):
            if r == col:
                continue
            factor = aug[r][col]
            if factor != 0:
                row_r = aug[r]
                for j in range(col, m + 5):
                    row_r[j] -= factor * row_c[j]

    # Verify all remaining n - m consistency equations vanish identically in Q[T]
    for r in range(m, n):
        if any(aug[r][m + d] != 0 for d in range(5)):
            return None, (
                f"basis of size {m} does not span the 11-moment Gaussian curve mu(T) "
                f"identically over Q[T] (inconsistent moment equations)"
            )

    polys = [poly_trim(aug[j][m : m + 5]) for j in range(m)]

    # Direct exact residual check across all 11 rows and all 5 degrees T^0..T^4
    for i in range(n):
        for d in range(5):
            lhs = Fraction(0)
            for j in range(m):
                if d < len(polys[j]):
                    lhs += Fraction(basis_cols[j][i]) * polys[j][d]
            if lhs != rhs_orig[i][d]:
                return None, "internal residual mismatch"

    return polys, None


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


def parse_claimed_ratio_exact(val: Any) -> Fraction:
    """Parse optional claimed_ratio to an exact Fraction without binary-float rounding error."""
    if isinstance(val, bool):
        raise ValueError("claimed_ratio: boolean not allowed")
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, str):
        return parse_exact_fraction(val, "claimed_ratio")
    if isinstance(val, float):
        s = repr(val)
        if s in ("nan", "inf", "-inf"):
            raise ValueError("claimed_ratio must be finite")
        return Fraction(s)
    raise ValueError("claimed_ratio must be a finite number or exact decimal/fraction string")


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

        # 1. Validate shells (any non-empty budget-admissible O_h subset with Q(S) <= MAX_Q)
        raw_shells = data.get("shells")
        if not isinstance(raw_shells, list) or len(raw_shells) < 1:
            return reject("'shells' must be a non-empty list of canonical O_h shells")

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

        # 2. Validate rank-appropriate segment bases (1 <= m_r <= 11 full-column-rank)
        raw_bases = data.get("bases")
        if not isinstance(raw_bases, list) or not (1 <= len(raw_bases) <= MAX_SEGMENTS):
            return reject(f"'bases' must contain between 1 and {MAX_SEGMENTS} basis lists (certificate format cap)")

        K = len(raw_bases)
        basis_polys: List[List[Poly]] = []
        basis_ranks: List[int] = []
        for r, b in enumerate(raw_bases):
            if (
                not isinstance(b, list)
                or not (1 <= len(b) <= N_EQ)
                or not all(isinstance(i, int) and not isinstance(i, bool) for i in b)
            ):
                return reject(f"bases[{r}] must be a list of 1..{N_EQ} distinct integer shell indices")
            if len(set(b)) != len(b):
                return reject(f"bases[{r}] contains duplicate indices")
            if any(i < 0 or i >= len(shells) for i in b):
                return reject(f"bases[{r}] contains out-of-range shell index")
            polys, err = solve_basis_polynomials([shell_cols[i] for i in b])
            if polys is None:
                return reject(f"bases[{r}] invalid: {err}")
            basis_polys.append(polys)
            basis_ranks.append(len(b))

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
                        or not (0 <= sp < len(basis_polys[bi]))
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

        # 4. Exact isolating-interval Sturm-sequence proof on every segment [bps[r], bps[r+1]]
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

        # 5. Refine endpoints to <= 10^-14 width; preserve exact rational bounds & outward decimal enclosure
        eps = Fraction(1, 10 ** 14)
        bps[0].refine_to_width(eps)
        bps[-1].refine_to_width(eps)
        t_min_lo, t_min_hi = bps[0].lo, bps[0].hi
        t_max_lo, t_max_hi = bps[-1].lo, bps[-1].hi

        ratio_lo_exact = t_max_lo / t_min_hi
        ratio_hi_exact = t_max_hi / t_min_lo

        # 6. Optional claimed_ratio consistency check (exact rational comparison)
        if "claimed_ratio" in data and data["claimed_ratio"] is not None:
            claimed = parse_claimed_ratio_exact(data["claimed_ratio"])
            if claimed < ratio_lo_exact - CLAIMED_RATIO_TOL or claimed > ratio_hi_exact + CLAIMED_RATIO_TOL:
                lo_s = format_units(fraction_floor_units(ratio_lo_exact, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
                hi_s = format_units(fraction_ceil_units(ratio_hi_exact, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
                return reject(
                    f"claimed_ratio={data['claimed_ratio']} disagrees with certified enclosure "
                    f"[{lo_s}, {hi_s}] (tol=1e-6)"
                )

        # 7. Exact 8-decimal floor score with exact algebraic tie resolution
        score_units = exact_ratio_floor_units(bps[0], bps[-1], SCORE_DECIMALS)
        beats_record = score_units >= RECORD_CUTOFF_UNITS

        # Outward-rounded 10-decimal display bounds (guaranteed floor <= exact <= ceil)
        t_min_lo_str = format_units(fraction_floor_units(t_min_lo, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
        t_min_hi_str = format_units(fraction_ceil_units(t_min_hi, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
        t_max_lo_str = format_units(fraction_floor_units(t_max_lo, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
        t_max_hi_str = format_units(fraction_ceil_units(t_max_hi, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
        ratio_lo_str = format_units(fraction_floor_units(ratio_lo_exact, DISPLAY_DECIMALS), DISPLAY_DECIMALS)
        ratio_hi_str = format_units(fraction_ceil_units(ratio_hi_exact, DISPLAY_DECIMALS), DISPLAY_DECIMALS)

        return {
            "valid": True,
            "instance": INSTANCE_ID,
            "Q": total_q,
            "num_shells": len(shells),
            "num_segments": K,
            "basis_ranks": basis_ranks,
            "T_min_lo": t_min_lo_str,
            "T_min_hi": t_min_hi_str,
            "T_max_lo": t_max_lo_str,
            "T_max_hi": t_max_hi_str,
            "certified_ratio_lo_exact": format_fraction_exact(ratio_lo_exact),
            "certified_ratio_hi_exact": format_fraction_exact(ratio_hi_exact),
            "certified_ratio_lo": ratio_lo_str,
            "certified_ratio_hi": ratio_hi_str,
            "score": format_units(score_units, SCORE_DECIMALS),
            "score_units": score_units,
            "score_rule": "exact_floor_8dp_tie_at_cutoff_accepted",
            "record_score": format_units(RECORD_SCORE_UNITS, SCORE_DECIMALS),
            "record_cutoff": format_units(RECORD_CUTOFF_UNITS, SCORE_DECIMALS),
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
        "universal T* root exact enclosure",
        Fraction(697953322019, 10 ** 12) < t_star.lo < t_star.hi < Fraction(697953322020, 10 ** 12),
        f"got [{t_star.lo}, {t_star.hi}]",
    )

    # 3. Interior tangent zero p(T) = (T - 1)^2 >= 0 on [0, 2] MUST PASS
    p_tang = [Fraction(1), Fraction(-2), Fraction(1)]
    check(
        "Sturm accepts interior tangent zero (T-1)^2 on [0,2]",
        poly_nonnegative_on_exact_interval(
            p_tang, ExactReal.from_rational(Fraction(0)), ExactReal.from_rational(Fraction(2))
        ),
    )

    # 4. Tiny negative dip p(T) = (T - 1)^2 - 10^-30 on [0, 2] MUST FAIL
    p_dip = [Fraction(1) - Fraction(1, 10 ** 30), Fraction(-2), Fraction(1)]
    check(
        "Sturm rejects micro negative dip -10^-30 on [0,2]",
        not poly_nonnegative_on_exact_interval(
            p_dip, ExactReal.from_rational(Fraction(0)), ExactReal.from_rational(Fraction(2))
        ),
    )

    # 5. Irreducible Galois-conjugate root tests on p(T) = -(T^2 - 4T + 2)
    #    Roots are r1 = 2 - sqrt(2) ~= 0.585786 and r2 = 2 + sqrt(2) ~= 3.414214.
    #    p(T) > 0 on (r1, r2), p(T) < 0 on (-inf, r1) U (r2, +inf).
    p_conj = [Fraction(-2), Fraction(4), Fraction(-1)]
    r1_conj = ExactReal.from_isolated_root(p_conj, Fraction(1, 2), Fraction(7, 10))
    r2_conj = ExactReal.from_isolated_root(p_conj, Fraction(33, 10), Fraction(35, 10))
    check(
        "Conjugate-root endpoints [2-sqrt(2), 2+sqrt(2)] accepted",
        poly_nonnegative_on_exact_interval(p_conj, r1_conj, r2_conj),
    )
    check(
        "Conjugate-root interior crossing [2-sqrt(2), 4] REJECTED",
        not poly_nonnegative_on_exact_interval(p_conj, r1_conj, ExactReal.from_rational(Fraction(4))),
    )
    check(
        "Conjugate-root interior crossing [1/2, 2+sqrt(2)] REJECTED",
        not poly_nonnegative_on_exact_interval(p_conj, ExactReal.from_rational(Fraction(1, 2)), r2_conj),
    )

    # 6. Regression test: 145-velocity conjugate-root exploit certificate MUST BE REJECTED
    #    Shell [0,1,1] (basis pos 2) has two conjugate roots r1 ~= 0.772368 and r2 ~= 0.855790,
    #    positive on (r1, r2) and strictly negative past r2 (w(0.94) ~= -5.78e-3 < 0) and below r1
    #    (w(0.765) < 0), while all other 10 basis weights stay positive. Naive gcd(h, endpoint.poly)
    #    division falsely accepted this 145-velocity certificate!
    exploit_145_shells = [
        [0, 0, 0], [0, 0, 1], [0, 0, 2], [0, 0, 3], [0, 0, 4],
        [0, 1, 1], [0, 1, 2], [0, 2, 2], [1, 1, 1], [1, 1, 2],
        [1, 1, 3], [2, 2, 2], [3, 3, 3],
    ]
    exploit_145_basis = [6, 1, 5, 8, 2, 9, 7, 3, 10, 4, 12]
    check(
        "145-velocity regression set has exact Q == 145",
        sum(shell_moment_column(*s)[0] for s in exploit_145_shells) == 145,
    )
    exploit_145_fwd = {
        "instance": INSTANCE_ID,
        "shells": exploit_145_shells,
        "bases": [exploit_145_basis],
        "breakpoints": [
            {"type": "algebraic", "basis_index": 0, "shell_pos": 2, "lo": "75/100", "hi": "80/100"},
            {"type": "rational", "value": "94/100"},
        ],
    }
    v_exp_fwd = verify_submission(exploit_145_fwd)
    check(
        "Reject 145-velocity conjugate-root exploit (lower algebraic endpoint, w(0.94) < 0)",
        not v_exp_fwd["valid"] and "[0, 1, 1]" in v_exp_fwd["error"],
        str(v_exp_fwd),
    )
    exploit_145_bwd = {
        "instance": INSTANCE_ID,
        "shells": exploit_145_shells,
        "bases": [exploit_145_basis],
        "breakpoints": [
            {"type": "rational", "value": "765/1000"},
            {"type": "algebraic", "basis_index": 0, "shell_pos": 2, "lo": "85/100", "hi": "90/100"},
        ],
    }
    v_exp_bwd = verify_submission(exploit_145_bwd)
    check(
        "Reject 145-velocity conjugate-root exploit (upper algebraic endpoint, w(0.765) < 0)",
        not v_exp_bwd["valid"] and "[0, 1, 1]" in v_exp_bwd["error"],
        str(v_exp_bwd),
    )

    # 7. Exact rational bounds, outward rounding & 8-decimal floor tie-handling tests
    #    (a) Exact irrational ratio tie: sqrt(2) to 2*sqrt(2) has exact ratio 2.00000000
    sqrt2 = ExactReal.from_isolated_root([Fraction(-2), Fraction(0), Fraction(1)], Fraction(14, 10), Fraction(15, 10))
    two_sqrt2 = sqrt2.scale_positive(Fraction(2))
    check(
        "Exact irrational ratio tie 2*sqrt(2)/sqrt(2) == 2.00000000",
        exact_ratio_floor_units(sqrt2, two_sqrt2, 8) == 200000000,
    )
    #    (b) Exact rational boundary tie vs 10^-20 below boundary
    r_one = ExactReal.from_rational(Fraction(1))
    r_exact_cut = ExactReal.from_rational(Fraction(RECORD_CUTOFF_UNITS, SCORE_SCALE))
    r_just_below = ExactReal.from_rational(Fraction(RECORD_CUTOFF_UNITS, SCORE_SCALE) - Fraction(1, 10 ** 20))
    check(
        "Exact 8dp floor at cutoff boundary == RECORD_CUTOFF_UNITS (tie accepted)",
        exact_ratio_floor_units(r_one, r_exact_cut, 8) == RECORD_CUTOFF_UNITS,
    )
    check(
        "Exact 8dp floor 10^-20 below cutoff == RECORD_CUTOFF_UNITS - 1 (rejected)",
        exact_ratio_floor_units(r_one, r_just_below, 8) == RECORD_CUTOFF_UNITS - 1,
    )
    #    (c) Outward rounding invariant on non-terminating rational 4/3
    four_thirds = Fraction(4, 3)
    fl_10 = Fraction(format_units(fraction_floor_units(four_thirds, 10), 10))
    ce_10 = Fraction(format_units(fraction_ceil_units(four_thirds, 10), 10))
    check(
        "Outward 10dp rounding invariant floor(4/3) < 4/3 < ceil(4/3)",
        fl_10 == Fraction("1.3333333333") and ce_10 == Fraction("1.3333333334") and fl_10 < four_thirds < ce_10,
    )

    # 8. Rank-appropriate linear solver unit tests (rank 5 exact vs rank 4 inconsistent)
    e_cols = [[0] * N_EQ for _ in range(5)]
    for i, (_, _, _, coeff, deg_t) in enumerate(MOMENTS):
        e_cols[deg_t][i] = coeff
    p_rank5, err5 = solve_basis_polynomials(e_cols)
    check(
        "Rank-5 full-column-rank moment basis solves identically to [1, T, T^2, T^3, T^4]",
        p_rank5 is not None
        and err5 is None
        and p_rank5 == [
            [Fraction(1)],
            [Fraction(0), Fraction(1)],
            [Fraction(0), Fraction(0), Fraction(1)],
            [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
            [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        ],
        str((p_rank5, err5)),
    )
    p_rank4, err4 = solve_basis_polynomials(e_cols[:4])
    check("Rank-4 under-spanning basis rejected as inconsistent", p_rank4 is None and "inconsistent" in (err4 or ""))

    # 9. Spiller & Duenweg (2020) Table 2: 113-speed R=4 model (exact algebraic endpoints!)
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
        "Spiller & Duenweg (2020) Q=113 exact algebraic verification + outward bounds",
        v_sd["valid"]
        and v_sd["Q"] == 113
        and v_sd["score"] == "1.35693101"
        and v_sd["certified_ratio_lo"] == "1.3569310188"
        and v_sd["certified_ratio_hi"] == "1.3569310189"
        and Fraction(v_sd["certified_ratio_lo"]) <= Fraction(v_sd["certified_ratio_lo_exact"])
        and Fraction(v_sd["certified_ratio_hi_exact"]) <= Fraction(v_sd["certified_ratio_hi"]),
        str(v_sd),
    )

    # 10. Spiller & Duenweg Q=113 extended past upper root MUST FAIL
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

    # 11. Below universal T* MUST FAIL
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

    # 12. Multi-segment (K=2) exact irrational simplex-pivot handoff MUST PASS
    r5_shells = [
        [0, 0, 0], [0, 0, 1], [0, 0, 2], [0, 0, 3], [0, 0, 5], [0, 1, 2],
        [0, 2, 2], [0, 3, 3], [1, 1, 1], [1, 1, 3], [2, 2, 2], [5, 5, 5],
    ]
    b0 = [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11]
    b1 = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11]
    cols_r5 = [shell_moment_column(*s)[1] for s in r5_shells]
    p_b0, _ = solve_basis_polynomials([cols_r5[i] for i in b0])
    p_b1, _ = solve_basis_polynomials([cols_r5[i] for i in b1])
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

    # 13. Adversarial rejections
    sub_over_q = dict(sd113_sub, shells=sd113_shells + [[1, 2, 3]])
    check("Reject Q > 150", not verify_submission(sub_over_q)["valid"])

    sub_over_r = dict(sd113_sub, shells=sd113_shells + [[0, 0, 7]])
    check("Reject R > 6", not verify_submission(sub_over_r)["valid"])

    sub_dup = dict(sd113_sub, shells=sd113_shells + [[0, 0, 0]])
    check("Reject duplicate shell", not verify_submission(sub_dup)["valid"])

    sub_unsorted = dict(sd113_sub, shells=[[1, 0, 0]] + sd113_shells[1:])
    check("Reject non-canonical shell [1,0,0]", not verify_submission(sub_unsorted)["valid"])

    sub_inst = dict(sd113_sub, instance="WRONG-ID")
    check("Reject wrong instance ID", not verify_submission(sub_inst)["valid"])

    sub_bp_order = dict(
        sd113_sub,
        breakpoints=[
            {"type": "rational", "value": "85/100"},
            {"type": "rational", "value": "80/100"},
        ],
    )
    check("Reject decreasing breakpoints", not verify_submission(sub_bp_order)["valid"])

    sub_bp_eq = dict(
        sd113_sub,
        breakpoints=[
            {"type": "rational", "value": "80/100"},
            {"type": "rational", "value": "80/100"},
        ],
    )
    check("Reject equal breakpoints", not verify_submission(sub_bp_eq)["valid"])

    sub_float = dict(
        sd113_sub,
        breakpoints=[
            {"type": "rational", "value": 0.75},
            {"type": "rational", "value": "85/100"},
        ],
    )
    check("Reject float breakpoint", not verify_submission(sub_float)["valid"])

    # Singular 11x11 basis (every 11-shell subset of R <= 3 has rank <= 10)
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

    # Inconsistent 10-shell basis (rank 10, fails to span Gaussian moment curve mu(T) identically)
    sub_incons10 = dict(sd113_sub, shells=sd113_shells[:10], bases=[list(range(10))], breakpoints=[
        {"type": "rational", "value": "70/100"},
        {"type": "rational", "value": "90/100"},
    ])
    v_inc10 = verify_submission(sub_incons10)
    check(
        "Reject inconsistent 10-shell basis (rank 10 not spanning mu(T))",
        not v_inc10["valid"] and "inconsistent" in v_inc10["error"],
        str(v_inc10),
    )

    # Basis length > 11 rejected
    sub_overlen = dict(sd113_sub, shells=sd113_shells + [[0, 0, 5]], bases=[list(range(12))])
    check("Reject basis length > 11", not verify_submission(sub_overlen)["valid"])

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
