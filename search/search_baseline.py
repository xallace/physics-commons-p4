#!/usr/bin/env python3
"""
Multi-stage baseline search + exact Sturm-certificate extractor for LBM-D3-M9-R6-Q150.

Uses:
  1. Fast parametric simplex walk (basis-to-basis continuation across T) to evaluate
     the exact continuous connected interval [T_min, T_max] of any shell subset S
     in sub-millisecond time.
  2. Multi-temperature LP seeding + multi-restart Simulated Annealing + steepest-ascent
     1-swap / 2-for-1 / 1-for-2 polishing within Q <= 150.
  3. Exact rational/algebraic certificate generation verified directly by check.py.
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import check as chk  # noqa: E402

# ---------------------------------------------------------------------------
# Precompute all 84 O_h shells in [-6, 6]^3
# ---------------------------------------------------------------------------
ALL_SHELLS: List[Tuple[int, int, int]] = []
ALL_SIZES: List[int] = []
ALL_COLS: List[List[int]] = []

for _a in range(chk.MAX_RADIUS + 1):
    for _b in range(_a, chk.MAX_RADIUS + 1):
        for _c in range(_b, chk.MAX_RADIUS + 1):
            _sz, _col = chk.shell_moment_column(_a, _b, _c)
            ALL_SHELLS.append((_a, _b, _c))
            ALL_SIZES.append(_sz)
            ALL_COLS.append(_col)

N_SHELLS = len(ALL_SHELLS)  # 84
SIZES_NP = np.array(ALL_SIZES, dtype=int)
M_ALL = np.array(ALL_COLS, dtype=float).T  # shape (11, 84)
SHELL_INDEX = {s: i for i, s in enumerate(ALL_SHELLS)}

C_POLY = np.zeros((chk.N_EQ, 5), dtype=float)
for _i, (_, _, _, _coeff, _deg) in enumerate(chk.MOMENTS):
    C_POLY[_i, _deg] = float(_coeff)

T_STAR_MIN = 0.6979533220196872
T_FULL_MAX = 4.3350135591


def gauss_rhs(T: float) -> np.ndarray:
    return C_POLY @ np.array([1.0, T, T * T, T ** 3, T ** 4])


def lp_feasible_basis(subset: Sequence[int], T: float) -> Optional[List[int]]:
    """Return a feasible 11-shell basis (local indices into `subset`) at T, or None."""
    m = len(subset)
    if m < chk.N_EQ:
        return None
    M_sub = M_ALL[:, subset]
    rhs = gauss_rhs(T)
    Mnorm = M_sub / rhs[:, None]
    w_ub = np.array([np.min(1.0 / Mnorm[Mnorm[:, j] > 0, j]) for j in range(m)])
    A_s = Mnorm * w_ub[None, :]
    res = linprog(
        c=np.zeros(m),
        A_eq=A_s,
        b_eq=np.ones(chk.N_EQ),
        bounds=(0.0, 1.0),
        method="highs",
        options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10},
    )
    if not res.success:
        return None
    w = np.maximum(0.0, res.x * w_ub)
    if np.max(np.abs(M_sub @ w - rhs) / rhs) > 1e-8:
        return None
    # Pick top-11 weights (or complete to invertible 11-basis)
    nz = [j for j in range(m) if w[j] > 1e-13]
    if len(nz) == chk.N_EQ:
        return sorted(nz)
    # Use HiGHS simplex basis if available, else pick 11 linearly independent cols containing nz
    order = list(np.argsort(-res.x))
    basis: List[int] = []
    for j in order:
        cand = basis + [int(j)]
        if np.linalg.matrix_rank(M_sub[:, cand]) == len(cand):
            basis = cand
            if len(basis) == chk.N_EQ:
                break
    return sorted(basis) if len(basis) == chk.N_EQ else None


def basis_valid_interval_at(M_sub: np.ndarray, basis: List[int], T_ref: float) -> Optional[Tuple[float, float, int, int, np.ndarray]]:
    """
    For an 11-shell basis (local indices in M_sub) feasible at T_ref, return:
      (T_left, T_right, pos_exit_left, pos_exit_right, W_poly)
    where pos_exit_left/right is the basis position (0..10) vanishing at T_left/T_right.
    """
    B = M_sub[:, basis]
    try:
        W = np.linalg.solve(B, C_POLY)  # (11, 5)
    except np.linalg.LinAlgError:
        return None
    vals_ref = W @ np.array([1.0, T_ref, T_ref ** 2, T_ref ** 3, T_ref ** 4])
    if np.min(vals_ref) < -1e-10:
        return None

    t_left = T_STAR_MIN - 1e-6
    pos_left = -1
    t_right = T_FULL_MAX + 0.1
    pos_right = -1

    for pos in range(chk.N_EQ):
        coeffs_desc = W[pos, ::-1]
        nz = np.where(np.abs(coeffs_desc) > 1e-15)[0]
        if len(nz) == 0:
            continue
        rts = np.roots(coeffs_desc[nz[0]:])
        for r in rts:
            if abs(r.imag) < 1e-8:
                rv = float(r.real)
                if rv < T_ref - 1e-9:
                    if rv > t_left:
                        t_left = rv
                        pos_left = pos
                elif rv > T_ref + 1e-9:
                    if rv < t_right:
                        t_right = rv
                        pos_right = pos
                else:
                    # Root right at T_ref: check derivative sign!
                    deriv = float(np.dot(W[pos, 1:], [1.0, 2 * T_ref, 3 * T_ref ** 2, 4 * T_ref ** 3]))
                    if deriv > 1e-12:
                        if rv > t_left:
                            t_left = rv
                            pos_left = pos
                    elif deriv < -1e-12:
                        if rv < t_right:
                            t_right = rv
                            pos_right = pos
    # Sanity check midpoint
    if t_right <= t_left + 1e-9:
        return None
    return (t_left, t_right, pos_left, pos_right, W)


def parametric_walk(
    subset: Sequence[int],
    seed_basis: List[int],
    seed_T: float,
    max_steps: int = 24,
) -> Optional[Tuple[float, float, float, List[List[int]], List[Tuple[str, float, int, int]]]]:
    """
    Walk right and left from (seed_basis, seed_T) via exact parametric simplex pivots.
    Returns (ratio, T_min, T_max, list_of_local_bases, list_of_bp_info)
    where each bp_info is (kind, T_approx, basis_idx_for_poly, shell_pos_in_basis).
    """
    M_sub = M_ALL[:, subset]
    m = len(subset)
    init = basis_valid_interval_at(M_sub, seed_basis, seed_T)
    if init is None:
        return None
    tl0, tr0, pl0, pr0, _ = init

    # Walk RIGHT
    right_bases: List[List[int]] = [list(seed_basis)]
    right_intervals: List[Tuple[float, float, int, int]] = [(tl0, tr0, pl0, pr0)]
    cur_b = list(seed_basis)
    cur_tr = tr0
    cur_pr = pr0
    visited = {tuple(cur_b)}

    for _ in range(max_steps):
        if cur_pr < 0 or cur_tr >= T_FULL_MAX + 0.05:
            break
        # Try pivoting every non-basic shell in `subset` into position `cur_pr`!
        nonbasic = [j for j in range(m) if j not in cur_b]
        best_next = None
        # Test just past cur_tr
        t_probe = cur_tr + min(1e-5, max(1e-7, 1e-5 * cur_tr))
        for enter in nonbasic:
            cand_b = sorted(cur_b[:cur_pr] + cur_b[cur_pr + 1 :] + [enter])
            if tuple(cand_b) in visited:
                continue
            info = basis_valid_interval_at(M_sub, cand_b, t_probe)
            if info is not None and info[1] > cur_tr + 1e-7:
                # Verify that cand_b actually holds right down to cur_tr (no gap!)
                if info[0] <= cur_tr + 1e-6:
                    if best_next is None or info[1] > best_next[1][1]:
                        best_next = (cand_b, info)
        if best_next is None:
            # Fallback: try LP slightly past cur_tr (handles degenerate multi-shell pivots!)
            fb_b = lp_feasible_basis(subset, cur_tr + 1e-5)
            if fb_b is not None and tuple(fb_b) not in visited:
                info = basis_valid_interval_at(M_sub, fb_b, cur_tr + 1e-5)
                if info is not None and info[0] <= cur_tr + 2e-5 and info[1] > cur_tr + 1e-6:
                    best_next = (fb_b, info)
        if best_next is None:
            break
        cur_b, (ntl, ntr, npl, npr, _) = best_next
        visited.add(tuple(cur_b))
        right_bases.append(cur_b)
        right_intervals.append((ntl, ntr, npl, npr))
        cur_tr, cur_pr = ntr, npr

    # Walk LEFT from seed
    left_bases: List[List[int]] = []
    left_intervals: List[Tuple[float, float, int, int]] = []
    cur_b = list(seed_basis)
    cur_tl = tl0
    cur_pl = pl0

    for _ in range(max_steps):
        if cur_pl < 0 or cur_tl <= T_STAR_MIN + 1e-7:
            break
        nonbasic = [j for j in range(m) if j not in cur_b]
        best_prev = None
        t_probe = cur_tl - min(1e-5, max(1e-7, 1e-5 * cur_tl))
        if t_probe < T_STAR_MIN - 1e-5:
            break
        for enter in nonbasic:
            cand_b = sorted(cur_b[:cur_pl] + cur_b[cur_pl + 1 :] + [enter])
            if tuple(cand_b) in visited:
                continue
            info = basis_valid_interval_at(M_sub, cand_b, t_probe)
            if info is not None and info[0] < cur_tl - 1e-7 and info[1] >= cur_tl - 1e-6:
                if best_prev is None or info[0] < best_prev[1][0]:
                    best_prev = (cand_b, info)
        if best_prev is None:
            fb_b = lp_feasible_basis(subset, t_probe)
            if fb_b is not None and tuple(fb_b) not in visited:
                info = basis_valid_interval_at(M_sub, fb_b, t_probe)
                if info is not None and info[1] >= cur_tl - 2e-5 and info[0] < cur_tl - 1e-6:
                    best_prev = (fb_b, info)
        if best_prev is None:
            break
        cur_b, (ntl, ntr, npl, npr, _) = best_prev
        visited.add(tuple(cur_b))
        left_bases.append(cur_b)
        left_intervals.append((ntl, ntr, npl, npr))
        cur_tl, cur_pl = ntl, npl

    all_bases = list(reversed(left_bases)) + right_bases
    all_ints = list(reversed(left_intervals)) + right_intervals

    t_min = all_ints[0][0]
    t_max = all_ints[-1][1]
    if t_min <= 0 or t_max <= t_min:
        return None
    # Build breakpoint metadata
    bps_meta: List[Tuple[str, float, int, int]] = []
    # Start endpoint: algebraic root of basis 0 at pos all_ints[0][2]
    bps_meta.append(("alg", all_ints[0][0], 0, all_ints[0][2]))
    for r in range(len(all_bases) - 1):
        # Pivot between basis r and basis r+1:
        # Check if they overlap (rational midpoint works!) or meet at exact root (algebraic!)
        tr_r = all_ints[r][1]
        tl_next = all_ints[r + 1][0]
        if tr_r > tl_next + 1e-7:
            bps_meta.append(("rat", 0.5 * (tr_r + tl_next), r, -1))
        else:
            bps_meta.append(("alg", tr_r, r, all_ints[r][3]))
    bps_meta.append(("alg", all_ints[-1][1], len(all_bases) - 1, all_ints[-1][3]))

    return (t_max / t_min, t_min, t_max, all_bases, bps_meta)


def evaluate_subset_best_interval(subset: Sequence[int], hint_T: Optional[float] = None) -> Optional[Tuple[float, float, float, List[List[int]], List[Tuple[str, float, int, int]]]]:
    """Find best connected interval for `subset` using fast probe temperatures + parametric walk."""
    probe_ts = []
    if hint_T is not None:
        probe_ts.append(hint_T)
    probe_ts.extend([0.75, 1.0, 1.35, 1.85, 2.5, 3.3, 4.0])
    best = None
    covered: List[Tuple[float, float]] = []
    for t in probe_ts:
        if any(a <= t <= b for a, b in covered):
            continue
        b0 = lp_feasible_basis(subset, t)
        if b0 is None:
            continue
        res = parametric_walk(subset, b0, t)
        if res is not None:
            covered.append((res[1], res[2]))
            if best is None or res[0] > best[0]:
                best = res
    return best


def build_exact_certificate(
    subset: Sequence[int],
    walk_result: Tuple[float, float, float, List[List[int]], List[Tuple[str, float, int, int]]],
) -> Optional[Dict]:
    """
    Convert a parametric walk result into an EXACT JSON submission and verify it
    directly with check.py (exact Fraction + Sturm sequence).
    """
    _, t_min, t_max, bases, bps_meta = walk_result
    shells_list = [list(ALL_SHELLS[i]) for i in subset]
    cols = [ALL_COLS[i] for i in subset]

    # Solve exact polynomials for each basis to form tight isolating rational brackets!
    exact_polys = []
    for b in bases:
        ps = chk.solve_basis_polynomials([cols[i] for i in b])
        if ps is None:
            return None
        exact_polys.append(ps)

    def make_exact_bp(kind: str, t_val: float, bi: int, sp: int) -> Optional[Dict]:
        if kind == "rat" or sp < 0:
            frac = Fraction(t_val).limit_denominator(10 ** 7)
            return {"type": "rational", "value": f"{frac.numerator}/{frac.denominator}"}
        poly = exact_polys[bi][sp]
        sf = chk.poly_squarefree_part(poly)
        # Try progressively finer brackets around t_val until Sturm isolates 1 root
        for scale in (10 ** 4, 10 ** 6, 10 ** 8, 10 ** 10):
            center = int(round(t_val * scale))
            for rad in (1, 2, 5, 20):
                lo = Fraction(max(1, center - rad), scale)
                hi = Fraction(center + rad, scale)
                vlo = chk.poly_eval(sf, lo)
                vhi = chk.poly_eval(sf, hi)
                if vlo == 0:
                    return {"type": "rational", "value": f"{lo.numerator}/{lo.denominator}"}
                if vhi == 0:
                    return {"type": "rational", "value": f"{hi.numerator}/{hi.denominator}"}
                if vlo * vhi < 0 and chk.count_real_roots_open_closed(sf, lo, hi) == 1:
                    return {
                        "type": "algebraic",
                        "basis_index": bi,
                        "shell_pos": sp,
                        "lo": f"{lo.numerator}/{lo.denominator}",
                        "hi": f"{hi.numerator}/{hi.denominator}",
                    }
        return None

    bps_json = []
    for kind, t_val, bi, sp in bps_meta:
        bp_obj = make_exact_bp(kind, t_val, bi, sp)
        if bp_obj is None:
            return None
        bps_json.append(bp_obj)

    sub = {
        "instance": chk.INSTANCE_ID,
        "shells": shells_list,
        "bases": bases,
        "breakpoints": bps_json,
    }
    verdict = chk.verify_submission(sub)
    if verdict.get("valid"):
        sub["claimed_ratio"] = round(verdict["certified_ratio_lo"], 8)
        return sub
    return None


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261206)
    QMAX = chk.MAX_Q

    print(f"=== Deep Baseline Search for {chk.INSTANCE_ID} (84 shells, Q <= {QMAX}) ===", flush=True)

    # Stage 1: Diverse LP seeding across temperatures [0.70, 4.20]
    seeds: List[Tuple[float, List[int], float]] = []  # (ratio, subset, mid_T)
    seen_sets = set()

    # Add Spiller & Duenweg Q=113 as seed 0
    sd_shells = [
        (0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1), (0, 0, 2),
        (1, 1, 2), (0, 2, 2), (0, 0, 3), (1, 1, 3), (0, 0, 4), (3, 3, 3),
    ]
    sd_idx = sorted(SHELL_INDEX[s] for s in sd_shells)
    res_sd = evaluate_subset_best_interval(sd_idx, hint_T=0.80)
    if res_sd:
        seeds.append((res_sd[0], sd_idx, 0.5 * (res_sd[1] + res_sd[2])))
        seen_sets.add(tuple(sd_idx))
        print(f"Seed Spiller-Duenweg Q=113: ratio={res_sd[0]:.6f} [{res_sd[1]:.6f}, {res_sd[2]:.6f}]", flush=True)

    # Sample 180 randomized small-shell-weighted LPs across log-spaced temperatures
    for trial in range(180):
        T_seed = float(np.geomspace(0.705, 4.15, 180)[trial])
        rhs = gauss_rhs(T_seed)
        Mnorm = M_ALL / rhs[:, None]
        w_ub = np.array([np.min(1.0 / Mnorm[Mnorm[:, j] > 0, j]) for j in range(N_SHELLS)])
        power = float(rng.choice([1.0, 1.5, 2.0, 2.5]))
        cost = (SIZES_NP ** power) * rng.uniform(0.3, 1.7, size=N_SHELLS) * w_ub
        res = linprog(
            c=cost,
            A_eq=Mnorm * w_ub[None, :],
            b_eq=np.ones(chk.N_EQ),
            bounds=(0.0, 1.0),
            method="highs",
        )
        if not res.success:
            continue
        idx = sorted(int(j) for j in range(N_SHELLS) if res.x[j] > 1e-10)
        if int(SIZES_NP[idx].sum()) > QMAX or len(idx) < chk.N_EQ:
            continue
        key = tuple(idx)
        if key in seen_sets:
            continue
        seen_sets.add(key)
        b0 = lp_feasible_basis(idx, T_seed)
        if b0 is None:
            continue
        wres = parametric_walk(idx, b0, T_seed)
        if wres is not None:
            seeds.append((wres[0], idx, 0.5 * (wres[1] + wres[2])))

    seeds.sort(key=lambda x: -x[0])
    print(f"Stage 1 done in {time.time()-t0:.1f}s: {len(seeds)} unique valid seeds; top-5 ratios = {[round(s[0], 4) for s in seeds[:5]]}", flush=True)

    # Stage 2: Deep multi-restart greedy expansion + local search (add / drop / 1-swap / 2-for-1)
    # Pick top 18 diverse seeds across different T ranges
    selected_seeds = seeds[:10]
    # Also add best seeds from different temperature bands
    for lo_t, hi_t in [(0.7, 1.1), (1.1, 1.7), (1.7, 2.5), (2.5, 4.2)]:
        band = [s for s in seeds if lo_t <= s[2] < hi_t]
        for s in band[:2]:
            if s not in selected_seeds:
                selected_seeds.append(s)

    best_overall = None  # (ratio, subset, walk_res)
    best_single_basis = None  # (ratio, subset, walk_res) with K == 1
    best_r5 = None  # best with R <= 5
    best_q125 = None  # best with Q <= 125

    def record_candidate(sub: List[int], wres):
        nonlocal best_overall, best_single_basis, best_r5, best_q125
        ratio = wres[0]
        q_tot = int(SIZES_NP[sub].sum())
        max_r = max(ALL_SHELLS[i][2] for i in sub)
        if best_overall is None or ratio > best_overall[0]:
            best_overall = (ratio, list(sub), wres)
            print(f"  [NEW BEST] ratio={ratio:.6f} [{wres[1]:.6f}, {wres[2]:.6f}] Q={q_tot} ({len(sub)} shells, K={len(wres[3])}, R={max_r})", flush=True)
        if len(wres[3]) == 1 and (best_single_basis is None or ratio > best_single_basis[0]):
            best_single_basis = (ratio, list(sub), wres)
        if max_r <= 5 and (best_r5 is None or ratio > best_r5[0]):
            best_r5 = (ratio, list(sub), wres)
        if q_tot <= 125 and (best_q125 is None or ratio > best_q125[0]):
            best_q125 = (ratio, list(sub), wres)

    for s_idx, (init_ratio, init_sub, init_T) in enumerate(selected_seeds):
        cur = list(init_sub)
        cur_w = evaluate_subset_best_interval(cur, hint_T=init_T)
        if cur_w is None:
            continue
        record_candidate(cur, cur_w)

        # Steepest-ascent + randomized SA/swap passes
        for round_id in range(6):
            improved = False
            cur_q = int(SIZES_NP[cur].sum())
            cur_set = set(cur)
            cur_mid = 0.5 * (cur_w[1] + cur_w[2])

            # (a) Exhaustive best ADD move (any single shell fitting in remaining budget!)
            rem = QMAX - cur_q
            if rem >= 1:
                add_cands = [j for j in range(N_SHELLS) if j not in cur_set and SIZES_NP[j] <= rem]
                best_add = None
                for j in add_cands:
                    cand = sorted(cur + [j])
                    # Fast: reuse current seed basis (shifted into new sorted indices)
                    w2 = evaluate_subset_best_interval(cand, hint_T=cur_mid)
                    if w2 is not None and w2[0] > cur_w[0] + 1e-6:
                        if best_add is None or w2[0] > best_add[1][0]:
                            best_add = (cand, w2)
                if best_add is not None:
                    cur, cur_w = best_add
                    record_candidate(cur, cur_w)
                    improved = True
                    continue

            # (b) Exhaustive DROP of any unused/redundant shell to free Q budget!
            used_local = set(i for b in cur_w[3] for i in b)
            if len(used_local) < len(cur):
                pruned = [cur[i] for i in sorted(used_local)]
                w_pr = evaluate_subset_best_interval(pruned, hint_T=cur_mid)
                if w_pr is not None and w_pr[0] >= cur_w[0] - 1e-6:
                    cur, cur_w = pruned, w_pr
                    cur_q = int(SIZES_NP[cur].sum())
                    cur_set = set(cur)
                    improved = True
                    continue

            # (c) 1-for-1 SWAP moves (sampled + targeted small/medium shells)
            best_swap = None
            out_order = list(range(len(cur)))
            rng.shuffle(out_order)
            for out_pos in out_order:
                out_j = cur[out_pos]
                base_list = cur[:out_pos] + cur[out_pos + 1 :]
                rem_swap = QMAX - (cur_q - int(SIZES_NP[out_j]))
                in_cands = [j for j in range(N_SHELLS) if j not in cur_set and SIZES_NP[j] <= rem_swap]
                rng.shuffle(in_cands)
                # Test up to 22 incoming shells per outgoing shell
                for in_j in in_cands[:22]:
                    cand = sorted(base_list + [in_j])
                    w2 = evaluate_subset_best_interval(cand, hint_T=cur_mid)
                    if w2 is not None and w2[0] > cur_w[0] + 1e-5:
                        if best_swap is None or w2[0] > best_swap[1][0]:
                            best_swap = (cand, w2)
            if best_swap is not None:
                cur, cur_w = best_swap
                record_candidate(cur, cur_w)
                improved = True
                continue

            # (d) 1-big-out -> 2-small-in SWAP (great for trading a 24-shell for two 12/8/6-shells!)
            big_positions = [p for p, j in enumerate(cur) if SIZES_NP[j] >= 24]
            best_12 = None
            for out_pos in big_positions:
                out_j = cur[out_pos]
                base_list = cur[:out_pos] + cur[out_pos + 1 :]
                rem_12 = QMAX - (cur_q - int(SIZES_NP[out_j]))
                small_cands = [j for j in range(N_SHELLS) if j not in cur_set and SIZES_NP[j] <= 12]
                for _ in range(40):
                    if len(small_cands) < 2:
                        break
                    a, b = rng.choice(small_cands, size=2, replace=False)
                    if int(SIZES_NP[a] + SIZES_NP[b]) > rem_12:
                        continue
                    cand = sorted(base_list + [int(a), int(b)])
                    w2 = evaluate_subset_best_interval(cand, hint_T=cur_mid)
                    if w2 is not None and w2[0] > cur_w[0] + 1e-5:
                        if best_12 is None or w2[0] > best_12[1][0]:
                            best_12 = (cand, w2)
            if best_12 is not None:
                cur, cur_w = best_12
                record_candidate(cur, cur_w)
                improved = True
                continue

            if not improved:
                break

    print(f"\n=== Stage 2 complete in {time.time()-t0:.1f}s ===", flush=True)

    # Stage 3: Build exact Sturm-verified certificates for all milestones!
    results_summary = {}
    for name, item in [
        ("best_overall_R6_Q150", best_overall),
        ("best_single_basis_K1", best_single_basis),
        ("best_R5_Q150", best_r5),
        ("best_Q125", best_q125),
    ]:
        if item is None:
            continue
        ratio, sub_idx, wres = item
        cert = build_exact_certificate(sub_idx, wres)
        if cert is not None:
            v = chk.verify_submission(cert)
            print(f"[CERTIFIED] {name}: ratio={v['certified_ratio_lo']:.8f} [{v['T_min']:.8f}, {v['T_max']:.8f}] Q={v['Q']} ({v['num_shells']} shells, K={v['num_segments']})", flush=True)
            results_summary[name] = {"verdict": v, "certificate": cert}
        else:
            print(f"[WARN] {name}: walk ratio={ratio:.6f} failed exact cert conversion!", flush=True)

    # Save best certificate and comparison data
    out_dir = ROOT
    if "best_overall_R6_Q150" in results_summary:
        best_cert = results_summary["best_overall_R6_Q150"]["certificate"]
        (out_dir / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
        (out_dir / "record_verdict.json").write_text(
            json.dumps(results_summary["best_overall_R6_Q150"]["verdict"], indent=2), encoding="utf-8"
        )
    (out_dir / "search" / "baseline_results.json").write_text(
        json.dumps(results_summary, indent=2), encoding="utf-8"
    )
    print(f"Saved results to {out_dir}", flush=True)


if __name__ == "__main__":
    main()
