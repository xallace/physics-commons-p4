#!/usr/bin/env python3
"""
Targeted exact-Sturm polisher for LBM-D3-M9-R6-Q150.
Starts from the certified R=5 Q=149 (2.84141345) and K=1 Q=137 (1.83126420) solutions,
performs exhaustive 1-swap, add, drop, and targeted 2-swap polishing over all 84 O_h shells
of R <= 6, and certifies every improvement via check.py's exact rational Sturm verifier.
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "search"))
import check as chk  # noqa: E402
import search_baseline as sb  # noqa: E402


def build_exact_certificate_robust(
    subset: Sequence[int],
    walk_result: Tuple[float, float, float, List[List[int]], List[Tuple[str, float, int, int]]],
) -> Optional[Dict]:
    """
    Robust exact certificate builder: uses exact rational Sturm root isolation
    directly on each basis's exact Fraction polynomials, automatically refining
    brackets and eliminating degenerate micro-segments.
    """
    _, t_min, t_max, raw_bases, raw_bps = walk_result
    shells_list = [list(sb.ALL_SHELLS[i]) for i in subset]
    cols = [sb.ALL_COLS[i] for i in subset]

    # Solve exact polynomials for each basis in raw_bases
    exact_polys = []
    for b in raw_bases:
        ps = chk.solve_basis_polynomials([cols[i] for i in b])
        if ps is None:
            return None
        exact_polys.append(ps)

    def find_exact_root_near(poly: chk.Poly, t_approx: float) -> Optional[Tuple[str, Fraction, Fraction]]:
        """Isolate exact real root of `poly` nearest to `t_approx`."""
        sf = chk.poly_squarefree_part(poly)
        if chk.poly_deg(sf) <= 0:
            return None
        for exp in (4, 6, 8, 10, 12):
            scale = 10 ** exp
            center = int(round(t_approx * scale))
            for rad in (1, 2, 5, 15, 50):
                lo = Fraction(max(1, center - rad), scale)
                hi = Fraction(center + rad, scale)
                vlo = chk.poly_eval(sf, lo)
                vhi = chk.poly_eval(sf, hi)
                if vlo == 0:
                    return ("rat", lo, lo)
                if vhi == 0:
                    return ("rat", hi, hi)
                if vlo * vhi < 0 and chk.count_real_roots_open_closed(sf, lo, hi) == 1:
                    return ("alg", lo, hi)
        return None

    # For each segment r, check ALL 11 polynomials to find the true exact valid interval [a_r, b_r]
    # around the segment midpoint! This avoids any float-root misattribution of shell_pos.
    seg_info = []
    for r, b in enumerate(raw_bases):
        t_approx_lo = raw_bps[r][1]
        t_approx_hi = raw_bps[r + 1][1]
        t_mid = 0.5 * (t_approx_lo + t_approx_hi)
        if t_approx_hi - t_approx_lo < 1e-7:
            continue
        # Find exact left & right limiting roots of basis r around t_mid
        M_sub = sb.M_ALL[:, subset]
        info = sb.basis_valid_interval_at(M_sub, b, t_mid)
        if info is None:
            return None
        tl, tr, pl, pr, _ = info
        seg_info.append((b, exact_polys[r], tl, tr, pl, pr))

    if not seg_info:
        return None

    # Drop any redundant segment completely contained in a neighbor
    cleaned = [seg_info[0]]
    for item in seg_info[1:]:
        prev = cleaned[-1]
        if item[3] <= prev[3] + 1e-8:
            continue
        cleaned.append(item)

    K = len(cleaned)
    bases_out = [c[0] for c in cleaned]
    bps_out = []

    # First breakpoint: exact left root of segment 0
    b0, p0, tl0, tr0, pl0, pr0 = cleaned[0]
    r0 = find_exact_root_near(p0[pl0], tl0) if pl0 >= 0 else None
    if r0 is None:
        f = Fraction(tl0 + 1e-6).limit_denominator(10 ** 7)
        bps_out.append({"type": "rational", "value": f"{f.numerator}/{f.denominator}"})
    elif r0[0] == "rat":
        bps_out.append({"type": "rational", "value": f"{r0[1].numerator}/{r0[1].denominator}"})
    else:
        bps_out.append({
            "type": "algebraic", "basis_index": 0, "shell_pos": pl0,
            "lo": f"{r0[1].numerator}/{r0[1].denominator}", "hi": f"{r0[2].numerator}/{r0[2].denominator}",
        })

    # Interior breakpoints between segment r and r+1
    for r in range(K - 1):
        _, pr_polys, tlr, trr, plr, prr = cleaned[r]
        _, pn_polys, tln, trn, pln, prn = cleaned[r + 1]
        if trr > tln + 1e-7:
            # Strict overlap: exact rational midpoint!
            mid_f = Fraction(0.5 * (trr + tln)).limit_denominator(10 ** 7)
            bps_out.append({"type": "rational", "value": f"{mid_f.numerator}/{mid_f.denominator}"})
        else:
            # Exact simplex pivot at trr == tln: isolate root of exiting poly pr_polys[prr]
            rp = find_exact_root_near(pr_polys[prr], trr) if prr >= 0 else None
            if rp is None and pln >= 0:
                rp = find_exact_root_near(pn_polys[pln], tln)
                if rp is not None and rp[0] == "alg":
                    bps_out.append({
                        "type": "algebraic", "basis_index": r + 1, "shell_pos": pln,
                        "lo": f"{rp[1].numerator}/{rp[1].denominator}", "hi": f"{rp[2].numerator}/{rp[2].denominator}",
                    })
                    continue
            if rp is None:
                return None
            if rp[0] == "rat":
                bps_out.append({"type": "rational", "value": f"{rp[1].numerator}/{rp[1].denominator}"})
            else:
                bps_out.append({
                    "type": "algebraic", "basis_index": r, "shell_pos": prr,
                    "lo": f"{rp[1].numerator}/{rp[1].denominator}", "hi": f"{rp[2].numerator}/{rp[2].denominator}",
                })

    # Last breakpoint: exact right root of segment K-1
    _, pL, tlL, trL, plL, prL = cleaned[-1]
    rL = find_exact_root_near(pL[prL], trL) if prL >= 0 else None
    if rL is None:
        f = Fraction(trL - 1e-6).limit_denominator(10 ** 7)
        bps_out.append({"type": "rational", "value": f"{f.numerator}/{f.denominator}"})
    elif rL[0] == "rat":
        bps_out.append({"type": "rational", "value": f"{rL[1].numerator}/{rL[1].denominator}"})
    else:
        bps_out.append({
            "type": "algebraic", "basis_index": K - 1, "shell_pos": prL,
            "lo": f"{rL[1].numerator}/{rL[1].denominator}", "hi": f"{rL[2].numerator}/{rL[2].denominator}",
        })

    sub = {
        "instance": chk.INSTANCE_ID,
        "shells": shells_list,
        "bases": bases_out,
        "breakpoints": bps_out,
    }
    v = chk.verify_submission(sub)
    if v.get("valid"):
        sub["claimed_ratio"] = round(v["certified_ratio_lo"], 8)
        return sub
    return None


def exhaustive_polish(start_shells: List[Tuple[int, int, int]], label: str, max_rounds: int = 8) -> Tuple[float, List[int], Dict, Dict]:
    t0 = time.time()
    cur = sorted(sb.SHELL_INDEX[s] for s in start_shells)
    cur_w = sb.evaluate_subset_best_interval(cur)
    assert cur_w is not None
    cur_cert = build_exact_certificate_robust(cur, cur_w)
    assert cur_cert is not None
    cur_v = chk.verify_submission(cur_cert)
    print(f"[{label}] start: certified ratio={cur_v['certified_ratio_lo']:.8f} [{cur_v['T_min']:.6f}, {cur_v['T_max']:.6f}] Q={cur_v['Q']} ({len(cur)} shells, K={cur_v['num_segments']})", flush=True)

    rng = np.random.default_rng(777)

    for rnd in range(max_rounds):
        improved = False
        cur_q = int(sb.SIZES_NP[cur].sum())
        cur_set = set(cur)
        cur_mid = 0.5 * (cur_w[1] + cur_w[2])

        # 1. Exhaustive ADD
        rem = chk.MAX_Q - cur_q
        if rem >= 1:
            best_cand = None
            for j in range(sb.N_SHELLS):
                if j in cur_set or sb.SIZES_NP[j] > rem:
                    continue
                cand = sorted(cur + [j])
                w2 = sb.evaluate_subset_best_interval(cand, hint_T=cur_mid)
                if w2 is not None and w2[0] > cur_v["certified_ratio_lo"] + 1e-5:
                    if best_cand is None or w2[0] > best_cand[1][0]:
                        best_cand = (cand, w2)
            if best_cand is not None:
                c2 = build_exact_certificate_robust(best_cand[0], best_cand[1])
                if c2 is not None:
                    v2 = chk.verify_submission(c2)
                    if v2["valid"] and v2["certified_ratio_lo"] > cur_v["certified_ratio_lo"] + 1e-5:
                        cur, cur_w, cur_cert, cur_v = best_cand[0], best_cand[1], c2, v2
                        print(f"  [rnd {rnd} ADD ] certified={cur_v['certified_ratio_lo']:.8f} [{cur_v['T_min']:.6f}, {cur_v['T_max']:.6f}] Q={cur_v['Q']} ({len(cur)} shells, K={cur_v['num_segments']})", flush=True)
                        improved = True
                        continue

        # 2. Exhaustive 1-for-1 SWAP over ALL 84 shells!
        best_swap = None
        for out_pos in range(len(cur)):
            out_j = cur[out_pos]
            base_list = cur[:out_pos] + cur[out_pos + 1 :]
            rem_swap = chk.MAX_Q - (cur_q - int(sb.SIZES_NP[out_j]))
            for in_j in range(sb.N_SHELLS):
                if in_j in cur_set or sb.SIZES_NP[in_j] > rem_swap:
                    continue
                cand = sorted(base_list + [in_j])
                w2 = sb.evaluate_subset_best_interval(cand, hint_T=cur_mid)
                if w2 is not None and w2[0] > cur_v["certified_ratio_lo"] + 1e-5:
                    if best_swap is None or w2[0] > best_swap[1][0]:
                        best_swap = (cand, w2)
        if best_swap is not None:
            c2 = build_exact_certificate_robust(best_swap[0], best_swap[1])
            if c2 is not None:
                v2 = chk.verify_submission(c2)
                if v2["valid"] and v2["certified_ratio_lo"] > cur_v["certified_ratio_lo"] + 1e-5:
                    cur, cur_w, cur_cert, cur_v = best_swap[0], best_swap[1], c2, v2
                    print(f"  [rnd {rnd} SWAP] certified={cur_v['certified_ratio_lo']:.8f} [{cur_v['T_min']:.6f}, {cur_v['T_max']:.6f}] Q={cur_v['Q']} ({len(cur)} shells, K={cur_v['num_segments']})", flush=True)
                    improved = True
                    continue

        # 3. 1-big-out -> 2-small-in SWAP (replace any >=12 shell with two <=12 shells!)
        big_pos = [p for p, j in enumerate(cur) if sb.SIZES_NP[j] >= 12]
        small_avail = [j for j in range(sb.N_SHELLS) if j not in cur_set and sb.SIZES_NP[j] <= 12]
        best_12 = None
        for out_pos in big_pos:
            out_j = cur[out_pos]
            base_list = cur[:out_pos] + cur[out_pos + 1 :]
            rem_12 = chk.MAX_Q - (cur_q - int(sb.SIZES_NP[out_j]))
            pairs = [(a, b) for idx_a, a in enumerate(small_avail) for b in small_avail[idx_a + 1 :] if sb.SIZES_NP[a] + sb.SIZES_NP[b] <= rem_12]
            if len(pairs) > 90:
                sel = rng.choice(len(pairs), size=90, replace=False)
                pairs = [pairs[i] for i in sel]
            for a, b in pairs:
                cand = sorted(base_list + [a, b])
                w2 = sb.evaluate_subset_best_interval(cand, hint_T=cur_mid)
                if w2 is not None and w2[0] > cur_v["certified_ratio_lo"] + 1e-5:
                    if best_12 is None or w2[0] > best_12[1][0]:
                        best_12 = (cand, w2)
        if best_12 is not None:
            c2 = build_exact_certificate_robust(best_12[0], best_12[1])
            if c2 is not None:
                v2 = chk.verify_submission(c2)
                if v2["valid"] and v2["certified_ratio_lo"] > cur_v["certified_ratio_lo"] + 1e-5:
                    cur, cur_w, cur_cert, cur_v = best_12[0], best_12[1], c2, v2
                    print(f"  [rnd {rnd} 1->2] certified={cur_v['certified_ratio_lo']:.8f} [{cur_v['T_min']:.6f}, {cur_v['T_max']:.6f}] Q={cur_v['Q']} ({len(cur)} shells, K={cur_v['num_segments']})", flush=True)
                    improved = True
                    continue

        if not improved:
            print(f"  [{label}] local optimum reached at round {rnd} ({time.time()-t0:.1f}s)", flush=True)
            break

    return cur_v["certified_ratio_lo"], cur, cur_cert, cur_v


def main() -> None:
    data = json.loads((ROOT / "search" / "baseline_results.json").read_text(encoding="utf-8"))
    start_r5 = [tuple(s) for s in data["best_R5_Q150"]["certificate"]["shells"]]
    start_k1 = [tuple(s) for s in data["best_single_basis_K1"]["certificate"]["shells"]]

    r1, sub1, cert1, v1 = exhaustive_polish(start_r5, "From-R5-2.84", max_rounds=10)
    r2, sub2, cert2, v2 = exhaustive_polish(start_k1, "From-K1-1.83", max_rounds=8)

    best_r, best_sub, best_cert, best_v = (r1, sub1, cert1, v1) if r1 >= r2 else (r2, sub2, cert2, v2)
    print(f"\n=== FINAL CERTIFIED RECORD: ratio={best_v['certified_ratio_lo']:.10f} [{best_v['T_min']:.8f}, {best_v['T_max']:.8f}] Q={best_v['Q']} ({best_v['num_shells']} shells, K={best_v['num_segments']}) ===", flush=True)
    print("Shells:", best_cert["shells"], flush=True)

    (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
    (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
