#!/usr/bin/env python3
"""
Shared-Support Multi-Temperature LP + Exhaustive Polish + Exact Sturm Certifier
for LBM-D3-M9-R6-Q150.

Key idea:
  Instead of seeding from single-temperature LPs (which only find 11-shell local bases),
  solve a JOINT multi-temperature LP over K_t temperatures (T_1, ..., T_{K_t}):
      M_all w^{(k)} = mu(T_k),  0 <= y_{j,k} <= u_j <= 1,  min sum_j cost_j * u_j
  This directly discovers compact shell sets S (Q <= 150) that simultaneously span
  low, middle, and high temperatures (e.g., 0.70 -> 1.5 -> 3.0+)!
  Then run fast parametric simplex walk + exhaustive 1-swap / 2-for-1 / 1-for-2 polish
  and certify every improvement via check.py's exact rational Sturm verifier.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "search"))
import check as chk  # noqa: E402
import search_baseline as sb  # noqa: E402
import polish_r6 as pr  # noqa: E402


def joint_multi_T_lp_seed(
    Ts: Sequence[float],
    rng: np.random.Generator,
    size_power: float = 1.6,
    r6_bonus: float = 0.85,
) -> Optional[List[int]]:
    """
    Solve a joint shared-support LP across temperatures Ts:
      variables: [y^{(0)} (84), ..., y^{(m-1)} (84), u (84)]
      constraints:
        A_s^{(k)} y^{(k)} = 1  for each k=0..m-1
        y^{(k)}_j - u_j <= 0   for all k, j
      objective:
        min sum_j (size_j ** size_power * jitter_j * r6_factor_j) * u_j
    Returns sorted list of active shell indices with u_j > 1e-7.
    """
    S = sb.N_SHELLS
    m = len(Ts)
    n_vars = (m + 1) * S

    # Equality constraints: m * 11 rows
    A_eq = np.zeros((m * chk.N_EQ, n_vars), dtype=float)
    b_eq = np.ones(m * chk.N_EQ, dtype=float)
    for k, T in enumerate(Ts):
        rhs = sb.gauss_rhs(T)
        Mnorm = sb.M_ALL / rhs[:, None]
        w_ub = np.array([np.min(1.0 / Mnorm[Mnorm[:, j] > 0, j]) for j in range(S)])
        A_eq[k * chk.N_EQ : (k + 1) * chk.N_EQ, k * S : (k + 1) * S] = Mnorm * w_ub[None, :]

    # Inequality constraints: y^{(k)}_j - u_j <= 0  (m * S rows)
    A_ub = np.zeros((m * S, n_vars), dtype=float)
    b_ub = np.zeros(m * S, dtype=float)
    for k in range(m):
        row0 = k * S
        for j in range(S):
            A_ub[row0 + j, k * S + j] = 1.0
            A_ub[row0 + j, m * S + j] = -1.0

    # Objective on u only
    c = np.zeros(n_vars, dtype=float)
    r_max = np.array([sb.ALL_SHELLS[j][2] for j in range(S)], dtype=float)
    r_fac = np.where(r_max >= 5, r6_bonus, 1.0)
    c[m * S :] = (sb.SIZES_NP ** size_power) * r_fac * rng.uniform(0.4, 1.6, size=S)

    res = linprog(
        c=c,
        A_ub=A_ub,
        b_ub=b_ub,
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=(0.0, 1.0),
        method="highs",
    )
    if not res.success:
        return None
    u = res.x[m * S :]
    idx = sorted(int(j) for j in range(S) if u[j] > 1e-8)
    return idx


def prune_to_budget(idx: List[int], T_mid: float, qmax: int = chk.MAX_Q) -> Optional[List[int]]:
    """If sum(size) > qmax, greedily drop largest/least-critical shells until <= qmax."""
    cur = list(idx)
    while int(sb.SIZES_NP[cur].sum()) > qmax:
        if len(cur) <= chk.N_EQ:
            return None
        # Try dropping each shell (preferring large shells) and pick the drop with best ratio
        best_drop = None
        # Check biggest shells first
        order = sorted(range(len(cur)), key=lambda p: -sb.SIZES_NP[cur[p]])
        for pos in order[:8]:
            cand = cur[:pos] + cur[pos + 1 :]
            w = sb.evaluate_subset_best_interval(cand, hint_T=T_mid)
            if w is not None:
                score = w[0]
                if best_drop is None or score > best_drop[0]:
                    best_drop = (score, cand)
        if best_drop is None:
            # Drop largest shell blindly if intermediate feasibility was missed
            cur.pop(order[0])
        else:
            cur = best_drop[1]
    return cur


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(202612062)

    rec_cert = json.loads((ROOT / "record_submission.json").read_text(encoding="utf-8"))
    rec_v = json.loads((ROOT / "record_verdict.json").read_text(encoding="utf-8"))
    best_ratio = rec_v["certified_ratio_lo"]
    best_cert = rec_cert
    best_v = rec_v
    print(f"Starting Deep R=6 Search. Current certified record: {best_ratio:.8f} (Q={rec_v['Q']}, K={rec_v['num_segments']})", flush=True)

    # Phase 1: Joint Multi-Temperature LP Seeding across wide intervals!
    t_tuples = [
        (0.71, 1.25, 2.20),
        (0.71, 1.35, 2.50),
        (0.71, 1.45, 2.80),
        (0.72, 1.60, 3.20),
        (0.75, 1.50, 2.90),
        (0.80, 1.65, 3.40),
        (0.85, 1.80, 3.60),
        (0.90, 1.95, 3.90),
        (1.00, 2.10, 4.10),
        (0.71, 1.15, 1.90, 2.80),
        (0.72, 1.30, 2.20, 3.40),
        (0.78, 1.45, 2.60, 3.80),
    ]

    pool: List[Tuple[float, List[int], object]] = []
    seen = set()

    for tup in t_tuples:
        for trial in range(18):
            pw = float(rng.choice([1.2, 1.6, 2.0, 2.4]))
            r6b = float(rng.choice([0.6, 0.85, 1.0]))
            idx = joint_multi_T_lp_seed(tup, rng, size_power=pw, r6_bonus=r6b)
            if idx is None or len(idx) < chk.N_EQ:
                continue
            q = int(sb.SIZES_NP[idx].sum())
            if q > chk.MAX_Q:
                if q > 220:
                    continue
                idx = prune_to_budget(idx, T_mid=float(np.mean(tup)), qmax=chk.MAX_Q)
                if idx is None or len(idx) < chk.N_EQ:
                    continue
            key = tuple(idx)
            if key in seen:
                continue
            seen.add(key)
            w = sb.evaluate_subset_best_interval(idx, hint_T=float(tup[1]))
            if w is not None and w[0] > 1.8:
                pool.append((w[0], idx, w))
                if w[0] > 2.8:
                    q_now = int(sb.SIZES_NP[idx].sum())
                    mr = max(sb.ALL_SHELLS[i][2] for i in idx)
                    print(f"  [SEED] walk={w[0]:.6f} [{w[1]:.5f}, {w[2]:.5f}] Q={q_now} ({len(idx)} sh, K={len(w[3])}, R={mr})", flush=True)

    pool.sort(key=lambda x: -x[0])
    print(f"\nPhase 1 complete in {time.time()-t0:.1f}s: {len(pool)} strong seeds (top-8: {[round(x[0], 4) for x in pool[:8]]})", flush=True)

    # Phase 2: Certify & exhaustively polish the top 8 diverse seeds!
    polished_hits = []
    for k, (r_walk, sub, w) in enumerate(pool[:8]):
        q_now = int(sb.SIZES_NP[sub].sum())
        mr = max(sb.ALL_SHELLS[i][2] for i in sub)
        print(f"\n--- Polishing seed #{k+1}: walk={r_walk:.6f} [{w[1]:.5f}, {w[2]:.5f}] Q={q_now} ({len(sub)} sh, K={len(w[3])}, R={mr}) ---", flush=True)
        c0 = pr.build_exact_certificate_robust(sub, w)
        if c0 is None:
            print(f"  [cert0 failed; attempting 1-shell repair/polish anyway]", flush=True)
            # Try adding/dropping 1 shell or trimming segments slightly
            continue
        v0 = chk.verify_submission(c0)
        print(f"  [seed #{k+1} EXACT CERTIFIED]: {v0['certified_ratio_lo']:.8f} [{v0['T_min']:.6f}, {v0['T_max']:.6f}] Q={v0['Q']} K={v0['num_segments']}", flush=True)
        if v0["certified_ratio_lo"] > best_ratio + 1e-6:
            best_ratio, best_cert, best_v = v0["certified_ratio_lo"], c0, v0
            (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
            (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")

        sh_list = [sb.ALL_SHELLS[i] for i in sub]
        r_p, sub_p, cert_p, v_p = pr.exhaustive_polish(sh_list, f"MultiT-{k+1}", max_rounds=10)
        polished_hits.append((r_p, v_p, cert_p))
        if v_p["certified_ratio_lo"] > best_ratio + 1e-6:
            best_ratio, best_cert, best_v = v_p["certified_ratio_lo"], cert_p, v_p
            print(f"  >>> NEW CERTIFIED RECORD SAVED: {best_ratio:.10f} [{best_v['T_min']:.6f}, {best_v['T_max']:.6f}] Q={best_v['Q']} ({best_v['num_shells']} sh, K={best_v['num_segments']}) <<<", flush=True)
            (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
            (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")

    # Save top polished hits for comparison
    (ROOT / "search" / "deep_r6_hits.json").write_text(
        json.dumps([{"ratio": r, "verdict": v, "certificate": c} for r, v, c in sorted(polished_hits, key=lambda x: -x[0])], indent=2),
        encoding="utf-8",
    )
    print(f"\n=== Deep R=6 Search finished in {time.time()-t0:.1f}s ===", flush=True)
    print(f"BEST EXACT STURM-CERTIFIED RECORD: {best_ratio:.10f} [{best_v['T_min']:.8f}, {best_v['T_max']:.8f}] Q={best_v['Q']} ({best_v['num_shells']} shells, K={best_v['num_segments']})", flush=True)
    print("Shells:", best_cert["shells"], flush=True)


if __name__ == "__main__":
    main()
