#!/usr/bin/env python3
"""
Fast Simulated Annealing + exact-Sturm polisher for LBM-D3-M9-R6-Q150.
Escapes the 1-swap local optimum at 2.84141345 (R=5) via 2-swap & SA perturbations
targeting R=6 shells, and immediately certifies every new best with check.py.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "search"))
import check as chk  # noqa: E402
import search_baseline as sb  # noqa: E402
import polish_r6 as pr  # noqa: E402


def random_neighbor(cur: List[int], rng: np.random.Generator, qmax: int = chk.MAX_Q) -> Optional[List[int]]:
    cur_set = set(cur)
    cur_q = int(sb.SIZES_NP[cur].sum())
    move = int(rng.choice([0, 1, 2, 3], p=[0.45, 0.20, 0.20, 0.15]))

    if move == 0:
        # 1-for-1 swap
        out_pos = int(rng.integers(len(cur)))
        out_j = cur[out_pos]
        base = cur[:out_pos] + cur[out_pos + 1 :]
        rem = qmax - (cur_q - int(sb.SIZES_NP[out_j]))
        cands = [j for j in range(sb.N_SHELLS) if j not in cur_set and sb.SIZES_NP[j] <= rem]
        if not cands:
            return None
        return sorted(base + [int(rng.choice(cands))])
    elif move == 1:
        # 2-for-2 swap (key to escape 1-swap local optima!)
        if len(cur) < 12:
            return None
        p1, p2 = sorted(rng.choice(len(cur), size=2, replace=False))
        base = [cur[k] for k in range(len(cur)) if k not in (p1, p2)]
        rem = qmax - int(sb.SIZES_NP[base].sum())
        cands = [j for j in range(sb.N_SHELLS) if j not in cur_set and sb.SIZES_NP[j] <= rem]
        if len(cands) < 2:
            return None
        for _ in range(15):
            a, b = [int(x) for x in rng.choice(cands, size=2, replace=False)]
            if int(sb.SIZES_NP[a] + sb.SIZES_NP[b]) <= rem:
                return sorted(base + [a, b])
        return None
    elif move == 2:
        # 1-out -> 2-in (trade a 24 or 12 shell for two smaller shells)
        big = [p for p, j in enumerate(cur) if sb.SIZES_NP[j] >= 12]
        if not big:
            return None
        p1 = int(rng.choice(big))
        base = cur[:p1] + cur[p1 + 1 :]
        rem = qmax - int(sb.SIZES_NP[base].sum())
        cands = [j for j in range(sb.N_SHELLS) if j not in cur_set and sb.SIZES_NP[j] <= 12]
        if len(cands) < 2:
            return None
        for _ in range(15):
            a, b = [int(x) for x in rng.choice(cands, size=2, replace=False)]
            if int(sb.SIZES_NP[a] + sb.SIZES_NP[b]) <= rem:
                return sorted(base + [a, b])
        return None
    else:
        # 2-out -> 1-in (free budget for a high-R 24-shell!)
        if len(cur) < 12:
            return None
        p1, p2 = sorted(rng.choice(len(cur), size=2, replace=False))
        base = [cur[k] for k in range(len(cur)) if k not in (p1, p2)]
        rem = qmax - int(sb.SIZES_NP[base].sum())
        cands = [j for j in range(sb.N_SHELLS) if j not in cur_set and sb.SIZES_NP[j] <= rem]
        if not cands:
            return None
        return sorted(base + [int(rng.choice(cands))])


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(202612061)

    rec_cert = json.loads((ROOT / "record_submission.json").read_text(encoding="utf-8"))
    rec_v = json.loads((ROOT / "record_verdict.json").read_text(encoding="utf-8"))
    best_cert = rec_cert
    best_v = rec_v
    best_ratio = rec_v["certified_ratio_lo"]
    print(f"Starting SA from certified record={best_ratio:.8f} (Q={rec_v['Q']}, K={rec_v['num_segments']})", flush=True)

    start_idx = sorted(sb.SHELL_INDEX[tuple(s)] for s in rec_cert["shells"])
    best_walk_idx = list(start_idx)
    best_walk_r = best_ratio

    # 3 short SA restarts (each ~8 seconds)
    for restart in range(3):
        cur = list(best_walk_idx)
        cur_w = sb.evaluate_subset_best_interval(cur)
        cur_r = cur_w[0] if cur_w else 1.0
        for step in range(280):
            if time.time() - t0 > 35.0:
                break
            temp = 0.25 * (0.04 ** (step / 280.0))
            cand = random_neighbor(cur, rng)
            if cand is None or len(cand) < chk.N_EQ:
                continue
            hint = 0.5 * (cur_w[1] + cur_w[2]) if cur_w else None
            w2 = sb.evaluate_subset_best_interval(cand, hint_T=hint)
            if w2 is None:
                continue
            r2 = w2[0]
            delta = r2 - cur_r
            if delta >= 0 or rng.random() < math.exp(delta / max(1e-6, temp)):
                cur, cur_w, cur_r = cand, w2, r2
                if r2 > best_walk_r + 1e-5:
                    best_walk_r = r2
                    best_walk_idx = list(cand)
                    q = int(sb.SIZES_NP[cand].sum())
                    mr = max(sb.ALL_SHELLS[i][2] for i in cand)
                    print(f"  [SA r={restart} s={step}] walk={r2:.6f} [{w2[1]:.5f}, {w2[2]:.5f}] Q={q} ({len(cand)} sh, K={len(w2[3])}, R={mr})", flush=True)
                    cert = pr.build_exact_certificate_robust(cand, w2)
                    if cert is not None:
                        v = chk.verify_submission(cert)
                        if v["valid"] and v["certified_ratio_lo"] > best_ratio + 1e-5:
                            best_ratio, best_cert, best_v = v["certified_ratio_lo"], cert, v
                            print(f"    -> [EXACT CERTIFIED] {best_ratio:.10f} [{v['T_min']:.6f}, {v['T_max']:.6f}] Q={v['Q']} K={v['num_segments']}", flush=True)
                            (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
                            (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")

    # Final exhaustive 1-swap polish on the best SA find if it improved
    if best_walk_r > rec_v["certified_ratio_lo"] + 1e-4:
        print("\nPolishing best SA find...", flush=True)
        sh_list = [sb.ALL_SHELLS[i] for i in best_walk_idx]
        w_best = sb.evaluate_subset_best_interval(best_walk_idx)
        if w_best is not None and pr.build_exact_certificate_robust(best_walk_idx, w_best) is not None:
            r_p, sub_p, cert_p, v_p = pr.exhaustive_polish(sh_list, "SA-Polish", max_rounds=6)
            if v_p["certified_ratio_lo"] > best_ratio:
                best_ratio, best_cert, best_v = v_p["certified_ratio_lo"], cert_p, v_p
                (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
                (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")

    print(f"\nDone in {time.time()-t0:.1f}s. Best certified: {best_ratio:.10f}", flush=True)


if __name__ == "__main__":
    main()
