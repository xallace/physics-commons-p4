#!/usr/bin/env python3
"""
Physics-guided search for LBM-D3-M9-R6-Q150 exploiting the exact algebraic structure:
  - On all 19 small shells (size <= 12), E[x^6 y^2] == E[x^4 y^4] identically,
    whereas Gaussian requires 15 T^4 vs 9 T^4.
  - Thus every feasible set needs >= 1 off-diagonal shell (size 24 or 48), while
    packing many small shells (size 1, 6, 8, 12) maximizes Caratheodory pivot freedom!

Tests:
  1. High-density small-shell + 2 or 3 off-diagonal 24-shell combinations.
  2. Multi-restart SA + exhaustive 1-swap / 2-swap polishing with exact Sturm certification.
"""

from __future__ import annotations

import json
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


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(202612069)
    QMAX = chk.MAX_Q

    small_ids = [i for i in range(sb.N_SHELLS) if sb.ALL_SIZES[i] <= 12]  # 19 shells
    sz24_ids = [i for i in range(sb.N_SHELLS) if sb.ALL_SIZES[i] == 24]   # 45 shells

    print(f"Small shells (<=12): {len(small_ids)}, 24-shells: {len(sz24_ids)}", flush=True)

    # Phase 1: Explore packing 11..15 small shells + 1..3 off-diagonal 24-shells within Q <= 150!
    candidates: List[Tuple[float, List[int], object]] = []
    seen = set()

    # Systematic: for each 24-shell pair (sampled 400 smart pairs spanning low & high radius) + greedy small shells
    # Sort 24-shells by max coordinate so we deliberately pair low-R (R<=3) with high-R (R=5,6)!
    low24 = [i for i in sz24_ids if sb.ALL_SHELLS[i][2] <= 3]
    mid24 = [i for i in sz24_ids if sb.ALL_SHELLS[i][2] in (4, 5)]
    hi24 = [i for i in sz24_ids if sb.ALL_SHELLS[i][2] == 6]
    print(f"24-shells by radius: R<=3: {len(low24)}, R=4..5: {len(mid24)}, R=6: {len(hi24)}", flush=True)

    # First test: 1 single 24-shell + maximum small shells (Q <= 150 -> 126 velocities left for small shells!)
    # Notice: all 19 small shells = 157; dropping ~31 velocities (e.g. 2x12 + 1x8 = 32 -> 125, +24 = 149!)
    # gives 16 small shells + 1 x 24-shell = 17 shells total!!
    print("\n--- Testing 1 x 24-shell + 15..16 small shells (Q <= 150) ---", flush=True)
    for trial in range(180):
        s24 = int(rng.choice(sz24_ids))
        # Randomly drop small shells until total Q <= 150 - 24 = 126
        cur_sm = list(small_ids)
        while sum(sb.ALL_SIZES[i] for i in cur_sm) > QMAX - 24:
            # Prefer dropping 12-shells or 8-shells
            weights = np.array([sb.ALL_SIZES[i] ** 1.5 for i in cur_sm], dtype=float)
            weights /= weights.sum()
            drop_pos = int(rng.choice(len(cur_sm), p=weights))
            cur_sm.pop(drop_pos)
        sub = sorted(cur_sm + [s24])
        key = tuple(sub)
        if key in seen:
            continue
        seen.add(key)
        w = sb.evaluate_subset_best_interval(sub)
        if w is not None and w[0] > 1.5:
            candidates.append((w[0], sub, w))

    # Second test: 2 x 24-shells (low+high, low+mid, mid+high) + 12..14 small shells (budget 102 left!)
    print("--- Testing 2 x 24-shells + 12..14 small shells (Q <= 150) ---", flush=True)
    for trial in range(260):
        mode = trial % 3
        if mode == 0:
            a = int(rng.choice(low24))
            b = int(rng.choice(hi24))
        elif mode == 1:
            a = int(rng.choice(low24))
            b = int(rng.choice(mid24))
        else:
            a, b = [int(x) for x in rng.choice(sz24_ids, size=2, replace=False)]
        if a == b:
            continue
        cur_sm = list(small_ids)
        while sum(sb.ALL_SIZES[i] for i in cur_sm) > QMAX - 48:
            weights = np.array([sb.ALL_SIZES[i] ** 1.3 for i in cur_sm], dtype=float)
            weights /= weights.sum()
            cur_sm.pop(int(rng.choice(len(cur_sm), p=weights)))
        sub = sorted(cur_sm + [a, b])
        key = tuple(sub)
        if key in seen:
            continue
        seen.add(key)
        w = sb.evaluate_subset_best_interval(sub)
        if w is not None and w[0] > 1.8:
            candidates.append((w[0], sub, w))

    # Third test: 3 x 24-shells (low + mid + hi) + 10..12 small shells (budget 78 left!)
    print("--- Testing 3 x 24-shells + 10..12 small shells (Q <= 150) ---", flush=True)
    for trial in range(180):
        a = int(rng.choice(low24))
        b = int(rng.choice(mid24))
        c = int(rng.choice(hi24))
        cur_sm = list(small_ids)
        while sum(sb.ALL_SIZES[i] for i in cur_sm) > QMAX - 72:
            weights = np.array([sb.ALL_SIZES[i] ** 1.3 for i in cur_sm], dtype=float)
            weights /= weights.sum()
            cur_sm.pop(int(rng.choice(len(cur_sm), p=weights)))
        sub = sorted(cur_sm + [a, b, c])
        key = tuple(sub)
        if key in seen:
            continue
        seen.add(key)
        w = sb.evaluate_subset_best_interval(sub)
        if w is not None and w[0] > 1.8:
            candidates.append((w[0], sub, w))

    candidates.sort(key=lambda x: -x[0])
    print(f"\nPhase 1 finished in {time.time()-t0:.1f}s: {len(candidates)} strong candidates found!", flush=True)
    for k, (r, sub, w) in enumerate(candidates[:10]):
        q = int(sb.SIZES_NP[sub].sum())
        n24 = sum(1 for i in sub if sb.ALL_SIZES[i] == 24)
        print(f"  top-{k+1:2d}: ratio={r:.6f} [{w[1]:.5f}, {w[2]:.5f}] Q={q} ({len(sub)} shells, {n24}x24, K={len(w[3])})", flush=True)

    # Phase 2: Exhaustive exact-Sturm polish of the top 5 diverse seeds!
    best_cert = None
    best_v = None
    for k, (r, sub, w) in enumerate(candidates[:4]):
        start_sh = [sb.ALL_SHELLS[i] for i in sub]
        # Verify initial seed converts cleanly before polishing
        c0 = pr.build_exact_certificate_robust(sub, w)
        if c0 is None:
            print(f"  [skip top-{k+1}: initial cert build failed]", flush=True)
            continue
        r_pol, sub_pol, cert_pol, v_pol = pr.exhaustive_polish(start_sh, f"Guided-{k+1}", max_rounds=8)
        if best_v is None or v_pol["certified_ratio_lo"] > best_v["certified_ratio_lo"]:
            best_cert, best_v = cert_pol, v_pol

    # Compare with existing record_verdict.json if present
    rec_path = ROOT / "record_verdict.json"
    if rec_path.exists():
        old_v = json.loads(rec_path.read_text(encoding="utf-8"))
        print(f"\nPrevious certified record: {old_v['certified_ratio_lo']:.10f}", flush=True)
        if best_v is not None and best_v["certified_ratio_lo"] > old_v["certified_ratio_lo"]:
            print(f"NEW CERTIFIED RECORD:      {best_v['certified_ratio_lo']:.10f} (+{best_v['certified_ratio_lo'] - old_v['certified_ratio_lo']:.6f})!", flush=True)
            (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
            (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")
    elif best_v is not None:
        (ROOT / "record_submission.json").write_text(json.dumps(best_cert, indent=2), encoding="utf-8")
        (ROOT / "record_verdict.json").write_text(json.dumps(best_v, indent=2), encoding="utf-8")

    if best_v is not None:
        print(f"Best guided verdict: {json.dumps(best_v)}", flush=True)


if __name__ == "__main__":
    main()
