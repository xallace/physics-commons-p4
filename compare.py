#!/usr/bin/env python3
"""
Reproducible comparison benchmark table for LBM-D3-M9-R6-Q150.
Runs check.py (exact rational + Sturm-sequence proof) on every benchmark model
(published Spiller & Duenweg 2020, best single-basis K=1, best R=5 Q<=150,
and current certified record) and writes comparison.json.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import check as chk  # noqa: E402


def main() -> int:
    rows = []

    def add_entry(label: str, path_or_cert, notes: str) -> None:
        t0 = time.perf_counter()
        if isinstance(path_or_cert, (str, Path)):
            cert = json.loads(Path(path_or_cert).read_text(encoding="utf-8"))
        else:
            cert = path_or_cert
        v = chk.verify_submission(cert)
        dt = time.perf_counter() - t0
        if not v.get("valid"):
            raise RuntimeError(f"Benchmark '{label}' failed verification: {v}")
        rows.append({
            "label": label,
            "Q": v["Q"],
            "num_shells": v["num_shells"],
            "max_R": max(max(s) for s in cert["shells"]),
            "num_segments": v["num_segments"],
            "T_min": v["T_min"],
            "T_max": v["T_max"],
            "certified_ratio_lo": v["certified_ratio_lo"],
            "certified_ratio_hi": v["certified_ratio_hi"],
            "verify_seconds": round(dt, 4),
            "notes": notes,
        })

    # 1. Published literature baseline: Spiller & Duenweg (2020) Table II
    add_entry(
        "Spiller & Duenweg (2020) Tab. II",
        ROOT / "example_submission.json",
        "Published 11-shell R=4 model (Phys. Rev. E 101, 043310)",
    )

    # 2. Best compact Q<=125 & best K=1 & best R=5 from baseline_results.json
    base_path = ROOT / "search" / "baseline_results.json"
    if base_path.exists():
        bdata = json.loads(base_path.read_text(encoding="utf-8"))
        if "best_Q125" in bdata:
            add_entry(
                "Compact 11-shell (Q=113, R=6, K=1)",
                bdata["best_Q125"]["certificate"],
                "Single-basis 11-shell upgrade with (0,0,6)",
            )
        if "best_single_basis_K1" in bdata:
            add_entry(
                "Best Single-Basis K=1 (Q=137, R=4)",
                bdata["best_single_basis_K1"]["certificate"],
                "Best single global degree-4 polynomial found",
            )
        if "best_R5_Q150" in bdata:
            add_entry(
                "Best R<=5 Multi-Basis (Q=149, K=7)",
                bdata["best_R5_Q150"]["certificate"],
                "Piecewise-basis Caratheodory certificate within R<=5",
            )

    # 3. Current certified record
    rec_path = ROOT / "record_submission.json"
    if rec_path.exists():
        add_entry(
            "Current Certified Record (R<=6, Q<=150)",
            rec_path,
            "Best exact Sturm-certified piecewise-basis model",
        )

    out = {
        "instance": chk.INSTANCE_ID,
        "universal_Z3_T_min": 0.6979533220,
        "full_lattice_R6_Q2197_upper_bound": 6.211037,
        "benchmarks": rows,
    }
    (ROOT / "comparison.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    print(f"{'Model':42s} | {'Q':>3s} | {'Sh':>2s} | {'R':>1s} | {'K':>2s} | {'T_min':>10s} | {'T_max':>10s} | {'Ratio':>12s} | {'Check(s)':>8s}")
    print("-" * 112)
    for r in rows:
        print(
            f"{r['label']:42s} | {r['Q']:3d} | {r['num_shells']:2d} | {r['max_R']:1d} | {r['num_segments']:2d} | "
            f"{r['T_min']:10.6f} | {r['T_max']:10.6f} | {r['certified_ratio_lo']:12.8f} | {r['verify_seconds']:8.4f}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
