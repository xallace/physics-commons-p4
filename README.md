# LBM-D3-M9-R6-Q150 — Maximum Thermal Stability Ratio of Compact 3D On-Lattice 9th-Order Gauss–Hermite Velocity Sets

Reference materials, benchmark comparison, baseline search scripts, and exact zero-floating-point verifier (`check.py`) for the OpenRSI Physics Commons problem proposal **LBM-D3-M9-R6-Q150** in **Fluid Dynamics / Statistical Physics (Kinetic Theory, Thermal Lattice Boltzmann Method)**.

---

## Problem Summary

Choose a single fixed **$O_h$-symmetric** on-lattice discrete velocity set $S \subset \mathbb{Z}^3 \cap [-6, 6]^3$ (radius $R \le 6$, out of 84 canonical cubic shells) with total velocity count
$$Q = |S| = \sum_{s \in \mathcal{S}} |O_h(s)| \le 150$$
to **maximize the continuous thermal stability ratio**
$$\rho(S) = \frac{T_{\max}}{T_{\min}}$$
over all connected temperature intervals $[T_{\min}, T_{\max}] \subset (0, \infty)$ such that for **every** $T \in [T_{\min}, T_{\max}]$ there exist non-negative weights $w_s(T) \ge 0$ satisfying all **11 independent even $O_h$-invariant 3D Gaussian moment equations up to degree 8** (9th-order Gauss–Hermite quadrature — exact 3D Navier–Stokes–Fourier hydrodynamics).

### Exact Mathematical Structure & Bounds

1. **Search space:** $5{,}575{,}603{,}718 \approx 5.58 \times 10^9$ feasible $O_h$ shell subsets ($\ge 11$ shells, $Q \le 150$).
2. **Universal $\mathbb{Z}^3$ lower bound on $T_{\min}$:** Since $P(x) = x^2(x^2-1)(x^2-4)(x^2-9) \ge 0$ for all $x \in \mathbb{Z}$, every positive 9th-order integer quadrature on all of $\mathbb{Z}^3$ (even $R = \infty$) satisfies
   $$105 T^4 - 210 T^3 + 147 T^2 - 36 T \ge 0 \implies T \ge T^* = 0.6979533220196872\dots$$
3. **Off-diagonal shell necessity:** On all 19 small shells of size $\le 12$ (`(0,0,0)`, `(0,0,k)`, `(0,k,k)`, `(k,k,k)`), $c_x^6 c_y^2 = c_x^4 c_y^4$ identically, whereas the 3D Gaussian requires $15 T^4 \ne 9 T^4$. Hence every valid set must include at least one 24- or 48-velocity off-diagonal shell.
4. **Full-lattice upper bound ($R = 6$, all 84 shells, $Q = 2197$):** $T \in [0.6979533220,\; 4.3350135591] \implies \rho_{\text{full}} = \mathbf{6.211037}$.

---

## Exact Zero-Floating-Point Verification (`check.py`)

`check.py` uses **only Python's standard library (`fractions.Fraction`)** — zero third-party packages and zero floating-point arithmetic in the validity proof:
- A submission provides `shells`, `bases` ($K$ invertible 11-shell sub-bases), and `breakpoints` ($t_0 < t_1 < \dots < t_K$, each either an exact rational `"p/q"` or an exact isolated algebraic root of a basis weight polynomial).
- On every segment $[t_r, t_{r+1}]$, `check.py` solves $B_r \mathbf{w}^{(r)}(T) = \boldsymbol{\mu}(T)$ **exactly over $\mathbb{Q}[T]$** and uses **square-free decomposition + Sturm's theorem** to prove mathematically that $w_j^{(r)}(T) \ge 0$ for **every real number** $T \in [t_r, t_{r+1}]$.

```bash
python check.py --selftest              # 26 deterministic self-tests (~0.9 s)
python check.py example_submission.json # Spiller & Duenweg (2020) Q=113 (0.06 s)
python check.py record_submission.json  # Current certified record (0.24 s)
python compare.py                       # Reproduces benchmark comparison table
```

---

## Benchmark Table (All Sturm-Certified by `check.py`)

| Model | $Q$ | Shells | Max $R$ | Segments $K$ | $T_{\min}$ | $T_{\max}$ | Certified Ratio $\rho$ | Verify Time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Spiller & Dünweg (2020) Tab. II *(published)* | 113 | 11 | 4 | 1 | `0.697953` | `0.947075` | **`1.35693102`** | 0.04 s |
| Compact 11-shell (`Q=113, R=6, K=1`) | 113 | 11 | 6 | 1 | `0.697953` | `0.952776` | **`1.36509929`** | 0.03 s |
| Best Single-Basis (`K=1, Q=137, R=4`) | 137 | 11 | 4 | 1 | `0.998331` | `1.828208` | **`1.83126420`** | 0.04 s |
| Best $R \le 5$ Multi-Basis (`Q=149, K=7`) | 149 | 13 | 5 | 7 | `0.703377` | `1.998584` | **`2.84141345`** | 0.33 s |
| **Current Certified Record (`record_submission.json`)** | **147** | **13** | **6** | **5** | **`1.005786`** | **`3.515875`** | **`3.49565008`** | **0.25 s** |
| Full-Lattice Upper Bound (`R=6`, all 84 shells) | 2197 | 84 | 6 | — | `0.697953` | `4.335014` | **`6.211037`** | — |

---

## Repository Layout

- `check.py` — Exact rational + Sturm-sequence verifier + 26 self-tests (`--selftest`)
- `example_submission.json` — Published Spiller & Dünweg (2020, Tab. II) `Q=113` certificate
- `record_submission.json` — Current certified baseline record (`3.49565008`, `Q=147`, 13 shells, `R=6`, `K=5`)
- `record_verdict.json` — Exact JSON verdict output of `check.py record_submission.json`
- `compare.py`, `comparison.json` & `comparison.md` — Reproducible verification table across all benchmark models
- `LITERATURE_CHECK_2020_2026.md` — Audited 2020–2026 citation & arXiv literature check
- `issue_draft_lbm_r6_q150.md` — Complete local `[New problem]` issue draft following `join.txt` & `#260` style (not posted)
- `search/` — Baseline search scripts (`search_baseline.py`, `polish_r6.py`, `guided_search.py`, `sa_r6.py`, `deep_r6_search.py`, `baseline_results.json`)
- `log.md` — Chronological research & verification work log
