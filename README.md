# LBM-D3-M9-R6-Q150 — Maximum Thermal Stability Ratio of Compact 3D On-Lattice 9th-Order Gauss–Hermite Velocity Sets

Reference materials, benchmark comparison, baseline search scripts, and exact zero-floating-point verifier (`check.py`) for the OpenRSI Physics Commons problem proposal **LBM-D3-M9-R6-Q150** in **Fluid Dynamics / Statistical Physics (Kinetic Theory, Thermal Lattice Boltzmann Method)**.

---

## Problem Summary

Choose a single fixed, non-empty **$O_h$-symmetric** on-lattice discrete velocity set $S = \bigcup_{s \in \mathcal{S}} O_h(s) \subset \mathbb{Z}^3 \cap [-6, 6]^3$ (radius $R \le 6$, out of 84 canonical cubic shells) satisfying the velocity budget
$$Q(S) = |S| = \sum_{s \in \mathcal{S}} |O_h(s)| \le 150$$
to **maximize the continuous thermal stability ratio**
$$\rho(S) = \sup \left\{ \frac{T_{\max}}{T_{\min}} : [T_{\min}, T_{\max}] \subseteq \mathcal{F}(S),\; 0 < T_{\min} \le T_{\max} \right\}$$
over all connected closed temperature intervals $[T_{\min}, T_{\max}] \subset (0, \infty)$ such that for **every** $T \in [T_{\min}, T_{\max}]$ there exist non-negative weights $w_s(T) \ge 0$ satisfying all **11 independent even $O_h$-invariant 3D Gaussian moment equations up to degree 8** (9th-order Gauss–Hermite quadrature — exact 3D Navier–Stokes–Fourier hydrodynamics).

### Exact Mathematical Structure & Bounds

1. **Optimization domain (unified across statement, criteria, and `check.py`):** All **$18{,}103{,}066{,}527 \approx 1.81 \times 10^{10}$** non-empty **budget-admissible** $O_h$ shell subsets $\mathcal{S} \subseteq \mathcal{C}_6$ with $Q(S) \le 150$ (of which $18{,}101{,}107{,}997$ have $|\mathcal{S}| \ge 5$, necessary for any non-degenerate interval since $\dim \operatorname{span}\{\boldsymbol{\mu}(T)\} = 5$, and $5{,}575{,}603{,}718$ have $|\mathcal{S}| \ge 11$).
2. **Universal $\mathbb{Z}^3$ lower bound on $T_{\min}$:** Since $P(x) = x^2(x^2-1)(x^2-4)(x^2-9) \ge 0$ for all $x \in \mathbb{Z}$, every positive 9th-order integer quadrature on all of $\mathbb{Z}^3$ (even $R = \infty$) satisfies
   $$105 T^4 - 210 T^3 + 147 T^2 - 36 T \ge 0 \implies T \ge T^* = 0.6979533220196872\dots$$
3. **Off-diagonal shell necessity:** On all 19 small shells of size $\le 12$ (`(0,0,0)`, `(0,0,k)`, `(0,k,k)`, `(k,k,k)`), $c_x^6 c_y^2 = c_x^4 c_y^4$ identically, whereas the 3D Gaussian requires $15 T^4 \ne 9 T^4$. Hence every moment-feasible set must include at least one 24- or 48-velocity off-diagonal shell.
4. **Full-lattice upper bound ($R = 6$, all 84 shells, $Q = 2197$):** $T \in [0.6979533220,\; 4.3350135591] \implies \rho_{\text{full}} = \mathbf{6.211037}$.

---

## Exact Zero-Floating-Point Verification & Scoring (`check.py`)

`check.py` uses **only Python's standard library (`fractions.Fraction`)** — zero third-party packages and **zero floating-point arithmetic** anywhere in verification, interval enclosing, or scoring:

- **Rank-appropriate Carathéodory certificates:** For any budget-admissible $\mathcal{S}$ with $Q(S) \le 150$ and $\operatorname{rank}(M_S) = r \in \{5, \dots, 11\}$, a submission provides `shells`, `bases` ($K$ full-column-rank bases $B_r \subseteq \mathcal{S}$ of size $1 \le |B_r| \le 11$, necessarily $5 \le |B_r| \le 11$), and `breakpoints` ($0 < t_0 < t_1 < \dots < t_K$, each an exact rational `"p/q"` or exact isolated real-algebraic root).
- **Certificate format limit:** `MAX_SEGMENTS = 64` is an implementation/JSON format cap in `check.py`, not a proved universal upper bound on the minimum number of Carathéodory segments.
- **Exact isolating-interval Sturm non-negativity:** On each segment $[t_r, t_{r+1}]$, `check.py` solves the $11 \times |B_r|$ moment system $M_{B_r} \mathbf{w}^{(r)}(T) = \boldsymbol{\mu}(T)$ exactly over $\mathbb{Q}[T]$ (verifying full column rank and exact vanishing of all $11 - |B_r|$ consistency rows), computes the square-free odd-multiplicity part $h$ of each weight polynomial, and counts interior sign-changing roots in $(t_r, t_{r+1})$ directly via the isolating intervals of $t_r$ and $t_{r+1}$—so **only** roots equal to the actual segment endpoints $t_r, t_{r+1}$ are excluded (never Galois conjugates of $t_r$ or $t_{r+1}$).
- **Exact rational bounds & outward decimal rounding:** `check.py` reports exact rational strings `certified_ratio_lo_exact` and `certified_ratio_hi_exact`, plus strictly outward-rounded 10-decimal display bounds (`certified_ratio_lo` floored, `certified_ratio_hi` ceiled via exact integer division).
- **Exact 8-decimal scoring rule & tie handling:**
  - `score_units = floor(10^8 * (t_K / t_0))`, `score = score_units / 10^8` (computed exactly via rational/algebraic comparison with zero rounding ambiguity). An exact grid tie $t_K/t_0 = m \cdot 10^{-8}$ scores $m \cdot 10^{-8}$; anything strictly below $m \cdot 10^{-8}$ floors to at most $(m-1) \cdot 10^{-8}$.
  - A submission beats the current record (`3.49565007`) iff `score_units >= 349575007` (`score >= 3.49575007`, exact $10^{-4}$ margin; ties at `3.49575007` are accepted).

```bash
python check.py --selftest              # 39 deterministic self-tests (~1.0 s)
python check.py example_submission.json # Spiller & Duenweg (2020) Q=113 (0.04 s)
python check.py record_submission.json  # Current certified record (0.21 s)
python compare.py                       # Reproduces benchmark comparison table
```

---

## Benchmark Table (All Sturm-Certified by `check.py`)

| Model | $Q$ | Shells | Max $R$ | Segments $K$ | $T_{\min}$ | $T_{\max}$ | Outward 10-dp Enclosure | Exact 8-dp Floor Score | Verify Time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Spiller & Dünweg (2020) Tab. II *(published)* | 113 | 11 | 4 | 1 | `0.697953` | `0.947075` | `[1.3569310188, 1.3569310189]` | **`1.35693101`** | 0.04 s |
| Compact 11-shell (`Q=113, R=6, K=1`) | 113 | 11 | 6 | 1 | `0.697953` | `0.952776` | `[1.3650992901, 1.3650992902]` | **`1.36509929`** | 0.03 s |
| Best Single-Basis (`K=1, Q=137, R=4`) | 137 | 11 | 4 | 1 | `0.998331` | `1.828208` | `[1.8312642038, 1.8312642039]` | **`1.83126420`** | 0.03 s |
| Best $R \le 5$ Multi-Basis (`Q=149, K=7`) | 149 | 13 | 5 | 7 | `0.703377` | `1.998584` | `[2.8414134455, 2.8414134456]` | **`2.84141344`** | 0.29 s |
| **Current Certified Record (`record_submission.json`)** | **147** | **13** | **6** | **5** | **`1.005786`** | **`3.515875`** | **`[3.4956500778, 3.4956500779]`** | **`3.49565007`** | **0.21 s** |
| Full-Lattice Upper Bound (`R=6`, all 84 shells) | 2197 | 84 | 6 | — | `0.697953` | `4.335014` | — | **`6.211037`** | — |

---

## Repository Layout

- `check.py` — Exact rational + isolating-interval Sturm-sequence verifier + 39 self-tests (`--selftest`)
- `example_submission.json` — Published Spiller & Dünweg (2020, Tab. II) `Q=113` certificate
- `record_submission.json` — Current certified baseline record (`score = 3.49565007`, `Q=147`, 13 shells, `R=6`, `K=5`)
- `record_verdict.json` — Exact JSON verdict output of `check.py record_submission.json`
- `compare.py`, `comparison.json` & `comparison.md` — Reproducible verification table across all benchmark models
- `LITERATURE_CHECK_2020_2026.md` — Audited 2020–2026 citation & arXiv literature check
- `search/` — Baseline search scripts (`search_baseline.py`, `polish_r6.py`, `guided_search.py`, `sa_r6.py`, `deep_r6_search.py`, `baseline_results.json`)
- `log.md` — Chronological research & verification work log
