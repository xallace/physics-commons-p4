# Work Log — LBM-D3-M9-R6-Q150

## 2026-12-06 — Scoping, Mathematical Checks, Verifier & Baseline Search

### 1. Literature & Exact Feasibility Scoping
- Checked OpenRSI Physics Commons catalog (1,915 Founding + 105 own problems + open GitHub issues): zero overlap with LBM on-lattice Gauss–Hermite quadratures or thermal range optimization.
- Inspected arXiv TeX sources directly:
  - D. Spiller & B. Dünweg (2020), *Phys. Rev. E* 101, 043310 (`arXiv:2004.03509`): Table II reports a 113-speed $R=4$ model isotropic up to tensor rank 8 (9th-order quadrature) with positive weights on $c_s^2 \in [0.6979533, 0.9470745]$ ($\rho = 1.35693102$).
  - X. Shan (2016), *J. Comput. Sci.* 17, 475–481: $E_{3,103}^9$ on $R=3$ at $T^* = 0.6979533220\dots$.
  - N. Frapolli, S. S. Chikatamarla & I. V. Karlin (2014), *Phys. Rev. E* 90, 043306: verified via LP that their `D3Q125` ($\{0,\pm 1,\pm 3\}^3$) satisfies degree-4 moments ($T \in [0.362, 2.984]$) but is infeasible at degree 6 and degree 8.
- Proved exact universal lower bound on all of $\mathbb{Z}^3$: $P(x)=x^2(x^2-1)(x^2-4)(x^2-9) \ge 0$ on $\mathbb{Z} \implies T_{\min} \ge T^* = 0.6979533220196872\dots$ (unique real root of $35T^3 - 70T^2 + 49T - 12 = 0$).
- Proved via scaled MILP that $E_{3,103}^9$ (`Q=103`) is already the exact global minimum on $R=3$ under both $O_h$ and $T_h$ symmetry — ruling out naive $Q$-minimization on $R=3$.
- Computed exact DP combinatorial subset counts for $O_h$ shells ($\ge 11$ shells):
  - $R=4, Q\le 125$: $129{,}666$ (too small)
  - $R=5, Q\le 150$: $232{,}607{,}080$
  - **$R=6, Q\le 150$: $5{,}575{,}603{,}718$** (selected instance `LBM-D3-M9-R6-Q150`)
- Computed strictly scaled full-lattice upper bounds at degree 9 ($M=8$):
  - $R=4$ ($Q=729$): $[0.6979533220, 1.9110348061]$, ratio `2.738055`
  - $R=5$ ($Q=1331$): $[0.6979533220, 2.8813110617]$, ratio `4.128229`
  - $R=6$ ($Q=2197$): $[0.6979533220, 4.3350135591]$, ratio `6.211037`
- Red-team checks:
  1. Union of $T_{\min}$ and $T_{\max}$ bases: on $R=5$ costs `Q=265` and disconnects in the middle (20/50 feasible); on $R=6$ costs `Q=213` and disconnects completely (2/50 feasible).
  2. All 19 small shells of size $\le 12$ in $R=6$ (`Q=157`): every subset with $Q\le 150$ is strictly infeasible because $c_x^6 c_y^2 = c_x^4 c_y^4$ identically on all 19 small shells while Gaussian requires $15 T^4 \ne 9 T^4$.

### 2. Exact Zero-Floating-Point Verifier (`check.py`)
- Built pure-stdlib `check.py` using `fractions.Fraction`, exact Gauss–Jordan inversion over $\mathbb{Q}[T]$, square-free odd-multiplicity decomposition, exact isolated real-algebraic breakpoints, and Sturm's theorem.
- Passed all **26/26 self-tests** in **0.90 s** (including Spiller & Dünweg `Q=113` exact algebraic verification, exact 2-segment irrational simplex-pivot handoff, interior tangent zero $(T-1)^2$ acceptance, $-10^{-30}$ micro-dip rejection, and all malformed/overflow/singular rejections).

### 3. Baseline Search Runs
- `search/search_baseline.py` (558 s, 180 multi-T LP seeds + 18 restarts parametric simplex walk + add/drop/swap):
  - `best_single_basis_K1`: certified **`1.83126420`** (`[0.998331, 1.828208]`, `Q=137`, 11 shells, `R=4`, `K=1`).
  - `best_R5_Q150`: certified **`2.84141345`** (`[0.703377, 1.998584]`, `Q=149`, 13 shells, `R=5`, `K=7`).
  - Uncertified walk sighting on `R=6`: `3.126159` (`[0.697952, 2.181910]`, `Q=145`, 13 shells, `K=12`) — failed the first-pass certificate converter due to tight pivot spacing (proving even higher basins exist beyond `2.8414`).
- `search/polish_r6.py` (49 s, robust exact-Sturm polisher):
  - Compressed `best_R5_Q150` from `K=7` to **`K=4`** exact algebraic segments at identical certified ratio **`2.8414134455`** (`Q=149`, 13 shells); confirmed 1-swap local optimum.
  - Polished `K=1` seed from `1.8313` to certified `2.38227001` (`Q=149`, 13 shells, `K=8`).
- `search/guided_search.py` (25 s, 620 small-shell + 1..3×24-shell samples): only 1/620 exceeded `1.5`, confirming extreme sparsity of wide-interval sets.
- `search/sa_r6.py` (35 s, 3 SA restarts with 1-swap, 2-for-2 swap, 1->2, 2->1): did not escape the `2.84141345` basin within 35 s.
- Pinned `RECORD_RATIO = 2.84141345` in `check.py`, verified `check.py --selftest` (26/26 PASS), `check.py record_submission.json` (0.24 s, `valid: true`), and `compare.py` (`comparison.json`).

### 4. Fine Literature Audit (2020–2026) & Joint Multi-T LP Deep `R=6` Breakthrough
- Completed direct 2020–2026 forward-citation & arXiv audit (`LITERATURE_CHECK_2020_2026.md`): checked all 5 citations of Spiller & Dünweg (2020), 42 recent citations of Shan (2016), and directly read 2024–2026 abstracts (`arXiv:2610.35134`, `arXiv:2609.16361`, `arXiv:2512.16230`, `DOI:10.1103/PhysRevE.110.065304`, `DOI:10.1063/5.0304382`). Confirmed no published 2020–2026 work exceeds Spiller & Dünweg (2020, Tab. II, `Q=113, rho=1.35693102`) for 3D on-lattice 9th-order continuous thermal range.
- Built `search/deep_r6_search.py` using **Joint Shared-Support Multi-Temperature LP** ($y^{(k)}_j \le u_j$ simultaneously across 3–4 temperatures) + exact Sturm polishing:
  - Phase 1 discovered 41 strong multi-temperature seeds (top walk `3.4640` at `Q=147`, 15 shells, `R=6`).
  - Seed #3 (`2.88575088`, `Q=145`, `K=3`) polished via 1-swap to a **new 100 % exact Sturm-certified record**:
    - **`rho = 3.4956500779`** (`[1.0057858442, 3.5158753648]`, **`Q = 147`**, 13 shells, `R = 6`, `K = 5` exact algebraic segments, verified in `0.25 s`).
    - Shells: `(0,0,0), (0,0,1), (0,0,2), (0,0,5), (0,2,2), (0,2,4), (0,4,4), (1,1,1), (1,1,3), (2,2,2), (2,2,6), (3,3,3), (6,6,6)` — cleanly spanning three speed octaves with three off-diagonal 24-shells `(1,1,3), (0,2,4), (2,2,6)`.
- Updated `RECORD_RATIO = 3.49565008` in `check.py`, regenerated UTF-8 `record_verdict.json` and `comparison.json`, re-verified all **26/26 self-tests PASS**.

### 5. Public Release (with Walter's explicit confirmation)
- Published clean 17-file repository `https://github.com/xallace/physics-commons-p4` at pinned commit `388c3664114f4d9ce0ff3c1e263773cfff497834` (staged outside Google Drive; zero secrets/private paths).
- Posted `[New problem]` issue `https://github.com/OpenRSI-Foundation/physics-commons/issues/286` (exact byte match to `issue_body_posted.md`, 20,734 chars).

## 2026-12-07 — Revision 1 Fixes (Addressing Physics Commons #286 Intake Review `comment-7466028020`)

1. **Exact isolating-interval interior root counting (`check.py`):** Fixed a soundness bug in `poly_nonnegative_on_exact_interval` where dividing out `gcd(h, alpha.poly)` or `gcd(h, beta.poly)` removed Galois conjugates of an algebraic endpoint inside `(alpha, beta)`. Replaced with isolating-interval root counting: refine `alpha` (and `beta`) until `h` has 1 root in `[alpha.lo, alpha.hi]` when `h(alpha) == 0` (else 0), then count roots of `h` in `(alpha.hi, beta.lo)` directly via `count_real_roots_open_rational`. Added conjugate-root unit tests plus forward and backward 145-velocity conjugate-root exploit regression tests (verified that the original `check.py` falsely accepted the `Q=145` forward exploit with `w_[0,1,1](0.94) = -5.78e-3 < 0`, while the fixed `check.py` rejects both).
2. **Exact rational ratio bounds, outward decimal rounding, and exact 8-decimal floor scoring (`check.py`):** Removed all `float()` and `round()` calls from `verify_submission`. Preserved exact rational bounds (`certified_ratio_lo_exact`, `certified_ratio_hi_exact`), added strictly outward-rounded 10-decimal display bounds (`certified_ratio_lo`, `certified_ratio_hi`, `T_min_lo`, `T_min_hi`, `T_max_lo`, `T_max_hi`), and implemented exact 8-decimal floor scoring `score_units = floor(10^8 * (t_K / t_0))` via `exact_ratio_floor_units` using exact algebraic trichotomy (`ExactReal.compare_to` + `ExactReal.scale_positive`) at `10^-8` grid boundaries. Pinned exact `RECORD_SCORE_UNITS = 349565007` (`"3.49565007"`) and `RECORD_CUTOFF_UNITS = 349575007` (`"3.49575007"`), with tie at cutoff accepted (`score_units >= RECORD_CUTOFF_UNITS`).
3. **Unified optimization domain & rank-appropriate certificates (`check.py`, statement, README):** Unified the optimization domain across problem statement, contribution criteria, and `check.py` to all non-empty budget-admissible $O_h$ shell subsets $\mathcal{S} \subseteq \mathcal{C}_6$ with $Q(S) \le 150$. Generalized `solve_basis_polynomials` and `verify_submission` to accept full-column-rank bases of any size $1 \le |B_r| \le 11$ solving all 11 moment equations $M_{B_r} \mathbf{w}^{(r)}(T) \equiv \boldsymbol{\mu}(T)$ identically over $\mathbb{Q}[T]$ (complete for any rank $r \in \{5,\dots,11\}$ by Carathéodory's theorem on $\operatorname{col}(M_S)$), with rank-5 exact acceptance and rank-4/rank-10 inconsistent rejection self-tests.
4. **Budget-admissible subset count & 64-segment format cap:** Recomputed exact DP counts for all non-empty budget-admissible $O_h$ shell subsets in $[-6, 6]^3$ with $Q(S) \le 150$: `18,103,066,527` total (`18,101,107,997` with $|\mathcal{S}| \ge 5$, `5,575,603,718` with $|\mathcal{S}| \ge 11$). Explicitly documented `MAX_SEGMENTS = 64` as a JSON certificate format cap (not a proved universal bound).
5. **Re-verification:** `python check.py --selftest` passes **39/39** tests; `record_submission.json` (`score = 3.49565007`, `[3.4956500778, 3.4956500779]`, `0.21 s`), `example_submission.json` (`score = 1.35693101`, `[1.3569310188, 1.3569310189]`), and all 5 benchmarks in `compare.py` pass cleanly.
