# Benchmark Comparison — LBM-D3-M9-R6-Q150

Generated from `compare.py` (`comparison.json`) using `check.py` (exact `fractions.Fraction` + isolating-interval Sturm-sequence proof; zero floating-point arithmetic in verification or scoring). Scores are exact 8-decimal floors $\lfloor 10^8 (t_K/t_0) \rfloor / 10^8$.

| Model | $Q$ | Shells | Max $R$ | Segments $K$ | $T_{\min}$ | $T_{\max}$ | Certified Enclosure $[\rho_{\text{lo}}, \rho_{\text{hi}}]$ | Exact 8-dp Floor Score | `check.py` Time | Notes |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| Spiller & Duenweg (2020) Tab. II | 113 | 11 | 4 | 1 | `0.697953` | `0.947074` | `[1.3569310188, 1.3569310189]` | 1.35693101 | 0.0382 s | Published 11-shell R=4 model (Phys. Rev. E 101, 043310) |
| Compact 11-shell (Q=113, R=6, K=1) | 113 | 11 | 6 | 1 | `0.697953` | `0.952775` | `[1.3650992901, 1.3650992902]` | 1.36509929 | 0.0316 s | Single-basis 11-shell upgrade with (0,0,6) |
| Best Single-Basis K=1 (Q=137, R=4) | 137 | 11 | 4 | 1 | `0.998330` | `1.828207` | `[1.8312642038, 1.8312642039]` | 1.83126420 | 0.0412 s | Best single global degree-4 polynomial found |
| Best R<=5 Multi-Basis (Q=149, K=7) | 149 | 13 | 5 | 7 | `0.703376` | `1.998583` | `[2.8414134455, 2.8414134456]` | 2.84141344 | 0.2564 s | Piecewise-basis Caratheodory certificate within R<=5 |
| **Current Certified Record (R<=6, Q<=150)** | **147** | **13** | **6** | **5** | **`1.005785`** | **`3.515875`** | `[3.4956500778, 3.4956500779]` | **3.49565007** | **0.1481 s** | Best exact Sturm-certified piecewise-basis model |
| *Infeasible reference:* full $R=6$ lattice | 2,197 | 84 | 6 | — | *`0.697953`* | *`4.335014`* | — | *6.211037* | — | Scaled LP full-lattice upper bound |
