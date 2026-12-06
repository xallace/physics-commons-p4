# Benchmark Comparison — LBM-D3-M9-R6-Q150

Generated from `compare.py` (`comparison.json`) using `check.py` (exact `fractions.Fraction` + Sturm-sequence proof; zero floating-point arithmetic in verification).

| Model | $Q$ | Shells | Max $R$ | Segments $K$ | $T_{\min}$ | $T_{\max}$ | Certified Ratio $\rho$ | `check.py` Time | Notes |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| Spiller & Dünweg (2020) Tab. II | 113 | 11 | 4 | 1 | `0.697953` | `0.947075` | **1.35693102** | 0.0354 s | Published 11-shell $R=4$ model (*Phys. Rev. E* 101, 043310) |
| Compact 11-shell (`Q=113, R=6, K=1`) | 113 | 11 | 6 | 1 | `0.697953` | `0.952776` | **1.36509929** | 0.0324 s | Single-basis 11-shell upgrade with `(0,0,6)` |
| Best Single-Basis `K=1` (`Q=137, R=4`) | 137 | 11 | 4 | 1 | `0.998331` | `1.828208` | **1.83126420** | 0.0377 s | Best single global degree-4 polynomial found |
| Best $R \le 5$ Multi-Basis (`Q=149, K=7`) | 149 | 13 | 5 | 7 | `0.703377` | `1.998584` | **2.84141345** | 0.3274 s | Piecewise-basis Carathéodory certificate within $R \le 5$ |
| **Current Certified Record (`R<=6, Q<=150`)** | **147** | **13** | **6** | **5** | **`1.005786`** | **`3.515875`** | **3.49565008** | **0.2485 s** | Best exact Sturm-certified piecewise-basis model |
| *Infeasible reference:* full $R=6$ lattice | 2,197 | 84 | 6 | — | *`0.697953`* | *`4.335014`* | *6.211037* | — | Scaled LP full-lattice upper bound |
