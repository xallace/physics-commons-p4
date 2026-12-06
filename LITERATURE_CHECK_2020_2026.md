# Literature Audit (2020–2026): Continuous Thermal Range of 3D On-Lattice 9th-Order LBM Velocity Sets

**Audit date:** 2026-12-06  
**Scope:** Verify whether any published paper or preprint through late 2026 reports a compact ($Q \le 150$), $O_h$-symmetric 3D on-lattice velocity set ($\mathbf{c}_i \in \mathbb{Z}^3$) satisfying all 9th-order Gauss–Hermite / rank-8 isotropic moment equations with a continuous positive-weight temperature ratio $\rho = T_{\max}/T_{\min}$ exceeding **Spiller & Dünweg (2020, Table II, $Q = 113, R = 4, \rho = 1.35693102$)**.

---

## 1. Search Protocol

1. **Physics Commons catalog check (06.12.2026):** Inspected all 1,915 Founding Collection problems (`data/commons_founding.json`), all 105 OpenRSI own problems (`data/commons.json`), and recent GitHub issues on `OpenRSI-Foundation/physics-commons`. **Result:** Zero existing or proposed problems on LBM on-lattice Gauss–Hermite quadratures or thermal range optimization.
2. **Forward citation audit (Semantic Scholar Graph API, 2020–2026):**
   - Citations of D. Spiller & B. Dünweg (2020), `DOI:10.1103/PhysRevE.101.043310` (5/5 citing works inspected, 2021–2025).
   - Citations of X. Shan (2016), `DOI:10.1016/j.jocs.2016.03.002` (42 citing works from 2020–2026 scanned; top relevant 2024–2026 papers read directly).
   - Citations of H. Ye, Z. Gan & B. Kuang (2019), `arXiv:1903.11959`.
3. **arXiv targeted audit (2020–2026):** Queries combining `"lattice Boltzmann"`, `"velocity set"`, `"Gauss-Hermite"`, `"on-lattice"`, `"D3Q103/107/113/121/135"`, `"temperature"`, `"isotropy"`, and `"positive weights"`.

---

## 2. Core Historical Benchmarks (Directly Verified)

| Source | Model | Dim & Order | Radius $R$ | $Q$ | Continuous $[T_{\min}, T_{\max}]$ | Ratio $\rho$ | Notes (Verified Directly) |
|---|---|---|---|---:|---|---:|---|
| N. Frapolli, S. S. Chikatamarla & I. V. Karlin, *Phys. Rev. E* **90**, 043306 (2014) | `D3Q125` $\{0,\pm 1,\pm 3\}^3$ | 3D, **deg 4** *(not 9!)* | 3 | 125 | $[0.3622, 2.9840]$ (deg 4) | `8.24` (deg 4) | Verified via exact LP: **infeasible at deg 6 and deg 8**; does not satisfy 9th-order NSF isotropy without extra corrections. |
| X. Shan, *J. Comput. Sci.* **17**, 475–481 (2016), `10.1016/j.jocs.2016.03.002` | $E_{3,103}^9$ | 3D, **deg 9** (rank 8) | 3 | 103 | Single point $T^* = 0.6979533220$ | `1.0000` | Proven global $O_h$ & $T_h$ minimum $Q$ on $R=3$; isolated root of $35T^3-70T^2+49T-12=0$. |
| H. Ye, Z. Gan & B. Kuang, `arXiv:1903.11959` (2019) | pGHQ | 1D/2D | $\le 10$ | varies | — | — | Focuses on 1D/2D symmetric & asymmetric on-node lattices; no 3D degree-9 thermal-ratio record. |
| **D. Spiller & B. Dünweg, *Phys. Rev. E* **101**, 043310 (2020), `arXiv:2004.03509`** | **113-speed (Table II)** | **3D, deg 9 (rank 8)** | **4** | **113** | **$[0.69795332, 0.94707451]$** | **`1.35693102`** | **Strongest published explicit 3D on-lattice 9th-order continuous-interval benchmark** (exact algebraic verification via `check.py`). Also reports a rank-10 (deg 11) 221-speed model on $R=5$ with $\rho = 1.1672$. |
| D. Wilde, A. Krämer, M. Bedrunka, D. Reith & H. Foysi, *J. Comput. Sci.* **51**, 101355 (2021), `arXiv:2101.03982` | `D3Q45` *(off-lattice)* | 3D, deg 9 | off-lattice | 45 | — | — | Off-lattice Konyaev/Stroud cubature requiring semi-Lagrangian interpolation; compares against on-lattice `D3Q103`/`D3V107` and highlights stability limits of on-lattice sets. |

---

## 3. Audited 2021–2026 Follow-Up Literature (Directly Checked)

1. **S. A. Hosseini & I. V. Karlin (2023), `arXiv:2303.08163`** — *Entropic equilibrium for the lattice Boltzmann method: Hydrodynamics and numerical properties*: proves unconditional linear stability of entropic equilibria; does not optimize compact 3D 9th-order on-lattice shells for maximal $T_{\max}/T_{\min}$.
2. ***Phys. Rev. E* 110, 065304 (2024), `DOI:10.1103/PhysRevE.110.065304`** — *Lattice Boltzmann Shakhov kinetic models for variable Prandtl number on Cartesian lattices*: cites Spiller & Dünweg's semiautomatic framework for **2D** Cartesian lattices (25 and 37 speeds); no 3D degree-9 thermal-range optimization.
3. ***Phys. Fluids* (2024), `DOI:10.1063/5.0304382`** — *Lattice Boltzmann model for transonic flows*: decouples the physical-space lattice from the velocity-space lattice (81 velocities, isothermal generalization) rather than optimizing standard single-grid 3D 9th-order Gauss–Hermite shells.
4. **B. Shi, X. Yuan & Z. Chai (Dec 2025), `arXiv:2512.16230`** — *A unified MRT-LB framework for Navier–Stokes and nonlinear convection–diffusion equations and beyond*: constructs rectangular multispeed lattices up to `rD3Q53` for 3rd-order isothermal/convection–diffusion MRT; does not construct 9th-order 3D thermal NSF velocity sets.
5. **A. Kummerländer, F. Bukreev & M. J. Krause (Sep 2026), `arXiv:2609.16361`** — *A Gradient-Reconstruction Lattice Boltzmann Method for Compressible Navier–Stokes–Fourier Equations*: avoids large multispeed velocity sets via collision-time gradient reconstruction; explicitly confirms that classic on-lattice compressible LBM remains bottlenecked by stencil size and locality.
6. **X. Li, X. Shan & W. Duan (Oct 2026), `arXiv:2610.35134`** — *Theoretical progress on regularized lattice Boltzmann collision models on weakly incompressible and compressible thermal flows*: reviews regularized collision models and reiterates that stability at high Mach/thermal ranges on discrete lattices remains a central open challenge.

---

## 4. Audit Verdict

- **Strongest published explicit benchmark (through Dec 2026):** **Spiller & Dünweg (2020, Table II)**, 11-shell $O_h$ model (`Q = 113`, $R = 4$) with exact certified continuous ratio $\rho = \mathbf{1.35693102}$ (`[0.6979533220, 0.9470745124]`).
- **Openness confirmation:** No 2020–2026 publication solves or systematically optimizes the piecewise-feasible continuous thermal ratio $\rho(S) = T_{\max}/T_{\min}$ of compact 3D 9th-order on-lattice $O_h$ velocity sets ($R \le 6, Q \le 150$), nor proves tight upper bounds below the full-lattice ceiling $\rho_{\text{full}} = 6.211037$.
