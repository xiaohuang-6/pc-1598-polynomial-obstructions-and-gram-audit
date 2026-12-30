# PC-1598 Partial Result: Polynomial-Integral Obstructions, Perturbative/Gram/Symplectic Verification of #8717, and Finite-Shell Hopf Rigidity

Reproducible companion repository for OpenRSI Physics Commons problem **PC-1598** (`PC-001598`): *Classification of space-time periodic potentials yielding total integrability at high momentum*.

## Honest Scope & Prior Work

Accepted community submission **[#8717](https://github.com/OpenRSI-Foundation/physics-commons/issues/8717)** (`bochencs`, 2026-12-26, AI-checked, expert review pending) answered the traveling-wave uniqueness question negatively by proving via a $C^\infty$ Nash–Moser iteration that for sufficiently small $\epsilon \ne 0$, there exists a smooth zero-spatial-mean potential $V(x,t)$ on $\mathbb{T}^2$ with $\widehat{V}(1,0) = \widehat{V}(1,1) = \epsilon/2$ whose time-one map is foliated by invariant graphs on $\{|p| > 3\}$.

This repository presents a **partial result** building explicitly on **#8717** without repeating its existence proof or claiming known theorems as new:

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Every smooth periodic potential admitting a non-constant polynomial-in-$p$ first integral is totally integrable at infinity on an explicit certified region $\{|p| > R_*\}$. Conversely, no formal power-series potential $V = \sum_{d \ge 1}\epsilon^d V_d$ with $\widehat{V}_d(0,l)=0$, non-collinear trigonometric-polynomial $V_1$, and $\mathrm{supp}(\widehat{V}_d) \subseteq d\,\mathrm{conv}(\mathrm{supp}(\widehat{V}_1))$ (covering both $V = \epsilon V_1$ and #8717's perturbative family) admits **any** non-constant formal power-series polynomial-in-$p$ integral of **any** finite degree $N \ge 1$.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`, `data/coeff_v7.json`):** Exact rational perturbative solution of #8717's Hamilton–Jacobi equation through order $M = 7$ (max 80-dps `flint.arb` residual `2.814e-76`, identically zero in $\mathbb{Q}$), reproducing $\widehat{V}_3(1,2) = -1/32$ and discovering the forced resonant modes at $O(\epsilon^5)$ (`55/73728` on $|p|=3$), $O(\epsilon^6)$ (`91/147456` at $(2,4)$), and $O(\epsilon^7)$ (`-65221/1170505728` at $p=+2$ and `-72809/1415577600` at $p=-4$, strictly inside $\{|p|>3\}$).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Quantitative verification of #8717's untested Gram-matrix estimates ($B_0(0.10) = 0.077962$, $\epsilon_{\mathrm{crit}}(B_0=0.5) = 0.489677$ on $\mathcal{J}_{10}$ with $\epsilon_{b=0.5} = 0.675005$, spectral quadrature convergence `7.089e-16`), high-$|k|$ uniformity up to $k=30$ while $\|\psi_\nu - e^{2\pi i\nu\cdot z}\|_{L^2}$ grows to `1.629`, inward smoothing-kernel moment matrices, and minimal valid Nash–Moser exponent tuples (`J = 216` at $d=16$, `J = 168` at $d=12$ vs #8717's `J = 1800`).
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `cpp/symplectic_check.cpp`, `data/results_t4.json`, `data/cpp_results.json`):** Zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror -ffp-contract=off`) 6th-order Yoshida symplectic integrator cross-checked against 4th-order implicit Gauss–Legendre (`symplectic_det_err = 1.776e-15`, `yoshida6_vs_gl4 = 5.684e-12`, independent Gram-matrix match `2.220e-16`). Demonstrates $p=-2$ residue reduction by `679,400x` at $M=7$, bare $p=-2$ action splitting $\Delta S/\epsilon^3 = 0.12485$ vs `0.125`, bare Jacobi conjugate time $T_*$ matching $2\epsilon^{-3/2}$ to `0.41%`–`1.81%` (eliminated on $(0, 120]$ for $M \ge 3$), and the $(2,4)$ second-harmonic signature at $M=5, 7$.
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Finite-shell generalization of Bialy's Hopf-rigidity theorem (`arXiv:1505.07971`, Theorems 1.1 and 4.1) for $n = 3, 4, 5, 6$ via exact Dirichlet Sturm–Liouville / Bessel eigenvalues in 80-dps `mpmath.quad` (error `< 1.03e-74`), plus exact verification that $B \equiv 0$ at $n = 2$.
6. **Dynamic primary-source audit (`scripts/audit_literature.py`, `data/audit_report.json`):** `10` `checked_by_calculation` entries (`7` dynamically flagged, zero hardcoded `verified`/`confirmed` booleans), catching the missing minus sign printed in `arXiv:1505.07971v1` p. 7 Eq. (12).

Full classification of smooth totally integrable potentials at infinity, non-polynomially integrable systems that fail total integrability at infinity, and the $n=2$ Hopf-rigidity question remain strictly **open**.

## Repository Layout

- `proof.md` — Self-contained proofs, tables, and audit summary.
- `log.md` — Chronological research and bug-catch notes.
- `verify.sh` — Full deterministic replay verifier (refuses `-O`/`PYTHONOPTIMIZE=1` with exit `2`).
- `scripts/` — Python 3.13 theorem, audit, manifest, hygiene, and 35-test adversarial tamper scripts.
- `cpp/symplectic_check.cpp` — Zero-dependency ISO C++17 symplectic integrator, Jacobi conjugate-point finder, and Gram cross-check.
- `data/` — Canonical sorted JSON outputs (`results_t1.json`–`results_t5.json`, `coeff_v7.json`, `cpp_results.json`, `audit_report.json`).
- `manifest.json` — SHA-256 and byte-length manifest covering all tracked files except `manifest.json`.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `LICENSE` — Apache-2.0 for code; CC BY 4.0 for text and generated data.

## Reproducing

Requirements: Python 3.13 with `sympy 1.14.0`, `python-flint 0.9.0`, `mpmath 1.4.1`, `numpy 2.5.4`, and `g++` supporting `-std=c++17`.

```bash
./verify.sh
```

`./verify.sh` runs T1–T5 (compiling `cpp/symplectic_check.cpp` into a temporary directory with `-std=c++17 -O2 -Wall -Wextra -Werror -ffp-contract=off`), runs the dynamic audit, diffs the regenerated `data/` byte-for-byte against the committed `data/`, verifies `manifest.json`, executes the `35/35` adversarial tamper suite, and asserts `PYC_COUNT=0` and `LEAK_HITS=0`.

No PDFs, `.tex` sources, or third-party problem files are redistributed.
