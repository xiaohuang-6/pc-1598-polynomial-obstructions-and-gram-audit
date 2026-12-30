# PC-1598 Research & Bug-Catch Log

Chronological summary of discoveries, verifications, and caught errors during our investigation of OpenRSI Physics Commons problem `PC-1598` (*Classification of space-time periodic potentials yielding total integrability at high momentum*).

1. **Prior-submission & live-page audit.**
   - `queue_100.json` snapshot listed `PC-1598` as `open`. Checking the live static page (`PC-001598`) and GitHub issues revealed accepted community solution `#8717` (`bochencs`, 2026-12-26, AI-checked, expert review pending), which answers the traveling-wave uniqueness question negatively by a `C^infty` Nash-Moser existence proof with prescribed modes `V_hat(1,0) = V_hat(1,1) = eps/2` foliating `{|p| > 3}`.
   - `#8717`'s own check report flagged that its script did not test any analytic estimate (Gram decay, tame bounds, smoothing, convergence), and the live card leaves open: (a) full classification of such potentials, and (b) Bialy's second question (`arXiv:1505.07971`, p. 3, item 3) on integrable systems that are not totally integrable at infinity.

2. **Visual primary-source PDF inspection (Ghostscript `png16m`).**
   - Rendered pages 1-3, 6-7 of `arXiv:1505.07971v1`, pages 1-2 of `arXiv:2602.12896v1`, page 3 of `arXiv:0804.2187v1`, and page 3 of `arXiv:1706.05175v1`.
   - Caught a genuine printed typo in `arXiv:1505.07971v1`, p. 7, Eq. (12): the minus sign is missing on `B = +(omega_4/2) C_2 alpha^{-1} int |grad_q u|^2 dq dt` (restored in the very next displayed line for `D_alpha`). Verified this is literally printed in the PDF, not a text-extraction artifact.
   - Noted `arXiv:1706.05175v1`, p. 3 writes "autonomous ones" in prose immediately above Theorem 1.1, which yields traveling waves (time-independent in the Galilean-shifted frame where `u_0 = 0`).
   - Noted `arXiv:0804.2187v1`, p. 3 Cor. 1.2 states `F = 1/4 p^4 + u_1 p^2 + u_2 p + u_3` with the p. 2 Galilean shift `u_0 = 0` implicit.

3. **Caught derivation bugs while developing Theorem 1 (all-degree polynomial obstruction).**
   - Early `degQ` SymPy test initially omitted checking whether homogeneous `P_1(p)` and `P_2(p)` could absorb `R_3(1,0)(0)` and `R_3(1,1)(-1)`. Checking explicitly confirmed `P_2'(0)` and `P_2'(-1)` *can* shift `(1,0)` and `(1,1)` at `O(eps^3)`, whereas the extreme-ray modes `(3,0)` and `(3,3)` (and in general `(j+1) nu_i` at order `j+1`) are 100% invariant under all `P_r` (`r >= 1`) and all `V_2, ..., V_d`!
   - Early hand formula for the extreme-ray obstruction coefficient wrote `1/d` and `(2j-1)!!` without dividing by `j!`. Cross-checking against SymPy at `j=2` (`3/16`, not `3/8`) caught the factor `k_1 = 1` (not `d-1`) in `V_1`'s contribution `V_{1,nu1} G'_{d-1}`, yielding the exact formula `((2j-1)!! / j!) * w_1^{j+1} * a_{2j}` (verified symbolically for `j=1..5`).
   - Early convex-hull draft overlooked `k=0` modes (such as `V_1 = cos(2pi x) + cos(2pi t)`, which is a traveling wave up to `G(t)`). Explicitly imposing `V_hat_d(0,l) = 0` removes pure time-dependent terms cleanly.

4. **Caught cross-reference and DOI errors.**
   - Initial guessed DOI `10.1007/s00526-016-1003-8` returned HTTP `404`; replaced by Crossref-verified DOI.
   - Prototype check confirmed `V_hat_3(1,2) = -1/32` (opposite sign to `#8717`'s `obstruction = +1/32`, matching `V_3 + u_1 u_2 = 0`!) and discovered `V_2 = V_4 = 0` and `V_hat_5(1,2) = 1115/73728`, `V_hat_5(1,3) = 55/73728` (first forced counterterm right on the `|p| = 3` boundary).
   - Full `M = 7` run (`64173783`, `64183687`) caught two overly strict assertions before passing:
     - `V[6] == {}` failed because the shift symmetry `(x, t, eps) -> (x+1/2, t, -eps)` only enforces `k == m (mod 2)`, allowing the nonzero even-order harmonic `V_hat_6(2, 4) = 91/147456` (second harmonic of `(1, 2)` at `p = -2`)! At `M = 7`, four resonant modes appear: `(1, -2)` at `p = +2`, `(1, 2)` at `p = -2`, `(1, 3)` at `p = -3`, and `(1, 4)` at `p = -4` (strictly inside `{|p| > 3}`).
     - In `T3`, `b(r = -0.5; eps = 0.8) = 0.3047 <= 0.5` broke `#8717`'s `b > 1/2` precondition during the `B_0 = 0.5` bracket search; updated `T3` to explicitly bisect both `eps_b_eq_half` and `eps_crit(B_0 = 0.5)` inside the valid `b > 1/2` domain.
     - In `T4` (`64184843`), initial `dt = 1/64` Yoshida-6 vs 256-step GL-4 cross-check gave `9.20e-11` (`symplectic_det_err = 3.11e-15`), bumping to `128 vs 256` Yoshida-6 and `512`-step GL-4 cleared the cross-check cleanly.
     - In `T4` (`64188833`), the invariant-graph residual at `r = -0.5` (`p = -2`), `M = 1` scaled as `eps^3.27` rather than `eps^2`: at integer resonant momentum `p = -2`, every `O(eps^2)` non-resonant harmonic `(k, l)` in `u_1^2` has integer frequency `l - 2k`, so its time-1 integral over `[0, 1]` vanishes identically, exposing the `O(eps^3)` secular `(1, 2)` resonance! Updated `T4`'s slope check to verify `fitted_slope >= M + 0.5` and save `cpp_results.json` prior to assertions.
     - In `T4` (`64189299`), `symplectic_det_err = 1.776e-15`, `yoshida6_vs_gl4 = 5.684e-12`, `max_gram_crosscheck_diff = 2.220e-16`; noticed `R_x0` and `R_x0p5` share sign at `M = 5` (both `+`) and `M = 7` (both `-`) because the uncancelled `(2, 4)` second harmonic shifts both symmetry lines equally while cancelling in `Delta S`!
     - In `T5` (`64189299`), all 24 80-dps Bessel Sturm-Liouville integrals matched exact eigenvalues to `< 1.03e-74`; wrapped SymPy `BooleanFalse` with `bool(...)`.
     - In `run7` (`64189487`), `T1-T5`, `audit`, `DOUBLE_RUN_BYTE_IDENTICAL=PASS`, `MANIFEST OK`, `TAMPER_TESTS: 35/35 rejected`, and `PYC_COUNT=0` all passed; hygiene scanner caught our own literal synthetic leak path inside `tamper_tests.py` `t34` (obfuscated via string concatenation).

5. **Slurm execution & clean-clone reproducibility.**
   - Exact job IDs, verification metrics, and byte-identical replay results recorded in `README.md` and `manifest.json` after compute-node execution.
