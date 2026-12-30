# PC-1598 Partial Result: Polynomial-Integral Obstructions, Perturbative Expansion & Gram/Symplectic Verification of #8717, and Finite-Shell Hopf Rigidity

This document accompanies our reproducible verification repository for OpenRSI Physics Commons problem **PC-1598** (`PC-001598`, *Classification of space-time periodic potentials yielding total integrability at high momentum*).

## Scope and Relationship to Prior Work

The question originally posed by M. Bialy (`arXiv:1505.07971`, p. 3, Remark 3, first sentence; restated as Question 3 of `arXiv:2602.12896`, p. 2) asks whether every smooth periodic potential $V(u,t)$ on $\mathbb{T}^2 = (\mathbb{R}/\mathbb{Z})^2$ whose time-one map for $H(u,p,t) = \frac{1}{2}p^2 + V(u,t)$ is totally integrable at infinity must have the traveling-wave form $V(u,t) = F(nu+mt) + G(t)$.

Accepted community submission **#8717** (`bochencs`, 2026-12-26, AI-checked, expert review pending) answered that question in the negative via a $C^\infty$ Nash–Moser existence proof yielding a zero-spatial-mean potential $V(x,t)$ with $\widehat{V}(1,0) = \widehat{V}(1,1) = \epsilon/2$ whose time-one map is smoothly foliated by invariant graphs on an invariant neighborhood containing $\{|p| > 3\}$.

We do **not** repeat #8717's existence proof and do **not** claim known results of Bialy (`arXiv:1505.07971`, `arXiv:0804.2187`), Bialy–Mironov (`arXiv:1706.05175`, `arXiv:2510.03790`), Bialy–Polterovich (1995), Burago–Ivanov (1994), or Arnaud (2010) as new. Building explicitly on #8717, we address the remaining open directions highlighted on the PC-1598 page and in #8717's check report:

1. **Theorem 1** — Exact polynomial-integral implication (closing the polynomial subclass of Bialy's second question in Remark 3) and an **all-degree perturbative non-existence theorem** for polynomial-in-$p$ first integrals of non-collinear periodic potentials (including the perturbative #8717 family).
2. **Theorem 2** — Exact rational perturbative solution of #8717's regularized Hamilton–Jacobi equation through order $M = 7$, exact residual certification in $\mathbb{Q}$ and 80-dps Arb, and the non-collinear resonance atlas (identifying forced counterterms at $|p| = 3$ and strictly inside $\{|p| > 3\}$).
3. **Theorem 3** — Quantitative numerical verification of #8717's untested analytic estimates: rapid off-diagonal decay of the resonant Gram matrix $G = \mathrm{id} + K$, high-$|k|$ uniformity while $\|\psi_\nu - e^{2\pi i\nu\cdot z}\|_{L^2} = O(1)$, quantitative $B_0 < 1/2$ threshold on truncated lattices, inward smoothing-kernel moment matrices and Lebesgue constants, and sharpness audit of #8717's $(d, j_0, A, B_*, J) = (16, 18, 288, 72, 1800)$ tuple.
4. **Theorem 4** — Independent zero-warning ISO C++17 6th-order Yoshida symplectic time-1 map (cross-checked against 4th-order implicit Gauss–Legendre), invariant-graph residual scaling $\epsilon^{M+1}$, Greene's residue and action-splitting cancellation at $p = -2$ and $p = -3$, Jacobi conjugate-point elimination ($T_* \sim 2\epsilon^{-3/2}$ for the bare two-wave potential), and independent C++17 Gram-matrix cross-check.
5. **Theorem 5** — Quantitative finite-shell generalization of Bialy's Hopf-rigidity theorem (`arXiv:1505.07971`, Theorems 1.1 and 4.1) for $n = 3, 4, 5, 6$ via exact Dirichlet Sturm–Liouville / Bessel eigenvalues in 80-dps Arb, plus exact verification of the $n = 2$ barrier.

A full non-perturbative classification of smooth totally integrable potentials at infinity, the existence of non-polynomially integrable systems that fail to be totally integrable at infinity, and the $n = 2$ rigidity problem remain strictly **open**.

---

## Theorem 1 — Polynomial Integrals: Total Integrability at Infinity and All-Degree Perturbative Obstruction

### Part 1a (Exact implication)

**Proposition 1.1.** *Let $V \in C^2(\mathbb{T}^2)$ and suppose $H(u,p,t) = \frac{1}{2}p^2 + V(u,t)$ admits a first integral $F(p,u,t) = \sum_{j=0}^N f_j(u,t) p^j$ with $N \ge 1$, $f_j \in C^2(\mathbb{T}^2)$, and $f_N \not\equiv 0$. Then $f_N(u,t) \equiv c \in \mathbb{R}\setminus\{0\}$ is constant, and the system is totally integrable at infinity on $\{|p| > R_*\}$ for explicit radii*
$$R_{\mathrm{TI}} = \max\!\left(1,\; \frac{2}{N|c|}\sum_{j=1}^{N-1} j\|f_j\|_\infty\right), \qquad H_{\mathrm{TI}} = |c|R_{\mathrm{TI}}^N + \sum_{j=0}^{N-1}\|f_j\|_\infty R_{\mathrm{TI}}^j,$$
$$R_* = \max\!\left(1,\; \frac{2}{|c|}\sum_{j=0}^{N-1}\|f_j\|_\infty,\; \left(\frac{2H_{\mathrm{TI}}}{|c|}\right)^{1/N}\right).$$

*Proof.* Conservation reads $F_t + p F_x - V_x F_p = 0$. Comparing the coefficient of $p^{N+1}$ gives $\partial_x f_N = 0$. Comparing $p^N$ gives $\partial_t f_N + \partial_x f_{N-1} = 0$; integrating over $x \in \mathbb{T}$ yields $\partial_t f_N = 0$, so $f_N \equiv c \ne 0$ is constant. (Integrating the same equation also gives $\partial_x f_{N-1} = 0$, and the $p^{N-1}$ equation gives $\partial_t f_{N-1} = 0$ after integrating over $x$, so $f_{N-1}$ is also constant.)

For $|p| \ge R_{\mathrm{TI}} \ge 1$, $|p|^{j-1} \le |p|^{N-2}$ for every $1 \le j \le N-1$, hence
$$|\partial_p F(p,u,t)| \ge N|c|\,|p|^{N-1} - |p|^{N-2}\sum_{j=1}^{N-1} j\|f_j\|_\infty \ge \frac{N|c|}{2}|p|^{N-1} > 0.$$
Thus $p \mapsto F(p,u,t)$ is strictly monotone on $(R_{\mathrm{TI}}, \infty)$ and on $(-\infty, -R_{\mathrm{TI}})$, with sign of $\partial_p F$ fixed by $\mathrm{sgn}(c)$ and $(-1)^{N-1}\mathrm{sgn}(c)$ respectively. For $|p| \le R_{\mathrm{TI}}$, $|F(p,u,t)| \le H_{\mathrm{TI}}$. For $|p| > R_*$,
$$|F(p,u,t)| \ge |c|\,|p|^N - |p|^{N-1}\sum_{j=0}^{N-1}\|f_j\|_\infty \ge \frac{|c|}{2}|p|^N > H_{\mathrm{TI}}.$$
Hence every value $h$ in the range $|h| > H_{\mathrm{TI}}$ (with $\mathrm{sgn}(h) = \mathrm{sgn}(c)$ for even $N$, giving two branches $p_\pm$; or both signs for odd $N$, giving one branch per sign) defines a unique $C^2$ periodic solution $p = p(u,t;h)$ of $F(p,u,t) = h$ inside $\{|p| > R_{\mathrm{TI}}\}$ by the implicit function theorem. Since $F$ is conserved, the graphs $\{p = p(u,0;h)\}$ are invariant under the time-one map and smoothly foliate an open invariant neighborhood containing $\{|p| > R_*\}$. $\square$

*Corollary 1.2.* No system possessing a non-constant polynomial-in-$p$ first integral can answer Bialy's second question (`arXiv:1505.07971`, Remark 3: *"Are there integrable systems (2) which are not totally integrable at infinity?"*) affirmatively.

### Part 1b (Benney-chain equivalence, velocity selection, and universal $V_2(2,1) = 1$)

After normalizing $c = 1/N$ and applying the Galilean shift $p \mapsto p - f_{N-1}$ to set $f_{N-1} = 0$, the remaining coefficients $U = (u_1,\dots,u_n)$ ($n = N-1$, with $u_1 = V$ up to a function of $t$) satisfy $U_t + A(U)U_x = 0$ with $\det(\lambda I - A(U)) = F_p(\lambda)$ (`arXiv:0804.2187`, Eq. (2); `arXiv:1706.05175`, Eq. (1)), verified symbolically in `scripts/prove_theorem_1.py` for $n = 2, 3, 4, 5$.

Consider any formal power-series potential $V(x,t;\epsilon) = \sum_{d \ge 1} \epsilon^d V_d(x,t)$ with zero spatial mean ($\widehat{V}_d(0,l) = 0$ for all $d, l$) and nonzero trigonometric-polynomial leading term $V_1(x,t)$. Suppose $H = \frac{1}{2}p^2 + V$ admits a non-constant formal power-series polynomial-in-$p$ first integral $F(p,x,t;\epsilon) = \sum_{d \ge 0} \epsilon^d F_d(p,x,t)$ of uniformly bounded degree $\le N$ with smooth periodic coefficients.

Subtracting the constant part of the lowest non-constant order $F_r$ and dividing by $\epsilon^r$, we may assume $F_0$ is non-constant. At order $\epsilon^0$, $\partial_t F_0 + p\partial_x F_0 = 0$ forces $(kp + l)\widehat{F}_{0,(k,l)}(p) \equiv 0$ for all $(k,l) \ne (0,0)$; since $\widehat{F}_{0,(k,l)}$ is a polynomial in $p$, $F_0 = P_0(p)$ is independent of $(x,t)$ with $P_0'(p) \not\equiv 0$.

At order $\epsilon^1$, for every mode $\nu = (k,l)$ with $k \ne 0$:
$$(kp + l)\widehat{F}_{1,\nu}(p) = k\widehat{V}_{1,\nu} P_0'(p).$$
Polynomiality forces $P_0'(-l/k) = 0$ whenever $\widehat{V}_{1,\nu} \ne 0$ (*phase-velocity selection rule*: all distinct phase velocities $c_\nu = -l/k$ of $V_1$ lie in $Z(P_0')$, so $V_1$ has at most $N-1$ distinct velocities).

For the two-wave seed $V_1 = \cos(2\pi x) + \cos(2\pi(x+t))$, $P_0'(p) = p(p+1)Q(p)$, giving $\widehat{F}_{1,(1,0)} = \frac{1}{2}(p+1)Q(p)$ and $\widehat{F}_{1,(1,1)} = \frac{1}{2}p Q(p)$. At order $\epsilon^2$, mode $(2,1)$ yields
$$\widehat{R}_{2,(2,1)}(p) = \tfrac{1}{4}\bigl[(2p+1)Q'(p) + 2Q(p)\bigr] \implies \widehat{R}_{2,(2,1)}(-\tfrac{1}{2}) = \tfrac{1}{2}Q(-\tfrac{1}{2}),$$
while $2P_0'(-\frac{1}{2}) = -\frac{1}{2}Q(-\frac{1}{2})$. Whenever $Q(-\frac{1}{2}) \ne 0$, cancellation forces the universal coefficient $\widehat{V}_2(2,1) = +1$, independent of $Q(p)$ (and hence incompatible with $\widehat{V}_2 \equiv 0$ unless $P_0'(-\frac{1}{2}) = 0$).

### Part 1c (All-degree perturbative non-existence theorem)

**Theorem 1.3.** *Let $V(x,t;\epsilon) = \sum_{d \ge 1} \epsilon^d V_d(x,t)$ be a formal power-series potential on $\mathbb{T}^2$ with $\widehat{V}_d(0,l) = 0$ for all $d, l$, whose leading term $V_1$ is a real trigonometric polynomial not of traveling-wave form $F(nx+mt)$. Assume the support condition*
$$\mathrm{supp}(\widehat{V}_d) \subseteq d \cdot \mathrm{conv}\!\bigl(\mathrm{supp}(\widehat{V}_1)\bigr) \qquad (\forall\, d \ge 1).$$
*(This holds automatically both for fixed-shape potentials $V = \epsilon V_1(x,t)$ and for the canonical perturbative series of #8717 generated from $V_1$.) Then $H = \frac{1}{2}p^2 + V$ admits **no** non-constant formal power-series polynomial-in-$p$ first integral of any finite degree $N \ge 1$.*

*Proof.* Let $\mathcal{S}_1 = \mathrm{supp}(\widehat{V}_1)$. Because $V_1$ is real, $\mathcal{S}_1 = -\mathcal{S}_1$, so $P = \mathrm{conv}(\mathcal{S}_1)$ is a centrally symmetric convex polygon containing $0$. Because $\mathcal{S}_1 \subset \{k \ne 0\}$ and $\mathcal{S}_1$ does not lie on a single line through the origin, $P$ is non-degenerate and has at least four vertices, hence at least two distinct vertices $\nu_1 = (k_1, l_1)$ and $\nu_2 = (k_2, l_2)$ in $\{k > 0\}$. Two distinct vertices in $\{k > 0\}$ cannot share the same slope $l/k$, since otherwise the shorter one would lie in the open segment between $0 \in P$ and the longer one. Thus $c_1 = -l_1/k_1 \ne c_2 = -l_2/k_2$.

Fix $\nu_* = (k_*, l_*) \in \{\nu_1, \nu_2\}$ with $c_* = -l_*/k_*$ and $w_1 = \widehat{V}_{1,\nu_*} \ne 0$. Since $\nu_*$ is an extreme point of $P$, there exists a linear functional $\xi : \mathbb{R}^2 \to \mathbb{R}$ such that $\xi(\nu) < \xi(\nu_*)$ for all $\nu \in \mathcal{S}_1 \setminus \{\nu_*\}$. By induction on $d \ge 1$, every mode $\mu$ appearing in $V_d$ or $F_d$ satisfies $\xi(\mu) \le d\,\xi(\nu_*)$, with equality **only** for $\mu = d\nu_*$. Consequently, along the ray $\{(d, d\nu_*)\}_{d \ge 1}$, setting $q = p - c_*$, $G_d(q) = \widehat{F}_{d, d\nu_*}(c_* + q)$, and $w_d = \widehat{V}_{d, d\nu_*}$, the order-$d$ conservation equation decouples completely from all other modes and from all lower-order homogeneous functions $P_r(p)$ ($r \ge 1$, which enter mode $d\nu_*$ only at order $\ge d + r > d$):
$$d q\,G_d(q) = \sum_{a=1}^{d-1} (d - a) w_{d-a} G_a'(q) + d w_d P_0'(c_* + q) \qquad (d \ge 1).$$
(The factor $k_* \ne 0$ cancels throughout.)

We claim $P_0'(c_* + q)$ is an **odd** polynomial in $q$. Suppose to the contrary that after writing $P_0'(c_* + q) = \sum_{s \ge 0} a_{2s+1} q^{2s+1} + a_{2j} q^{2j} + O(q^{2j+1})$, $j \ge 1$ is the smallest integer with $a_{2j} \ne 0$. (The constant term $a_0 = P_0'(c_*) = 0$ already vanishes by Part 1b.) Let $H_* = \frac{1}{2}q^2 + V_{\mathrm{ray}}$ with the real 1-DOF traveling-wave potential $V_{\mathrm{ray}} = \sum_{d \ge 1} \epsilon^d (w_d e^{2\pi i d(k_* x + l_* t)} + \overline{w_d} e^{-2\pi i d(k_* x + l_* t)})$ (no negative mode can contribute to $(d, d\nu_*)$ at order $d$), and set $\Phi_{\mathrm{odd}}(E) = \sum_{s \ge 0} \frac{a_{2s+1}}{2s+2}(2E)^{s+1}$ (a finite sum since $\deg P_0' < N$). Since $\Phi_{\mathrm{odd}}(H_*)$ is an exact polynomial first integral of $H_*$, its $(d, d\nu_*)$ Fourier modes satisfy the same ray recursion with leading polynomial $\sum_{s \ge 0} a_{2s+1} q^{2s+1}$. Subtracting them yields a sequence $\widetilde{G}_d(q)$ satisfying the same recursion with purely even leading term $\widetilde{G}_0'(q) = a_{2j} q^{2j} + O(q^{2j+2})$.

By induction on $d \in \{1, \dots, j\}$, $\widetilde{G}_d(q)$ has lowest-degree term
$$\widetilde{G}_d(q) = \frac{1}{d!}\!\left(\prod_{r=1}^{d-1}(2j - 2r + 1)\right) w_1^d a_{2j} q^{2j - 2d + 1} + O(q^{2j - 2d + 3}).$$
Indeed, for $d = 1$ this reads $w_1 a_{2j} q^{2j-1}$. For $2 \le d \le j$, each term $(d-a) w_{d-a} \widetilde{G}_a'(q)$ with $a \le d-2$ starts at $q^{2j-2a} = O(q^{2j-2d+4})$, and $d w_d \widetilde{G}_0'(q) = O(q^{2j})$, leaving only $a = d-1$ (coefficient $d - a = 1$): $w_1 \widetilde{G}_{d-1}'(q)$ contributes $(2j - 2d + 3)$ times the $(d-1)$-coefficient at $q^{2j-2d+2}$; dividing by $d q$ yields the formula. At $d = j+1$, the LHS $(j+1)q\widetilde{G}_{j+1}(q)$ vanishes at $q = 0$, whereas the RHS evaluated at $q = 0$ receives only $a = j$:
$$R_{j+1, (j+1)\nu_*}(c_*) = w_1 \widetilde{G}_j'(0) = \frac{(2j-1)!!}{j!} w_1^{j+1} a_{2j} \ne 0,$$
a contradiction.

Thus $P_0'$ is odd about both $c_1$ and $c_2$: $P_0'(2c_1 - p) = -P_0'(p)$ and $P_0'(2c_2 - p) = -P_0'(p)$. Hence
$$P_0'(p + 2(c_2 - c_1)) = P_0'\bigl(2c_2 - (2c_1 - p)\bigr) = -P_0'(2c_1 - p) = P_0'(p).$$
Because $c_2 \ne c_1$, $P_0'$ is a periodic polynomial, hence constant; oddness forces $P_0' \equiv 0$, contradicting non-constancy. $\square$

*Scope note.* Theorem 1.3 rules out polynomial-in-$p$ first integrals varying formally in $\epsilon$ for both fixed-shape non-collinear trigonometric potentials and #8717's perturbative family. It does not rule out a non-perturbative polynomial integral at a single isolated fixed $\epsilon \ne 0$ that lacks a formal $\epsilon$-expansion.

---

## Theorem 2 — Exact Perturbative Expansion of #8717 Through Order $M = 7$

We solve #8717's regularized Hamilton–Jacobi equation on $r \in [-1/2, 1/2]$,
$$E(w) = s_x + r s_t + V - L + \tfrac{1}{2}u^2 = 0, \qquad u = r s_x + r^2 L_r,$$
in exact rational arithmetic over $\mathbb{Q}(r)$ (storing real odd $\widehat{S}_\nu(r) = 2\pi i\,\widehat{s}_\nu(r)$) for $V_1(x,t) = \cos(2\pi x) + \cos(2\pi(x+t))$ with canonical gauge $\widehat{V}_m(0,l) = 0$, $\widehat{V}_m(k,l) = 0$ for $|l| < 2|k|$ ($m \ge 2$), and $\widehat{s}_m(0,0,r) = 0$.

- Exact half-period shift symmetry $(x, t, \epsilon) \mapsto (x + \frac{1}{2}, t, -\epsilon)$ enforces $k \equiv m \pmod 2$ on all modes of $V_m$ and $S_m$.
- Exact values and full resonance atlas are generated by `scripts/prove_theorem_2.py` into `data/results_t2.json` and `data/coeff_v7.json`, verified identically in $\mathbb{Q}$ and 80-dps `flint.arb` across 8 rational points $r \in [-1/2, 1/2]$.
- At $p = -2$ ($r = -1/2$), the uncompensated two-wave potential $V_{\mathrm{bare}} = \epsilon V_1$ carries the resonant effective term $\widehat{V}_{\mathrm{eff},3}(1,2) = -\widehat{V}_3(1,2) = +\frac{1}{32}$, i.e., $V_{\mathrm{eff}}(\theta) = \frac{1}{16}\epsilon^3 \cos(2\pi\theta)$ ($\theta = x + 2t$). Small oscillations around the elliptic orbit ($\theta = \frac{1}{2}$) satisfy $\omega = \frac{\pi}{2}\epsilon^{3/2}$, giving leading-order Jacobi conjugate time $T_* = \pi/\omega = 2\epsilon^{-3/2}$ and action splitting $\Delta S = S(x_0=0.5) - S(x_0=0) \sim \frac{1}{8}\epsilon^3$.

| Order $m$ | Mode $(k, l)$ | Exact $\widehat{V}_m(k, l)$ | 80-dps decimal | Resonant $r_\nu = -k/l$ | Phase velocity $p_\nu = -l/k$ | Region |
|---:|:---:|:---:|:---:|:---:|:---:|:---|
| 1 | $(1, 0)$ | $1/2$ | `0.5000000000000000000000000` | — | $0$ | prescribed seed |
| 1 | $(1, 1)$ | $1/2$ | `0.5000000000000000000000000` | $-1$ | $-1$ | prescribed seed |
| 2 | — | $0$ | `0` | — | — | identically zero |
| 3 | $(1, 2)$ | $-1/32$ | `-0.03125000000000000000000000` | $-1/2$ | $-2$ | matches #8717 (`+1/32` obs.) |
| 4 | — | $0$ | `0` | — | — | identically zero |
| 5 | $(1, 2)$ | $1115/73728$ | `0.01512315538194444444444444` | $-1/2$ | $-2$ | boundary of $I$ |
| 5 | $(1, 3)$ | $55/73728$ | `0.0007459852430555555555555556` | $-1/3$ | $-3$ | on $\|p\| = 3$ boundary |
| 6 | $(2, 4)$ | $91/147456$ | `0.0006171332465277777777777778` | $-1/2$ | $-2$ | first nonzero even order |
| 7 | $(1, -2)$ | $-65221/1170505728$ | `-5.572035953334523109655385e-5` | $+1/2$ | $+2$ | first positive-$p$ mode |
| 7 | $(1, 2)$ | $-567031/58982400$ | `-0.009613562689887152777777778` | $-1/2$ | $-2$ | boundary of $I$ |
| 7 | $(1, 3)$ | $-25348997/38220595200$ | `-0.0006632287348575879843964335` | $-1/3$ | $-3$ | on $\|p\| = 3$ boundary |
| 7 | $(1, 4)$ | $-72809/1415577600$ | `-5.143412837275752314814815e-5` | $-1/4$ | $-4$ | strictly inside $\|p\| > 3$ |

All residuals $E_m(k, l, r)$ vanish **identically** in exact $\mathbb{Q}$ at $r \in \{-1/2, -1/3, -1/4, -1/5, 0, 1/7, 1/3, 1/2\}$, with maximum 80-dps `flint.arb` upper bound `2.813554137750047e-76`. Note that $V_6(2, 4) = 91/147456 \ne 0$ demonstrates that the half-period shift symmetry enforces $k \equiv m \pmod 2$ rather than $V_{2j} \equiv 0$. Also $L_2(-1/2) = 5/16$, $L_4(-1/2) = -1499/36864$, $L_6(-1/2) = 316507/29491200$, and $L_m(0) = 0$ for all $m = 2 \dots 7$.

---

## Theorem 3 — Quantitative Verification of #8717's Gram Matrix, Smoothing Kernels, and Exponents

Directly addressing the untested analytic estimates noted in #8717's check report, `scripts/prove_theorem_3.py` evaluates $\beta(x,t,r) = -r^2(s + rs_r)/b$ from `data/coeff_v7.json` and constructs the testing functions $\psi_\nu(z) = (1 + \partial_x \beta_\nu(z)) e^{2\pi i(\nu\cdot z + k\beta_\nu(z))}$ and Gram matrix $G_{\nu\mu} = \delta_{\nu\mu} + K_{\nu\mu}$ on truncated lattices $\mathcal{J}_N$ ($N = 6, 8, 10, 12$).

- **Quadrature convergence ($\mathcal{J}_6$, $\epsilon = 0.10$):** $\max|G_{Q=24} - G_{Q=36}| = 8.882\times 10^{-16}$, $\max|G_{Q=36} - G_{Q=48}| = 7.089\times 10^{-16}$ (super-exponential spectral accuracy on $\mathbb{T}^2$).
- **$\ell^1 \to \ell^1$ contraction norm & threshold ($\mathcal{J}_{10}$, $125$ modes, $Q=36$):** $B_0 = \sup_\mu \sum_\nu |K_{\nu\mu}|$ scales linearly at small $\epsilon$: $7.141\times 10^{-5}$ ($\epsilon = 10^{-4}$), $7.208\times 10^{-3}$ ($\epsilon = 0.01$), $0.03737$ ($\epsilon = 0.05$), $0.07796$ ($\epsilon = 0.10$, $\rho(K) = 0.05355$, $\kappa(G) = 1.106$), $0.1678$ ($\epsilon = 0.20$), $0.2676$ ($\epsilon = 0.30$), $0.3782$ ($\epsilon = 0.40$), $0.5169$ ($\epsilon = 0.50$). Hermiticity error is $\le 6.24\times 10^{-16}$ throughout. Bisection places $B_0(\epsilon_*) = 1/2$ at **`eps_crit = 0.489677`**, strictly inside the domain $b > 1/2$ (which fails at **`eps_b = 0.675005`**).
- **Lattice convergence:** At $\epsilon = 0.10$, $B_0$ grows slowly across $N = 6, 8, 10, 12$ ($53, 85, 125, 173$ modes): `0.05163, 0.06728, 0.07796, 0.08572`.
- **Off-diagonal rapid decay ($\epsilon = 0.10$, $\mathcal{J}_{10}$):** $\sup_{\nu\ne\mu}|K_{\nu\mu}|(1+|\nu-\mu|)^j$ equals `0.03991` ($j=0$), `0.2326` ($j=2$), `1.356` ($j=4$), `7.902` ($j=6$), confirming finite weighted constants matching #8717 Eq. (11).
- **High-$|k|$ uniformity ($\epsilon = 0.25$, $Q = 192$, along resonant ray $\nu = (k, -2k)$):** As $k$ runs from $1$ to $30$, $\max|k\beta_\nu|$ rises from `0.0491` to **`1.472`** and $\|\psi_\nu - e^{2\pi i\nu\cdot z}\|_{L^2}$ climbs to **`1.629`** ($k=16$) and `1.362` ($k=30$), yet $|K_{\nu,\nu}|$ stays fixed at `0.03322`, same-slope shift $|K_{(k,-2k),(k+1,-2k-2)}|$ stays constant at **`3.094e-6`**, and cross-slope shift $|K_{(k,-2k),(k+1,-2k-3)}|$ stays $\le$ **`2.773e-8`** — directly confirming the core mechanism of #8717.
- **Inward smoothing kernels (#8717 Sec. 5):** Strictly positive Hankel moment-matrix determinants verified in SymPy for orders $J_{\mathrm{mom}} = 2, 4, 6, 8, 10$ with exact Lebesgue $L^1$ norms `4.174, 9.788, 18.344, 30.251, 45.870`.
- **Smoothing-exponent sharpness audit:** #8717's tuple $(d, j_0, A, B_*, J) = (16, 18, 288, 72, 1800)$ satisfies all six Nash–Moser inequalities strictly. Minimal valid integer tuples are `(16, 18, 96, 35, 216)` ($J$ is `8.33x` smaller) and, using `PROOF.md` line 224's tighter $d = 12$ derivative loss, `(12, 14, 74, 27, 168)` ($J$ is `10.71x` smaller).

---

## Theorem 4 — ISO C++17 Symplectic Time-1 Map, Island Closing, and Conjugate-Point Elimination

`cpp/symplectic_check.cpp` (`g++ -std=c++17 -O2 -Wall -Wextra -Werror -ffp-contract=off`) integrates $\dot{x} = p, \dot{p} = -V_x(x,t)$ and its exact variational tangent equations via 7-stage 6th-order Yoshida symplectic composition, cross-checked against 2-stage 4th-order implicit Gauss–Legendre symplectic Runge–Kutta.

- **Integrator & Gram cross-check:** `symplectic_det_err = 1.776e-15`, `yoshida6_dt128_vs_256_err = 1.401e-12`, `yoshida6_vs_gl4_pos_mom_err = 5.684e-12`, and independent C++17 vs Python Gram-matrix agreement **`max_gram_crosscheck_diff = 2.220e-16`** (1 IEEE-754 ULP).
- **Invariant-graph residuals:** At every tested inverse frequency $r \in \{-1/2, -1/3, +1/2, -0.4\}$, adding counterterms collapses the time-1 graph residual by roughly $\epsilon^2$ per order (at $r = -1/2$: `3.145e-3` at $M=1$ down to `7.444e-9` at $M=7$ for $\epsilon = 0.15$; `min_residual` down to `7.994e-15` for $\epsilon = 0.02$). Notably, at integer resonant velocities ($p = -2, -3, +2$), all $O(\epsilon^{M+1})$ non-resonant harmonics in $u^2$ carry integer frequency $l + k p$ and integrate to zero over $t \in [0, 1]$, yielding slopes $\ge M + 1$ (e.g., `3.273, 5.011, 6.160, 8.072` at $r = -1/2$ for $M = 1, 3, 5, 7$).
- **Resonance island closing at $p = -2$ ($r = -1/2$):** Action splitting $\Delta S = S(x_0=0.5) - S(x_0=0)$ and Greene's residue $R = (2 - \mathrm{Tr}\,D\phi)/4$ confirm exact $\epsilon^{M+2}$ cancellation:
  - $M = 1$ (bare): $\Delta S$ slope `2.993`, $R$ slope `3.008`, $\Delta S/\epsilon^3|_{\epsilon=0.04} = 0.12485$ vs analytic $1/8 = 0.125$ (`0.12%` match), $\max|R(\epsilon=0.10)| = 6.223\times 10^{-4}$;
  - $M = 3$: $\Delta S$ slope `4.992`, $R$ slope `5.010`, $\max|R(0.10)| = 3.025\times 10^{-6}$ (`206x` reduction);
  - $M = 5$: $\Delta S$ slope `6.996`, $\max|R(0.10)| = 6.756\times 10^{-8}$ (`9,211x` reduction; $R$ slope `6.198` because the uncancelled $O(\epsilon^6)$ second harmonic $(2,4)$ shifts both symmetry lines equally while cancelling in $\Delta S$);
  - $M = 7$: $\Delta S$ slope `8.954`, $\max|R(0.10)| = 9.160\times 10^{-10}$ (`679,400x` reduction; $R$ slope `8.118` driven by the residual $O(\epsilon^8)$ $(2,4)$ harmonic, leaving both $x_0 = 0, 0.5$ slightly hyperbolic with $|R| < 10^{-9}$ at $\epsilon = 0.10$).
- **Resonance island closing at $p = -3$ ($r = -1/3$, on $|p|=3$):** $\Delta S$ slopes are `4.999` ($M=1$), `4.995` ($M=3$), `6.993` ($M=5$, once $V_5(1,3) = 55/73728$ enters), and `8.982` ($M=7$); $\max|R(\epsilon=0.20)|$ drops from `4.707e-6` ($M=3$) to `1.281e-7` ($M=5$) and `3.728e-9` ($M=7$, `1,263x` below $M=3$).
- **Jacobi conjugate time $T_*$ at $p = -2$:** The bare two-wave potential ($M=1$) exhibits finite conjugate points matching the Theorem 2 Melnikov prediction $T_* \sim 2\epsilon^{-3/2}$: `62.984` vs `63.246` (`0.41%`, $\epsilon=0.10$), `37.841` vs `38.180` (`0.89%`, $\epsilon=0.14$), `25.801` vs `26.189` (`1.48%`, $\epsilon=0.18$), and `19.031` vs `19.382` (`1.81%`, $\epsilon=0.22$). For $M = 3, 5, 7$, no conjugate point occurs in $(0, 120]$ at any tested $\epsilon \le 0.22$. (See `data/results_t4.json` and `data/cpp_results.json` for full tables.)

---

## Theorem 5 — Quantitative Finite-Shell Bialy Hopf Rigidity ($n \ge 3$) and $n = 2$ Barrier

**Theorem 5.1.** *Let $n \ge 3$, $u \in C^2(\mathbb{T}^n \times S^1)$ with $0 \le u \le M$ and $\kappa = \|\nabla_q u\|_{L^2} / \|u_t\|_{L^2} > 0$. Suppose the minimal-orbit set $\mathcal{M}$ of `arXiv:1505.07971` contains a finite momentum shell $\{R_1 < |p| < R_2\}$ with $E_1 := \frac{1}{2}R_1^2 + M < E_2 := \frac{1}{2}R_2^2$. Set $\lambda = E_2/E_1 > 1$ and $\delta = M/E_1 \in [0, 1)$. Then*
$$\mu_n(\lambda) \;\ge\; \frac{n-2}{n}\,(1 - \delta)^{\max(0,\,(n-4)/2)}\,\kappa^2 E_1,$$
*where $\mu_n(\lambda) = \frac{1}{2}k_{n,1}(\lambda)^2$ is the exact Dirichlet Sturm–Liouville eigenvalue of $-(s^{n-3}\rho_s)_s = k^2 s^{n-3}\rho$ on $[1, \sqrt{\lambda}]$:*
- *$n = 3$ and $n = 5$: $k_{3,1}(\lambda) = k_{5,1}(\lambda) = \pi/(\sqrt{\lambda}-1)$ (elementary sine / spherical Bessel $j_0$);*
- *$n = 4$: $k_{4,1}(\lambda)$ is the smallest positive root of $J_0(k)Y_0(k\sqrt{\lambda}) - Y_0(k)J_0(k\sqrt{\lambda}) = 0$;*
- *$n = 6$: $k_{6,1}(\lambda)$ is the smallest positive root of $J_1(k)Y_1(k\sqrt{\lambda}) - Y_1(k)J_1(k\sqrt{\lambda}) = 0$.*

*Proof.* Every smooth $\rho \in C_c^\infty((E_1, E_2))$ satisfies $\mathrm{supp}(\rho \circ H) \subset \{R_1 < |p| < R_2\} \subset \mathcal{M}$, so Bialy's Hopf discriminant inequality (`arXiv:1505.07971`, Theorem 3.1) yields $D = A + B \ge 0$. Applying the upper bounds of Eqs. (9)–(10) with $u \ge 0$ (for $A$, and for $B$ when $n = 3$) and $u \le M$ (for $B$ when $n \ge 5$, noting $2(H-M) \ge 2(1-\delta)H$ on $[E_1, E_2]$), substituting $s = \sqrt{H/E_1} \in [1, \sqrt{\lambda}]$ transforms $A/(\omega_n\|u_t\|_2^2)$ and $-B/(\omega_n\|\nabla_q u\|_2^2)$ into the weighted Rayleigh quotient
$$\frac{\int_1^{\sqrt{\lambda}} s^{n-3} \rho_s^2\,ds}{2 E_1 \int_1^{\sqrt{\lambda}} s^{n-3} \rho^2\,ds}.$$
Its infimum over $C_c^\infty((1, \sqrt{\lambda}))$ equals $\mu_n(\lambda)/E_1$, where $\mu_n(\lambda) = \frac{1}{2}k_{n,1}(\lambda)^2$ is the principal Dirichlet eigenvalue of $-(s^{n-3}\rho_s)_s = k^2 s^{n-3}\rho$. Putting $\nu = (n-4)/2$, the general solution is $s^{-\nu}[c_1 J_\nu(ks) + c_2 Y_\nu(ks)]$, yielding the stated cross-product determinant equations (reducing to elementary sine for $\nu = \pm \frac{1}{2}$, i.e., $n = 3, 5$). Approximating the eigenfunction in $C_c^\infty((E_1, E_2))$ yields the stated inequality. Sending $\lambda \to \infty$ gives $\mu_n(\lambda) \to 0$, recovering Bialy's Theorem 1.1. For $n = 2$, $(n-2)/n = 0$ makes $B \equiv 0$ identically on every shell, so $D \ge 0$ produces no contradiction. (In the autonomous limit $u_t \equiv 0$, i.e. $\kappa = \infty$, $A = 0$ and $B < 0$ for every non-constant $u(q)$ in $n \ge 3$, ruling out even an arbitrarily thin open shell of minimal orbits.) $\square$

| $\lambda = E_2/E_1$ | $n=3$: $E_1 Q_3 = \frac{\pi^2}{2(\sqrt{\lambda}-1)^2}$ | $n=4$: $k_{4,1}(\lambda)$ | $n=4$: $E_1 Q_4$ (gap vs sine) | $n=5$: $E_1 Q_5$ (unshifted) | $n=6$: $E_1 Q_6$ (unshifted) |
|---:|:---:|:---:|:---:|:---:|:---:|
| `2.0` | `28.76213500` | `7.57302338` | `28.67534154` (`+0.30%`) | `28.76213500` | `29.02249908` |
| `4.0` | `4.93480220` | `3.12303092` | `4.87666106` (`+1.19%`) | `4.93480220` | `5.10905667` |
| `9.0` | `1.23370055` | `1.54845878` | `1.19886229` (`+2.91%`) | `1.23370055` | `1.33761985` |
| `16.0` | `0.54831136` | `1.02442138` | `0.52471959` (`+4.50%`) | `0.54831136` | `0.61813456` |
| `25.0` | `0.30842514` | `0.76319127` | `0.29123045` (`+5.90%`) | `0.30842514` | `0.35883123` |
| `100.0` | `0.06092348` | `0.33139387` | `0.05491095` (`+10.95%`) | `0.06092348` | `0.07765510` |

All 24 eigenfunction Rayleigh-quotient integrals in 80-dps `mpmath.quad` match the exact closed-form Dirichlet eigenvalues to `< 1.03e-74` (and `0.0` to 80 digits for $n = 3$ at $\lambda \ge 4$). Critical $\kappa\sqrt{E_1}$ thresholds at $\lambda = 100$ are `0.4275` ($n=3$), `0.3314` ($n=4$), `0.3187` ($n=5, \delta=0$), and `0.3413` ($n=6, \delta=0$).

---

## Dynamic Primary-Source Printed-PDF & Prior-Submission Audit

`scripts/audit_literature.py` evaluates `10` `checked_by_calculation` entries (`7` dynamically flagged, zero hardcoded `verified`/`confirmed` booleans) plus `6` `manual_reading_only` entries (`data/audit_report.json`):

| ID | Source | Status | Finding |
|:---|:---|:---|:---|
| `AUD-01` | `arXiv:1505.07971v1`, p. 7, Eq. (12) (PNG inspected) | **flagged** (`typo_sign_error`) | Printed PDF omits the leading minus sign on $B = +(\omega_4/2) C_2 \alpha^{-1}\int|\nabla_q u|^2$; next line restores `-` in $D_\alpha$. |
| `AUD-02` | `arXiv:1505.07971v1`, pp. 6–7, Eqs. (9),(11),(13) | match | SymPy confirms $(n, \mathrm{pow}_A, \mathrm{pow}_B)$ = `(3, 1/2, -1/2)`, `(4, 0, -1)`, `(5, -1/2, -3/2)`. |
| `AUD-03` | `arXiv:1505.07971v1`, p. 7, Remark | match | $B \equiv 0$ identically at $n=2$. |
| `AUD-04` | `arXiv:0804.2187v1`, p. 3, Cor. 1.2 (PNG inspected) | **flagged** (`minor_omission`) | Exact $3\times 3$ Benney matrix matches SymPy; Cor. 1.2 omits restating the p. 2 Galilean shift $u_0 = 0$. |
| `AUD-05` | `arXiv:1706.05175v1`, p. 3, Thm 1.1 (PNG inspected) | **flagged** (`minor_terminology_slip`) | Prose says "autonomous ones" while Thm 1.1 yields traveling waves (time-independent in the $u_0=0$ shifted frame). |
| `AUD-06` | `#8717` `check_1598.py` line 75 | match | Reproduces $\widehat{V}_3(1,2) = -1/32$ (cancelling obstruction `+1/32`). |
| `AUD-07` | `#8717` `PROOF.md` Sec. 4–5 | **flagged** (`non_sharp_constant`) | `#8717` tuple `(16,18,288,72,1800)` is valid; minimal valid tuples are `(16,18,96,35,216)` (`8.33x` smaller $J$) and `(12,14,74,27,168)` (`10.71x` smaller). |
| `AUD-08` | `#8717` check report (limits) | **flagged** (`untested_gap_filled`) | `#8717`'s script did not test Gram decay or $B_0 < 1/2$; T3 computes $B_0(0.10)=0.077962$ and $\epsilon_{\mathrm{crit}}=0.489677$ on $\mathcal{J}_{10}$. |
| `AUD-09` | `queue_100.json` vs live `PC-001598` page | **flagged** (`status_update_note`) | Queue snapshot says `open`; live page is `solved` by accepted `#8717` (AI-checked, expert review pending). |
| `AUD-10` | T2 resonance atlas vs `#8717` (`\|p\| > 3`) | **flagged** (`new_quantitative_finding`) | Forced counterterms hit $\|p\|=3$ at $O(\epsilon^5)$ (`55/73728`) and strictly inside $\|p\|>3$ at $O(\epsilon^7)$ (`-72809/1415577600`). |
