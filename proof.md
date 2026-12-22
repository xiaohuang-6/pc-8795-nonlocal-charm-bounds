# PC-008795 — Certified Inverse-Problem Bounds, Analytic Continuation Obstructions, and Benchmark Audit for Nonlocal Charm Amplitudes in $B \to K\ell^+\ell^-$ (Partial Result)

## Scope and Honest Status

The full open problem **PC-008795** (*Physical nonlocal charm amplitudes for $B\to K\ell^+\ell^-$ from lattice QCD*) asks for physical-point lattice QCD determinations of the real and imaginary parts of the time-ordered matrix elements $H_{1,2}^\nu(\vec{q}) = i\int d^4x\,e^{iq\cdot x}\langle K(-\vec{q})|T[J_{\mathrm{em}}^\nu(x)O_{1,2}^{(c)}(0)]|B(\vec{0})\rangle$ as functions of $q^2$, in a specified renormalization and weak-Hamiltonian matching scheme, with controlled continuum, infinite-volume, and $\varepsilon\to 0^+$ limits and explicit treatment of narrow charmonium resonances [1, 2, 3, 4].

This submission does **not** solve the full problem: we do not perform lattice QCD gauge-field simulations, compute physical-mass $B\to K$ four-point correlators, or determine $C_9^{\mathrm{eff}}(q^2)$. Instead, we establish a self-contained **partial result** consisting of four rigorously proved, FLINT `arb` (120-digit decimal precision, exact `arf.man_exp()` outward rounding) certified theorems and a complete audit of the 32,768-row synthetic HLT/Backus–Gilbert benchmark archive (`data/results_0..3.json.gz`):

1. **Theorem 1 (Exact Hankel–Gram conditioning, two-sided non-asymptotic eigenvalue theorem, effective mode saturation, and floating-point SPD loss).**
2. **Theorem 2 (Exact minimax optimality on the synthetic signed-$L^2$ ellipsoid, physical-HLT weighted/correlated transfer remark, and positivity-constrained Chebyshev–Lobatto worst-case Le Cam bounds).**
3. **Theorem 3 (Exact Breit–Wigner Cauchy semigroup, continuous-log finite-interval antiderivative, $\varepsilon\to 0^+$ extrapolation obstruction, three-times-subtracted kernel leakage, discrete $a/\sinh$ distortion and $O(e^{-aE})$ decay in [1], $\alpha$-dependent smearing windows from Eq. (143), and finite-volume trade-off from [13]).**
4. **Theorem 4 (Complete 32,768-row audit of the synthetic benchmark, separating unpivoted Gauss–Jordan roundoff, Euler–Maclaurin $O(h^2)$ endpoint and $O(h^{3/2})$ cusp midpoint quadrature errors across the 8 selected extremal rows and the three rows selected by a full 32,768-row floating-point quadrature screen, ridge-tuning counterexample at task 0 row 2261, and dominant bias statistics, plus an explicit 9-item physical-gap checklist).**

All numerical bounds reported below are verbatim outward-rounded intervals reproduced by `sh verify.sh` (`check_output.txt`). Every strict inequality reflects disjoint outward-rounded endpoints verified in `verify.py`.

---

## Setup and Notation

Following the spectral-function representation (SFR) and Hansen–Lupo–Tantalo (HLT) framework [1, 5, 6, 7, 8, 9, 10], the $t>0$ time ordering of the $B\to K\ell^+\ell^-$ nonlocal charm amplitude admits the regulated representation ([1, Sec. III.C, Eqs. (29) and (31); Sec. IV, Eq. (49)], [2, Sec. 3.5, Eq. (9)]):
$$
\tilde{H}_{1,2}^{\nu+}(\vec{q};\varepsilon)
= \int_{E_+^\ast}^\infty \frac{dE}{2\pi}\,\frac{\rho_{1,2}^{\nu+}(E,\vec{q})}{E - m_B - i\varepsilon},
\qquad
\widetilde{C}_{1,2}^{\nu+}(an,\vec{q})
= \int_{E_+^\ast}^\infty \frac{dE}{2\pi}\,e^{-aEn}\,\rho_{1,2}^{\nu+}(E,\vec{q}).
$$
The audited synthetic benchmark models this 1D Laplace-to-resolvent inverse problem on the dimensionless interval $\Omega = [\omega_{\min}, \omega_{\max}] = [0.1, 3.0]$ with Euclidean spacing $\Delta\tau = 0.42$, time-slice counts $m = 8 + 4t \in \{8, 12, 16, 20\}$ ($t \in \{0,1,2,3\}$), exponential basis functions
$$
f_\ell(\omega) = e^{-\Delta\tau(\ell+1)\omega} \quad (\ell = 0,\dots,m-1),
$$
and forward operator $(\mathcal{L}_m \rho)_\ell = \int_{\omega_{\min}}^{\omega_{\max}} f_\ell(\omega)\rho(\omega)\,d\omega$. For a target energy $E \in [0.4, 1.7]$ and smearing width $\eta \in [0.01, 0.18]$, the complex resolvent kernel splits into real and imaginary components
$$
K_{\mathrm{Re}}(\omega; E, \eta) + i K_{\mathrm{Im}}(\omega; E, \eta)
= \frac{1}{\omega - E - i\eta}
= \frac{\omega - E}{(\omega - E)^2 + \eta^2} + i\,\frac{\eta}{(\omega - E)^2 + \eta^2}.
$$
The synthetic spectral density is a narrow Lorentzian resonance at $\omega_0 = 1$ with half-width at half-maximum (HWHM) $\gamma = 0.01 + 0.04x$ ($x \in [0, 1]$) plus a square-root threshold continuum starting at $\omega_{\mathrm{th}} = 1.3$:
$$
\rho(\omega; x) = \sqrt{\max(0, \omega - 1.3)}\,e^{-\omega} + \frac{\gamma}{\pi\bigl((\omega - 1)^2 + \gamma^2\bigr)}.
$$
For ridge parameter $\lambda \in [10^{-11}, 10^{-4}]$, the benchmark computes the HLT/Tikhonov weights $g_s = (G_q^{(m)} + \lambda I_m)^{-1} b_{q,s}$ ($s \in \{\mathrm{Re}, \mathrm{Im}\}$) using an $N=2048$-panel composite midpoint rule ($h = 2.9/2048$), reports the linear estimate $\hat{H}_s = \langle g_s, C_q \rangle$, and quotes the propagated iid unit-normalized noise estimate $\sigma \|g_s\|_2$ with $\sigma = 10^{-5}$. (Unlike the physical $B\to K\ell^+\ell^-$ amplitude, $\rho(\omega; x) \ge 0$ everywhere.)

---

## Theorem 1 — Exact Two-Sided Conditioning of the Euclidean Laplace–Gram Matrix and Mode Saturation

Define the exact Gram matrix $G^{(m)} \in \mathbb{R}^{m\times m}$ of the basis $\{f_\ell\}_{\ell=0}^{m-1}$ in $L^2([\omega_{\min}, \omega_{\max}])$:
$$
G_{\ell k}^{(m)} = \int_{\omega_{\min}}^{\omega_{\max}} e^{-\Delta\tau(\ell+k+2)\omega}\,d\omega
= \frac{e^{-\Delta\tau(\ell+k+2)\omega_{\min}} - e^{-\Delta\tau(\ell+k+2)\omega_{\max}}}{\Delta\tau(\ell+k+2)}.
$$
Let $a = e^{-\Delta\tau\omega_{\max}}$ and $b = e^{-\Delta\tau\omega_{\min}}$ ($0 < a < b < 1$), and define the Bernstein-ellipse parameter
$$
\rho \equiv \frac{\sqrt{1+b} + \sqrt{1+a}}{\sqrt{1+b} - \sqrt{1+a}}
= u_{-1} + \sqrt{u_{-1}^2 - 1},
\qquad
u_{-1} \equiv \frac{2 + a + b}{b - a}.
$$

**Statement.**
1. *(Exact Hankel representation.)* Under $z = e^{-\Delta\tau\omega}$, $G_{\ell k}^{(m)} = \frac{1}{\Delta\tau}\int_a^b z^{\ell+k+1}\,dz$ is a strictly positive-definite Hankel moment matrix, with exact trace $\operatorname{tr}(G^{(m)}) = \sum_{\ell=0}^{m-1} \frac{e^{-2\Delta\tau(\ell+1)\omega_{\min}} - e^{-2\Delta\tau(\ell+1)\omega_{\max}}}{2\Delta\tau(\ell+1)}$.
2. *(Two-sided non-asymptotic eigenvalue theorem.)* For every integer $m \ge 1$, the smallest eigenvalue $\lambda_{\min}(G^{(m)})$ satisfies
$$
\frac{a(b - a)}{m^2\,\Delta\tau}\,\rho^{-2(m-1)}
\;\le\;
\lambda_{\min}\bigl(G^{(m)}\bigr)
\;\le\;
\frac{b^2 - a^2}{2\Delta\tau\,\|c^{(T)}\|_2^2}
\;\le\;
\frac{m(b^2 - a^2)}{2\Delta\tau\,T_{m-1}(u_{-1})^2}
\;\le\;
\frac{2m(b^2 - a^2)}{\Delta\tau}\,\rho^{-2(m-1)},
$$
where $T_{m-1}$ is the Chebyshev polynomial of the first kind and $c^{(T)} \in \mathbb{R}^m$ is the monomial coefficient vector of $p_T(z) = T_{m-1}\!\left(\frac{2z - (a+b)}{b-a}\right)$. Consequently, the exact asymptotic exponential decay rate is
$$
\lim_{m\to\infty} \frac{1}{m}\ln\frac{1}{\lambda_{\min}(G^{(m)})} = 2\ln\rho.
$$
3. *(Effective degrees of freedom.)* For ridge parameter $\lambda > 0$, define $d_{\mathrm{eff}}(m, \lambda) = \operatorname{tr}\!\bigl(G^{(m)}(G^{(m)} + \lambda I_m)^{-1}\bigr) = m - \lambda\operatorname{tr}\!\bigl((G^{(m)} + \lambda I_m)^{-1}\bigr) = \sum_{j=1}^m \frac{\lambda_j}{\lambda_j + \lambda}$, which measures the effective dimension of the subspace passed by Tikhonov/HLT regularization.

**Proof.**
*Part 1:* Setting $z = e^{-\Delta\tau\omega}$ gives $d\omega = -dz/(\Delta\tau\,z)$ and $f_\ell(\omega)f_k(\omega)\,d\omega = -z^{\ell+k+1}\,dz/\Delta\tau$, mapping $[\omega_{\min}, \omega_{\max}]$ onto $[a, b]$. For any nonzero $c \in \mathbb{R}^m$, $c^\top G^{(m)} c = \frac{1}{\Delta\tau}\int_a^b z\,\bigl(\sum_{\ell=0}^{m-1} c_\ell z^\ell\bigr)^2 dz > 0$ since a nonzero polynomial has finitely many roots and $z \ge a > 0$ on $[a, b]$.

*Algebraic identity for $\rho$:* Direct simplification yields
$$
u_{-1}^2 - 1 = \frac{(2+a+b)^2 - (b-a)^2}{(b-a)^2} = \frac{4(1+a)(1+b)}{(b-a)^2},
$$
so $u_{-1} + \sqrt{u_{-1}^2 - 1} = \frac{(\sqrt{1+b} + \sqrt{1+a})^2}{b-a} = \frac{\sqrt{1+b}+\sqrt{1+a}}{\sqrt{1+b}-\sqrt{1+a}} = \rho$ because $(\sqrt{1+b}+\sqrt{1+a})(\sqrt{1+b}-\sqrt{1+a}) = b - a$. (Symbolically verified in `verify.py`.)

*Part 2, upper bounds:* By the Rayleigh quotient variational principle, for any nonzero $c \in \mathbb{R}^m$ with $p(z) = \sum_{\ell=0}^{m-1} c_\ell z^\ell$,
$$
\lambda_{\min}(G^{(m)}) \le \frac{1}{\Delta\tau\,\|c\|_2^2}\int_a^b z\,p(z)^2\,dz.
$$
Taking $p = p_T$, we have $|p_T(z)| \le 1$ on $[a, b]$, so $\int_a^b z\,p_T(z)^2\,dz \le \int_a^b z\,dz = \frac{b^2 - a^2}{2}$, establishing the sharpened bound $\frac{b^2 - a^2}{2\Delta\tau\,\|c^{(T)}\|_2^2}$. Next, evaluating at $z = -1$ gives $p_T(-1) = \sum_{\ell=0}^{m-1} c_\ell^{(T)} (-1)^\ell = T_{m-1}(-u_{-1}) = (-1)^{m-1} T_{m-1}(u_{-1})$. By Cauchy–Schwarz,
$$
T_{m-1}(u_{-1})^2 = |p_T(-1)|^2 \le \left(\sum_{\ell=0}^{m-1} (-1)^{2\ell}\right)\|c^{(T)}\|_2^2 = m\,\|c^{(T)}\|_2^2.
$$
Finally, since $u_{-1} = \frac{1}{2}(\rho + \rho^{-1}) > 1$, the standard hyperbolic representation gives $T_{m-1}(u_{-1}) = \frac{1}{2}(\rho^{m-1} + \rho^{-(m-1)}) > \frac{1}{2}\rho^{m-1}$, so $T_{m-1}(u_{-1})^{-2} < 4\rho^{-2(m-1)}$. Chaining these inequalities proves all three upper bounds.

*Part 2, lower bound:* Take an arbitrary nonzero $c \in \mathbb{R}^m$ and let $p(z) = \sum_{\ell=0}^{m-1} c_\ell z^\ell$. By Parseval's identity on the unit circle $|z| = 1$,
$$
\|c\|_2^2 = \frac{1}{2\pi}\int_0^{2\pi} |p(e^{i\theta})|^2\,d\theta \le \max_{|z|=1} |p(z)|^2.
$$
For any $z = e^{i\theta}$ on the unit circle, $|z - a| = \sqrt{1 + a^2 - 2a\cos\theta}$ and $|z - b| = \sqrt{1 + b^2 - 2b\cos\theta}$ are both simultaneously maximized at $\theta = \pi$ ($z = -1$) because $a, b > 0$. Thus, under the Joukowsky-normalized affine map $w(z) = \frac{2z - (a+b)}{b-a}$,
$$
|w(z) - 1| + |w(z) + 1| = \frac{2(|z - b| + |z - a|)}{b - a} \le \frac{2(2 + a + b)}{b - a} = 2u_{-1} = \rho + \rho^{-1}.
$$
Hence the entire unit circle $|z| = 1$ lies inside the closed Bernstein ellipse $\overline{\mathcal{E}_\rho}$ with foci $\pm 1$ and semi-axis parameter $\rho$ in the $w$-plane (with boundary contact uniquely at $z = -1$). By Bernstein's lemma for polynomials of degree $\le m-1$,
$$
\max_{|z|=1} |p(z)| \le \rho^{m-1} \max_{z \in [a, b]} |p(z)|.
$$
Next, expand $q(w) = p\bigl(\frac{b-a}{2}w + \frac{a+b}{2}\bigr) = \sum_{j=0}^{m-1} \alpha_j P_j(w)$ in Legendre polynomials $P_j$ orthogonal on $[-1, 1]$ with $\int_{-1}^1 P_j(w)^2\,dw = \frac{2}{2j+1}$ and $|P_j(w)| \le 1$. By Cauchy–Schwarz (the sharp Nikolskii inequality on $[-1, 1]$),
$$
\max_{w \in [-1,1]} |q(w)|^2
\le \left(\sum_{j=0}^{m-1} |\alpha_j|\right)^2
\le \left(\sum_{j=0}^{m-1} \frac{2j+1}{2}\right)\left(\sum_{j=0}^{m-1} \frac{2}{2j+1}|\alpha_j|^2\right)
= \frac{m^2}{2}\int_{-1}^1 q(w)^2\,dw.
$$
(Notice $\sum_{j=0}^{m-1} (2j+1) = m^2$.) Changing back to $z \in [a, b]$ ($dw = \frac{2}{b-a}dz$) gives
$$
\max_{z \in [a,b]} |p(z)|^2 \le \frac{m^2}{b - a}\int_a^b p(z)^2\,dz \le \frac{m^2}{a(b - a)}\int_a^b z\,p(z)^2\,dz = \frac{m^2\,\Delta\tau}{a(b - a)}\,c^\top G^{(m)} c.
$$
Combining with $\|c\|_2^2 \le \rho^{2(m-1)} \max_{[a,b]} |p|^2$ yields $\frac{c^\top G^{(m)} c}{\|c\|_2^2} \ge \frac{a(b-a)}{m^2\Delta\tau}\rho^{-2(m-1)}$ for all $c \ne 0$, proving the lower bound. Taking $-\frac{1}{m}\ln$ and letting $m \to \infty$ gives the exact decay rate $2\ln\rho$. $\blacksquare$

*(Remark on relation to displacement-structure bounds: general singular-value decay bounds for Hankel and Cauchy matrices via Zolotarev numbers are established by Beckermann and Townsend (2017, 2019) [15]; the proof above is self-contained, elementary, and hits the exact asymptotic base $\rho^{-2}$ for this positive-definite shifted-interval Hankel Gram matrix.)*

### Certified Evaluation (`verify.py`, `THM1_CONST`, `THM1_GRAM`, `THM1_Q2048_SPD`)

For $(\omega_{\min}, \omega_{\max}, \Delta\tau) = (0.1, 3.0, 0.42)$:
- $a \in [0.283654026499, 0.283654026500]$, $b \in [0.958869780572, 0.958869780573]$,
- $\rho \in [9.499135295568, 9.499135295569]$, $\rho^2 \in [90.233571363514, 90.233571363515]$, $2\ln\rho \in [4.502401545889, 4.502401545890]$.

Every eigenvalue of $G^{(m)}$ for $m \in \{2, 4, 8, 12, 16, 20\}$ is certified individually in 120-digit FLINT `arb` arithmetic via unpivoted $LDL^\top$ Sylvester-inertia bracketing (requiring strict nonzero pivots on both $G^{(m)} - \lambda_j^{\mathrm{lo}} I$ and $G^{(m)} - \lambda_j^{\mathrm{hi}} I$):

| $m$ | $\lambda_{\max}(G^{(m)})$ | $\lambda_{\min}(G^{(m)})$ | $\kappa(G^{(m)})$ | LB (Thm. 1) | UB (Thm. 1) | UB ($T_{m-1}$) | $\lambda_{\min}\rho^{2(m-1)}$ | $d_{\mathrm{eff}}(10^{-11})$ | $d_{\mathrm{eff}}(10^{-8})$ | $d_{\mathrm{eff}}(10^{-4})$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | $[1.47494261, 1.47494262]$ | $[2.3166545, 2.3166546]\times 10^{-2}$ | $[6.3666921, 6.3666922]\times 10^{1}$ | $[1.26343, 1.26344]\times 10^{-3}$ | $[8.85502, 8.85503]\times 10^{-2}$ | $[8.21373, 8.21374]\times 10^{-2}$ | $[2.090400, 2.090401]$ | $[1.99999, 2.00000]$ | $[1.99999, 2.00000]$ | $[1.99563, 1.99564]$ |
| 4 | $[1.92837853, 1.92837854]$ | $[5.0690063, 5.0690064]\times 10^{-6}$ | $[3.8042535, 3.8042536]\times 10^{5}$ | $[3.87933, 3.87934]\times 10^{-8}$ | $[2.17512, 2.17513]\times 10^{-5}$ | $[1.63347, 1.63348]\times 10^{-5}$ | $[3.724150, 3.724151]$ | $[3.99999, 4.00000]$ | $[3.99802, 3.99803]$ | $[2.97441, 2.97442]$ |
| 8 | $[2.26193050, 2.26193051]$ | $[1.1885531, 1.1885532]\times 10^{-13}$ | $[1.9030957, 1.9030958]\times 10^{13}$ | $[1.46293, 1.46294]\times 10^{-16}$ | $[6.56207, 6.56208]\times 10^{-13}$ | $[3.69395, 3.69396]\times 10^{-13}$ | $[5.788894, 5.788895]$ | $[6.89720, 6.89721]$ | $[5.67481, 5.67482]$ | $[3.68925, 3.68926]$ |
| 12 | $[2.38282569, 2.38282570]$ | $[2.2595529, 2.2595530]\times 10^{-21}$ | $[1.0545562, 1.0545563]\times 10^{21}$ | $[9.80776, 9.80777]\times 10^{-25}$ | $[1.48477, 1.48478]\times 10^{-20}$ | $[6.94884, 6.94885]\times 10^{-21}$ | $[7.295786, 7.295787]$ | $[7.85472, 7.85473]$ | $[6.33111, 6.33112]$ | $[4.05546, 4.05547]$ |
| 16 | $[2.43671947, 2.43671948]$ | $[3.9906466, 3.9906467]\times 10^{-29}$ | $[6.1060766, 6.1060767]\times 10^{28}$ | $[8.32185, 8.32186]\times 10^{-33}$ | $[2.98624, 2.98625]\times 10^{-28}$ | $[1.22104, 1.22105]\times 10^{-28}$ | $[8.542116, 8.542117]$ | $[8.50446, 8.50447]$ | $[6.88645, 6.88646]$ | $[4.33416, 4.33417]$ |
| 20 | $[2.46329584, 2.46329585]$ | $[6.7855052, 6.7855053]\times 10^{-37}$ | $[3.6302320, 3.6302321]\times 10^{36}$ | $[8.03391, 8.03392]\times 10^{-41}$ | $[5.63071, 5.63072]\times 10^{-36}$ | $[2.07002, 2.07003]\times 10^{-36}$ | $[9.628906, 9.628907]$ | $[9.02840, 9.02841]$ | $[7.25345, 7.25346]$ | $[4.54929, 4.54930]$ |

Three structural consequences follow immediately:
1. Increasing Euclidean time slices by $2.5\times$ ($m = 8 \to 20$) yields only $+2.13$ effective modes at $\lambda = 10^{-11}$ ($d_{\mathrm{eff}}: 6.897 \to 9.028$), $+1.58$ at $\lambda = 10^{-8}$, and $+0.86$ at $\lambda = 10^{-4}$, quantitatively manifesting the logarithmic resolution wall of Euclidean Laplace inversion ([2, Sec. 4.2, Eq. (14)], [11]).
2. Already at $m = 12$, $\kappa(G^{(12)}) > 10^{21} \gg \varepsilon_{\mathrm{mach}}^{-1} \approx 4.5\times 10^{15}$; by $m = 20$, $\kappa(G^{(20)}) > 3.6\times 10^{36}$.
3. **Certified IEEE-754 SPD failure of the discrete Gram matrix $G_q^{(m)}$.** Although $G_q^{(m)} = h\sum_{j=0}^{2047} f(\omega_j)f(\omega_j)^\top$ is mathematically positive definite (rank $m \le 20 \ll 2048$), its IEEE-754 `float64` matrix loses positive semidefiniteness for every $m \ge 12$, certified in 120-digit `arb` via explicit Rayleigh witnesses $v^\top G_q^{(m)} v / \|v\|_2^2$:
   - $m = 8$: $[1.18956, 1.18957]\times 10^{-13} > 0$,
   - $m = 12$: $[-6.67053, -6.67052]\times 10^{-18} < 0$,
   - $m = 16$: $[-1.25525, -1.25524]\times 10^{-16} < 0$,
   - $m = 20$: $[-1.45201, -1.45200]\times 10^{-16} < 0$.
   Only the ridge shift $+\lambda I_m$ ($\lambda \ge 10^{-11}$) prevents indefinite pivots in the benchmark's unpivoted Gauss–Jordan solver.

---

## Theorem 2 — Minimax Optimality for Signed Spectral Densities and Positivity-Constrained Indistinguishability

We establish two complementary lower bounds **within the synthetic 1D Laplace model class** ($\Omega = [0.1, 3.0]$, unweighted $L^2(\Omega)$, bare resolvent $K_s$, $\Delta\tau = 0.42$, $m \in \{8, 12, 16, 20\}$): Part (a) applies to **signed** spectral densities $\rho \in L^2(\Omega)$ on a deterministic noise-bounded ellipsoid $\mathcal{E}(M, \delta)$ (reflecting the sign-indefinite regime of $B\to K\ell^+\ell^-$, where [2, Sec. 4.4] notes that positivity fails), and Part (b) proves a **worst-case** Le Cam indistinguishability bound over a constructed pair of **non-negative unit-mass** measures ($\rho \ge 0$, $\int \rho = 1$, as in the synthetic benchmark and Lagrange-duality bootstrap [12]) under iid Gaussian noise $\xi \sim \mathcal{N}(0, \sigma^2 I_m)$. Neither part directly establishes a quantitative lower bound for the physical HLT functional in [1, Eqs. (138)–(141)]; see the Physical-HLT Transfer Remark at the end of Part (a).

### Part (a): Exact HLT/Tikhonov Minimax Risk (Signed $L^2$ Class)

Let $b_s \in \mathbb{R}^m$ have entries $(b_s)_\ell = \langle f_\ell, K_s \rangle_{L^2(\Omega)}$ for $s \in \{\mathrm{Re}, \mathrm{Im}\}$. Consider the noisy observation $y = \mathcal{L}_m \rho + \xi \in \mathbb{R}^m$ on the joint ellipsoid
$$
\mathcal{E}(M, \delta) = \left\{(\rho, \xi) \in L^2(\Omega) \times \mathbb{R}^m : \frac{\|\rho\|_{L^2}^2}{M^2} + \frac{\|\xi\|_2^2}{\delta^2} \le 1\right\},
$$
and set $\lambda = \delta^2 / M^2$.

**Statement.**
1. *(Closed-form projections and norms.)* With $z_0 = E + i\eta$ ($\eta > 0$) and $c_\ell = \Delta\tau(\ell+1)$,
$$
(b_{\mathrm{Re}})_\ell + i(b_{\mathrm{Im}})_\ell
= e^{-c_\ell z_0}\Bigl[E_1\bigl(c_\ell(\omega_{\min} - z_0)\bigr) - E_1\bigl(c_\ell(\omega_{\max} - z_0)\bigr)\Bigr],
$$
where $E_1(\zeta) = \int_\zeta^\infty t^{-1} e^{-t}\,dt$ is evaluated on its principal branch (branch cut $(-\infty, 0]$), never crossed since $\operatorname{Im}(c_\ell(\omega - z_0)) = -c_\ell\eta < 0$. With $u_1 = (\omega_{\min}-E)/\eta$ and $u_2 = (\omega_{\max}-E)/\eta$,
$$
\|K_{\mathrm{Re}}\|_{L^2}^2 = \frac{1}{2\eta}\left[\arctan u - \frac{u}{1+u^2}\right]_{u_1}^{u_2},
\qquad
\|K_{\mathrm{Im}}\|_{L^2}^2 = \frac{1}{2\eta}\left[\arctan u + \frac{u}{1+u^2}\right]_{u_1}^{u_2}.
$$
2. *(Exact nonlinear minimax optimality.)* The HLT/Tikhonov estimator $\hat{H}_\star(y) = g_\star^\top y$, where $g_\star = (G^{(m)} + \lambda I_m)^{-1} b_s$, is **minimax-optimal over all (linear or nonlinear) estimators** $\hat{H}: \mathbb{R}^m \to \mathbb{R}$ on $\mathcal{E}(M, \delta)$, achieving the exact minimax risk
$$
R_s(m, M, \delta)
\equiv \inf_{\hat{H}} \sup_{(\rho,\xi)\in\mathcal{E}(M,\delta)} \bigl|\hat{H}(\mathcal{L}_m\rho + \xi) - \langle K_s, \rho\rangle\bigr|
= M\,r_s(m, \lambda),
$$
where
$$
r_s(m, \lambda)
= \sqrt{\|K_s\|_{L^2}^2 - b_s^\top (G^{(m)} + \lambda I_m)^{-1} b_s}
= \sqrt{\|K_s - \mathcal{L}_m^* g_\star\|_{L^2}^2 + \lambda \|g_\star\|_2^2}.
$$
On the decoupled product box $\|\rho\|_{L^2} \le M$, $\|\xi\|_2 \le \delta$, every estimator satisfies $\inf_{\hat{H}} \sup |\hat{H} - \langle K_s,\rho\rangle| \ge \frac{M}{\sqrt{2}}\,r_s(m, \delta^2/M^2)$.

**Proof.**
*Part 1:* Substituting $t = c_\ell(\omega - z_0)$ transforms $\int_{\omega_{\min}}^{\omega_{\max}} e^{-c_\ell\omega}/(\omega - z_0)\,d\omega$ directly to $e^{-c_\ell z_0}\int_{c_\ell(\omega_{\min}-z_0)}^{c_\ell(\omega_{\max}-z_0)} t^{-1}e^{-t}\,dt = e^{-c_\ell z_0}[E_1(c_\ell(\omega_{\min}-z_0)) - E_1(c_\ell(\omega_{\max}-z_0))]$, since the straight segment lies strictly in $\{\operatorname{Im} t < 0\}$, away from the branch cut $(-\infty, 0]$. For the $L^2$ norms, set $u = (\omega - E)/\eta$ and integrate $\frac{d}{du}\bigl(\arctan u \mp \frac{u}{1+u^2}\bigr) = \frac{1}{1+u^2} \mp \frac{1-u^2}{(1+u^2)^2} = \frac{2u^2}{(1+u^2)^2}$ (for $-$) or $\frac{2}{(1+u^2)^2}$ (for $+$).

*Part 2, upper bound:* For any $g \in \mathbb{R}^m$ and $(\rho, \xi) \in \mathcal{E}(M, \delta)$,
$$
|g^\top(\mathcal{L}_m\rho + \xi) - \langle K_s, \rho\rangle|
= |\langle \mathcal{L}_m^* g - K_s, \rho\rangle + \langle g, \xi\rangle|
\le \sqrt{M^2\|\mathcal{L}_m^* g - K_s\|_{L^2}^2 + \delta^2\|g\|_2^2}
$$
by Cauchy–Schwarz on $L^2(\Omega)\oplus\mathbb{R}^m$ equipped with norm $\sqrt{\|\rho\|^2/M^2 + \|\xi\|^2/\delta^2}$. Minimizing the quadratic $\|K_s - \mathcal{L}_m^* g\|_{L^2}^2 + \lambda\|g\|_2^2 = \|K_s\|_{L^2}^2 - 2g^\top b_s + g^\top(G^{(m)} + \lambda I_m)g$ gives the unique minimizer $g_\star = (G^{(m)} + \lambda I_m)^{-1} b_s$ and the exact identity
$$
\|K_s - \mathcal{L}_m^* g_\star\|_{L^2}^2 + \lambda\|g_\star\|_2^2
= \|K_s\|_{L^2}^2 - b_s^\top (G^{(m)} + \lambda I_m)^{-1} b_s = r_s(m,\lambda)^2.
$$

*Part 2, lower bound:* Consider the noiseless-observation collision pair $(\rho_+, \xi_+) = (+v, -\mathcal{L}_m v)$ and $(\rho_-, \xi_-) = (-v, +\mathcal{L}_m v)$ for any $v \in L^2(\Omega)$ satisfying $\frac{\|v\|_{L^2}^2}{M^2} + \frac{\|\mathcal{L}_m v\|_2^2}{\delta^2} \le 1$. Both lie in $\mathcal{E}(M, \delta)$ and both produce the identical data vector $y = 0$. Therefore, for **any** estimator $\hat{H}$,
$$
\max_{\pm} \bigl|\hat{H}(0) - \langle K_s, \pm v\rangle\bigr|
= |\hat{H}(0)| + |\langle K_s, v\rangle| \ge |\langle K_s, v\rangle|.
$$
Maximizing $|\langle K_s, v\rangle|$ over $\langle v, (I + \lambda^{-1}\mathcal{L}_m^*\mathcal{L}_m)v\rangle \le M^2$ gives
$$
\sup_v |\langle K_s, v\rangle|^2 = M^2 \bigl\langle K_s, (I + \lambda^{-1}\mathcal{L}_m^*\mathcal{L}_m)^{-1} K_s\bigr\rangle.
$$
By the operator Woodbury identity,
$$
(I + \lambda^{-1}\mathcal{L}_m^*\mathcal{L}_m)^{-1}
= I - \mathcal{L}_m^*(\lambda I_m + \mathcal{L}_m\mathcal{L}_m^*)^{-1}\mathcal{L}_m
= I - \mathcal{L}_m^*(G^{(m)} + \lambda I_m)^{-1}\mathcal{L}_m.
$$
(Directly verifiable: $(I + \lambda^{-1}\mathcal{L}_m^*\mathcal{L}_m)(I - \mathcal{L}_m^*(G+\lambda I)^{-1}\mathcal{L}_m) = I + \lambda^{-1}\mathcal{L}_m^*[I - (\lambda I + G)(G+\lambda I)^{-1}]\mathcal{L}_m = I$.) Applying $\langle K_s, \cdot\,K_s\rangle$ yields $M^2(\|K_s\|_{L^2}^2 - b_s^\top (G^{(m)} + \lambda I_m)^{-1} b_s) = M^2 r_s(m,\lambda)^2$. Thus upper and lower bounds coincide exactly. For the product box, replacing $v$ by $v/\sqrt{2}$ ensures $\|v/\sqrt{2}\|_{L^2} \le M$ and $\|\mathcal{L}_m v/\sqrt{2}\|_2 \le \delta$, giving the factor $1/\sqrt{2}$. $\blacksquare$

### Certified Relative Minimax Errors $r_s(m,\lambda)/\|K_s\|_{L^2}$ (`verify.py`, `THM2A_MINIMAX`)

At $E = 1.0$ (on resonance), format is `(Re, Im)`:

| $\eta$ | $m$ | $\|K_{\mathrm{Re}}\|, \|K_{\mathrm{Im}}\|$ | $\lambda = 10^{-4}$ | $\lambda = 10^{-8}$ | $\lambda = 10^{-11}$ | $\lambda = 10^{-16}$ | $\lambda = 10^{-24}$ | $\lambda = 10^{-32}$ |
|---|---|---|---|---|---|---|---|---|
| 0.01 | 8 | $[12.46870,12.46871]$, $[12.53313,12.53314]$ | $[0.97246,0.97247]$, $[0.96955,0.96956]$ | $[0.95628,0.95629]$, $[0.95438,0.95439]$ | $[0.95095,0.95096]$, $[0.94113,0.94114]$ | $[0.93868,0.93869]$, $[0.93699,0.93700]$ | $[0.93867,0.93868]$, $[0.93699,0.93700]$ | $[0.93867,0.93868]$, $[0.93699,0.93700]$ |
| 0.01 | 20 | $[12.46870,12.46871]$, $[12.53313,12.53314]$ | $[0.96790,0.96791]$, $[0.96365,0.96366]$ | $[0.94421,0.94422]$, $[0.94206,0.94207]$ | $[0.92966,0.92967]$, $[0.92798,0.92799]$ | $[0.90953,0.90954]$, $[0.90733,0.90734]$ | $[0.88750,0.88751]$, $[0.87881,0.87882]$ | $[0.86692,0.86693]$, $[0.85836,0.85837]$ |
| 0.05 | 8 | $[5.45960,5.45961]$, $[5.60488,5.60489]$ | $[0.87030,0.87031]$, $[0.85687,0.85688]$ | $[0.80068,0.80069]$, $[0.79142,0.79143]$ | $[0.77764,0.77765]$, $[0.73854,0.73855]$ | $[0.72922,0.72923]$, $[0.72188,0.72189]$ | $[0.72918,0.72919]$, $[0.72187,0.72188]$ | $[0.72918,0.72919]$, $[0.72187,0.72188]$ |
| 0.05 | 20 | $[5.45960,5.45961]$, $[5.60488,5.60489]$ | $[0.85077,0.85078]$, $[0.83104,0.83105]$ | $[0.75085,0.75086]$, $[0.74256,0.74257]$ | $[0.69507,0.69508]$, $[0.68820,0.68821]$ | $[0.62302,0.62303]$, $[0.61499,0.61500]$ | $[0.55099,0.55100]$, $[0.52418,0.52419]$ | $[0.49003,0.49004]$, $[0.46585,0.46586]$ |
| 0.10 | 20 | $[3.75589,3.75590]$, $[3.96270,3.96271]$ | $[0.72681,0.72682]$, $[0.69108,0.69109]$ | $[0.56482,0.56483]$, $[0.55274,0.55275]$ | $[0.48434,0.48435]$, $[0.47423,0.47424]$ | $[0.38949,0.38950]$, $[0.37856,0.37857]$ | $[0.30448,0.30449]$, $[0.27492,0.27493]$ | $[0.24064,0.24065]$, $[0.21736,0.21737]$ |
| 0.18 | 20 | $[2.67335,2.67336]$, $[2.95147,2.95148]$ | $[0.57058,0.57059]$, $[0.51634,0.51635]$ | $[0.36044,0.36045]$, $[0.34722,0.34723]$ | $[0.27348,0.27349]$, $[0.26323,0.26324]$ | $[0.18569,0.18570]$, $[0.17505,0.17506]$ | $[0.11921,0.11922]$, $[0.09824,0.09825]$ | $[0.07749,0.07750]$, $[0.06499,0.06500]$ |
| 0.30 | 20 | $[1.92537,1.92538]$, $[2.27949,2.27950]$ | $[0.40717,0.40718]$, $[0.33843,0.33844]$ | $[0.18798,0.18799]$, $[0.17690,0.17691]$ | $[0.11828,0.11829]$, $[0.11190,0.11191]$ | $[0.06323,0.06324]$, $[0.05631,0.05632]$ | $[0.03026,0.03027]$, $[0.02138,0.02139]$ | $[0.01428,0.01429]$, $[0.01131,0.01132]$ |
| 0.50 | 20 | $[1.31517,1.31518]$, $[1.74623,1.74624]$ | $[0.24886,0.24887]$, $[0.17844,0.17845]$ | $[0.07067,0.07068]$, $[0.06163,0.06164]$ | $[0.03214,0.03215]$, $[0.02935,0.02936]$ | $[0.01173,0.01174]$, $[0.00943,0.00944]$ | $[0.00332,0.00333]$, $[0.00200,0.00201]$ | $[0.00084,0.00085]$, $[0.00078,0.00079]$ |

(Off-pole check at $m=20, \eta=0.05, \lambda=10^{-11}$: $E=0.6$ gives rel Re $[0.60546, 0.60547]$, rel Im $[0.57593, 0.57594]$; $E=1.5$ gives rel Re $[0.75633, 0.75634]$, rel Im $[0.75321, 0.75322]$. Even at $\lambda = 10^{-40}$ — requiring correlator precision $\delta/M = 10^{-20}$ — at $E=1.0, \eta=0.05, m=20$, the certified relative minimax error remains $[0.45698, 0.45699]$ (Re) and $[0.42984, 0.42985]$ (Im), strictly $> 30\%$.)

**Model-class restriction and heuristic RMS scale calibration (`THM2A_CHI2`, `THM2A_RHO_CALIB`).** Theorem 2(a) is a **deterministic worst-case** bound over the entire signed-$L^2(\Omega)$ ellipsoid $\mathcal{E}(M, \delta)$ (requiring a deterministic noise bound $\|\xi\|_2 \le \delta$ and leaving strictly positive room for noise when $\|\rho\|_{L^2} < M$) for the unweighted synthetic forward operator $\mathcal{L}_m$ and bare resolvent $K_s$. It does **not** predict the pointwise error of the single positive, noiseless ($\xi = 0$) benchmark function $\rho(\omega; x)$ at an arbitrary sampled $\lambda$.

For reference only, evaluating the heuristic RMS-scale ratio $\lambda_{\mathrm{RMS}} \equiv m\sigma^2 / \|\rho(\cdot; x)\|_{L^2}^2$ at $\sigma = 10^{-5}$ gives:
- $x = 0$ ($\gamma = 0.01$): $\|\rho\|_{L^2} \in [3.991603, 3.991604]$, $\lambda_{\mathrm{RMS}}(m=8) \in [5.0210, 5.0211]\times 10^{-11}$, $\lambda_{\mathrm{RMS}}(m=20) \in [1.2552, 1.2553]\times 10^{-10}$.
- $x = 0.5$ ($\gamma = 0.03$): $\|\rho\|_{L^2} \in [2.307739, 2.307740]$, $\lambda_{\mathrm{RMS}}(m=8) \in [1.5021, 1.5022]\times 10^{-10}$, $\lambda_{\mathrm{RMS}}(m=20) \in [3.7554, 3.7555]\times 10^{-10}$.
- $x = 1$ ($\gamma = 0.05$): $\|\rho\|_{L^2} \in [1.790699, 1.790700]$, $\lambda_{\mathrm{RMS}}(m=8) \in [2.4948, 2.4949]\times 10^{-10}$, $\lambda_{\mathrm{RMS}}(m=20) \in [6.2371, 6.2372]\times 10^{-10}$.

Two caveats are essential:
1. Under $\xi \sim \mathcal{N}(0, \sigma^2 I_m)$, $\delta = \sqrt{m}\,\sigma$ is only the Gaussian **RMS** norm $(\mathbb{E}\|\xi\|_2^2)^{1/2}$, **not** a deterministic noise bound: $\mathbb{P}(\|\xi\|_2 > \sqrt{m}\,\sigma) = 0.4335$ ($m=8$), $0.4457$ ($m=12$), $0.4530$ ($m=16$), and $0.4579$ ($m=20$), while the 99%-quantile radius $\delta_{0.99}/\sigma = \sqrt{\chi^2_{m,0.99}}$ is $4.4822$ ($m=8$), $5.1203$ ($m=12$), $5.6568$ ($m=16$), and $6.1291$ ($m=20$) (`THM2A_CHI2`).
2. Setting $M = \|\rho\|_{L^2}$ inside the **joint ellipsoid** $\mathcal{E}(M, \delta)$ leaves **zero room for noise** ($\|\rho\|_{L^2}^2/M^2 = 1 \implies \xi = 0$). Accommodating both $\rho$ and a nonzero noise bound $\|\xi\|_2 \le \delta_0$ requires enlarging the ellipsoid, e.g., $M = \sqrt{2}\,\|\rho\|_{L^2}$ and $\delta = \sqrt{2}\,\delta_0$ (which preserves $\delta^2/M^2 = \delta_0^2/\|\rho\|_{L^2}^2$ while increasing the minimax risk by $\sqrt{2}$; verified for $\delta_0 = \sqrt{m}\sigma$ in `verify.py`).

Consequently, although the benchmark's log-uniform sweep $\lambda \in [10^{-11}, 10^{-4}]$ **contains** the heuristic values $\lambda_{\mathrm{RMS}} \in [5.0210\times 10^{-11}, 6.2372\times 10^{-10}]$, **the archived benchmark errors do not exclude bad ridge tuning on individual rows.** Each row uses a single random draw of $\lambda$, not an optimally tuned value; in **task 0, row 2261** ($x=0.16616718438$, $E=0.44695171147$, $\eta=0.040891499593$, archived $\lambda=3.6417486225\times 10^{-5}$), changing $\lambda$ alone to $10^{-8}$ reduces $|\mathrm{Im\_fit} - \mathrm{Im\_truth}|/\mathrm{Im\_noise}$ from $632.8959$ (`arb`: $[632.9005, 632.9006]$) to **$0.2968$** (`arb`: $[0.2981, 0.2982]$), with bias dropping from $+0.9271$ to $+0.00441$ and hypothetical noise rising only to $0.01485$ (details in Theorem 4, `THM4_TUNE`). What Theorem 2(a) genuinely establishes is that *within the signed-$L^2(\Omega)$ ellipsoid $\mathcal{E}(M, \delta)$*, no estimator or choice of $\lambda$ can reduce the worst-case risk below $M\,r_s(m, \delta^2/M^2)$.

**Remark on physical HLT (`arXiv:2508.03655v2`, Eqs. (134), (138)–(141)).** In [1, Eqs. (138)–(140)], the physical HLT reconstruction minimizes $W_{R,I}^{\beta, E_{\mathrm{th}}}[\boldsymbol{g}] = A_{R,I}^{\beta, E_{\mathrm{th}}}[\boldsymbol{g}]/A_{R,I}^{\beta, E_{\mathrm{th}}}[\boldsymbol{0}] + \lambda B[\boldsymbol{g}]$, where for any lower integration limit $E_0 \in \{E_{\mathrm{th}}, E^*\}$ (with $E_{\mathrm{th}} \le E^*$, $\beta = 1.99 < 2$, and SPD $\Sigma_{n_1 n_2} = \mathrm{Cov}(an_1, an_2)$) we define
$$
A_{R,I}^{\beta, E_0}[\boldsymbol{g}] = \int_{E_0}^\infty dE\,e^{\beta a E}\left|\sum_{n=1}^{n_{\max}} g_n e^{-aEn} - K_\varepsilon^{\mathrm{latt};R,I}(E, m)\right|^2,
\qquad
B[\boldsymbol{g}] = \frac{1}{\widetilde{C}(0)^2}\,\boldsymbol{g}^\top \Sigma\,\boldsymbol{g},
$$
with the three-times-subtracted discrete kernel $K_\varepsilon^{\mathrm{latt}}$ obtained by applying $(x - i\varepsilon)^{-1} \to a/\sinh(a(x - i\varepsilon))$ (Eq. (141)) to Eq. (134). Note that Eq. (141) applied termwise decays as $O(e^{-aE})$ as $E \to \infty$ (the four leading exponentials do not cancel; verified in `verify.py`), so $e^{\beta a E}|K_\varepsilon^{\mathrm{latt};R,I}|^2 = O(e^{(\beta - 2)aE})$ is integrable on $[E_0, \infty)$ precisely for $\beta < 2$ (whereas the un-discretized continuum kernel $O(E^{-4})$ would diverge against $e^{\beta a E}$ without an upper UV cutoff).

For either $E_0 \in \{E_{\mathrm{th}}, E^*\}$, introduce the weighted Hilbert space $L^2_w([E_0, \infty))$ with inner product $\langle u, v\rangle_{w, E_0} = \int_{E_0}^\infty e^{-\beta a E} u(E) v(E)\,dE$ and norm $\|\tilde{\rho}\|_{L^2_w([E_0,\infty))}^2 = \int_{E_0}^\infty e^{-\beta a E}|\tilde{\rho}(E)|^2\,dE$ ($\tilde{\rho} = \rho/(2\pi)$), the forward operator $(\mathcal{L}_{E_0}\tilde{\rho})_n = \int_{E_0}^\infty e^{-aEn}\tilde{\rho}(E)\,dE$ with adjoint $(\mathcal{L}_{E_0}^*\boldsymbol{g})(E) = e^{\beta a E}\sum_{n=1}^{n_{\max}} g_n e^{-aEn}$, the Riesz representer $\psi_{R,I}(E) = e^{\beta a E} K_\varepsilon^{\mathrm{latt};R,I}(E, m)$ (satisfying $\|\psi_{R,I}\|_{L^2_w([E_0,\infty))}^2 = A_{R,I}^{\beta, E_0}[\boldsymbol{0}] > 0$ for real components $R, I$), and the correlated joint ellipsoid
$$
\mathcal{E}_{\mathrm{HLT}}^{(E_0)}(M, \delta) = \left\{(\tilde{\rho}, \xi) \in L^2_w([E_0, \infty)) \times \mathbb{R}^{n_{\max}} : \frac{\|\tilde{\rho}\|_{L^2_w([E_0,\infty))}^2}{M^2} + \frac{\xi^\top \Sigma^{-1}\xi}{\delta^2} \le 1\right\}.
$$
Define the corresponding Gram matrix and kernel projection with lower limit $E_0$ (both convergent for all $n, n_1, n_2 \ge 1$ because $n_1 + n_2 - \beta \ge 2 - \beta > 0$ and $n + 1 - \beta \ge 2 - \beta > 0$):
$$
G^{(\beta, E_0)}_{n_1 n_2} = \int_{E_0}^\infty e^{-(n_1 + n_2 - \beta)aE}\,dE = \frac{e^{-(n_1 + n_2 - \beta)aE_0}}{(n_1 + n_2 - \beta)a},
\qquad
\bigl(b_{R,I}^{(\beta, E_0)}\bigr)_n = \int_{E_0}^\infty e^{-(n - \beta)aE} K_\varepsilon^{\mathrm{latt};R,I}(E, m)\,dE.
$$
By the same Cauchy–Schwarz upper bound and collision-pair lower bound with the generalized operator Woodbury identity
$$
\Bigl(I + \frac{M^2}{\delta^2}\mathcal{L}_{E_0}^*\Sigma^{-1}\mathcal{L}_{E_0}\Bigr)^{-1}
= I - \mathcal{L}_{E_0}^*\Bigl(G^{(\beta, E_0)} + \frac{\delta^2}{M^2}\Sigma\Bigr)^{-1}\mathcal{L}_{E_0},
$$
the unnormalized objective $A_{R,I}^{\beta, E_0}[\boldsymbol{g}] + \frac{\delta^2}{M^2}\,\boldsymbol{g}^\top \Sigma\,\boldsymbol{g}$ — equivalently, the normalized functional
$$
W_{R,I}^{\beta, E_0}[\boldsymbol{g}] = \frac{A_{R,I}^{\beta, E_0}[\boldsymbol{g}]}{A_{R,I}^{\beta, E_0}[\boldsymbol{0}]} + \lambda B[\boldsymbol{g}]
= \frac{1}{A_{R,I}^{\beta, E_0}[\boldsymbol{0}]}\left(A_{R,I}^{\beta, E_0}[\boldsymbol{g}] + \frac{\lambda\,A_{R,I}^{\beta, E_0}[\boldsymbol{0}]}{\widetilde{C}(0)^2}\,\boldsymbol{g}^\top \Sigma\,\boldsymbol{g}\right)
$$
at the $E_0$-normalized regularization parameter $\lambda_{\mathrm{eff}}(E_0) = \delta^2\widetilde{C}(0)^2/(M^2 A_{R,I}^{\beta, E_0}[\boldsymbol{0}])$ — is uniquely minimized by $\boldsymbol{g}_\star^{(E_0)} = \bigl(G^{(\beta, E_0)} + \frac{\delta^2}{M^2}\Sigma\bigr)^{-1} b_{R,I}^{(\beta, E_0)}$ and is exact minimax-optimal over all estimators on $\mathcal{E}_{\mathrm{HLT}}^{(E_0)}(M, \delta)$, with exact minimax risk
$$
R_{R,I}^{\mathrm{HLT}}(E_0; M, \delta)
= M\sqrt{A_{R,I}^{\beta, E_0}[\boldsymbol{0}] - \bigl(b_{R,I}^{(\beta, E_0)}\bigr)^\top \Bigl(G^{(\beta, E_0)} + \frac{\delta^2}{M^2}\Sigma\Bigr)^{-1} b_{R,I}^{(\beta, E_0)}}.
$$
In particular, the two integration limits play distinct roles whenever $E_{\mathrm{th}} < E^*$:
1. **Fixed-support class ($\tilde{\rho}$ vanishing on $[E_{\mathrm{th}}, E^*)$, i.e., $\mathcal{E}_{\mathrm{HLT}}^{(E^*)}(M, \delta)$):** Exact minimax optimality requires $E_0 = E^*$ throughout — in the residual norm $A_{R,I}^{\beta, E^*}$, the Gram matrix $G^{(\beta, E^*)}$, the kernel projection $b_{R,I}^{(\beta, E^*)}$, and the normalization of $\lambda$: for $W_{R,I}^{\beta, E^*}$ the optimal parameter is $\lambda_{\mathrm{eff}}(E^*) = \delta^2\widetilde{C}(0)^2/(M^2 A_{R,I}^{\beta, E^*}[\boldsymbol{0}]) = \bigl(A_{R,I}^{\beta, E_{\mathrm{th}}}[\boldsymbol{0}]/A_{R,I}^{\beta, E^*}[\boldsymbol{0}]\bigr)\lambda_{\mathrm{eff}}(E_{\mathrm{th}})$ (strictly larger than $\lambda_{\mathrm{eff}}(E_{\mathrm{th}})$ whenever $K_\varepsilon^{\mathrm{latt};R,I}$ is not identically zero a.e. on $[E_{\mathrm{th}}, E^*)$). Equivalently, if the original $E_{\mathrm{th}}$-normalized denominator is kept in $A_{R,I}^{\beta, E^*}[\boldsymbol{g}]/A_{R,I}^{\beta, E_{\mathrm{th}}}[\boldsymbol{0}] + \lambda B[\boldsymbol{g}]$, the matching parameter remains $\lambda_{\mathrm{eff}}(E_{\mathrm{th}})$, keeping the unnormalized penalty $\lambda A^{\beta,\mathrm{norm}}[\boldsymbol{0}]/\widetilde{C}(0)^2 = \delta^2/M^2$ invariant.
2. **Larger class supported on $[E_{\mathrm{th}}, \infty)$ ($\mathcal{E}_{\mathrm{HLT}}^{(E_{\mathrm{th}})}(M, \delta)$):** The $E_{\mathrm{th}}$-integrated formula $R_{R,I}^{\mathrm{HLT}}(E_{\mathrm{th}}; M, \delta)$ (with $W_{R,I}^{\beta, E_{\mathrm{th}}}$ at $\lambda_{\mathrm{eff}}(E_{\mathrm{th}})$) is exact on this larger class. Because extending any $\tilde{\rho} \in L^2_w([E^*, \infty))$ by zero on $[E_{\mathrm{th}}, E^*)$ embeds $\mathcal{E}_{\mathrm{HLT}}^{(E^*)}(M, \delta)$ isometrically into $\mathcal{E}_{\mathrm{HLT}}^{(E_{\mathrm{th}})}(M, \delta)$ without changing $\mathcal{L}\tilde{\rho}$ or $\int K_\varepsilon^{\mathrm{latt};R,I}\tilde{\rho}\,dE$ (equivalently, $A_{R,I}^{\beta, E^*}[\boldsymbol{g}] \le A_{R,I}^{\beta, E_{\mathrm{th}}}[\boldsymbol{g}]$ for all $\boldsymbol{g} \in \mathbb{R}^{n_{\max}}$), the $E_{\mathrm{th}}$ formula provides an **upper bound** on the fixed-support class's minimax risk:
$$
R_{R,I}^{\mathrm{HLT}}(E^*; M, \delta) \le R_{R,I}^{\mathrm{HLT}}(E_{\mathrm{th}}; M, \delta),
$$
with strict inequality whenever the optimal $E_{\mathrm{th}}$ residual $\sum_{n=1}^{n_{\max}} (g_\star^{(E_{\mathrm{th}})})_n e^{-aEn} - K_\varepsilon^{\mathrm{latt};R,I}(E, m)$ is not identically zero a.e. on $[E_{\mathrm{th}}, E^*)$.

The generalized Woodbury identity on both spaces, the $\lambda_{\mathrm{eff}}(E^*)$ versus $\lambda_{\mathrm{eff}}(E_{\mathrm{th}})$ normalization shift, and the strict inequality $R(E^*) < R(E_{\mathrm{th}})$ are verified in exact rational arithmetic on a discrete weighted/correlated toy model in `verify.py` (`hlt_woodbury_exact`, `THM2A_HLT_TOY`). Because neither the measured lattice covariance $\Sigma = \mathrm{Cov}(an_1, an_2)$ nor a certified bound $M$ on $\|\tilde{\rho}\|_{L^2_w}$ is provided in [1], **we make no quantitative minimax claim for physical HLT**; all numerical values in the table above apply strictly to the synthetic unweighted iid model class.

---

### Part (b): Positivity-Constrained Indistinguishability (Chebyshev–Lobatto Probability Measures)

Fix an even integer $p \ge 2$ and half-width $\Delta > 0$ such that $[1 - \Delta, 1 + \Delta] \subset [\omega_{\min}, \omega_{\max}]$. Set $z_{\mathrm{lo}} = e^{-\Delta\tau(1+\Delta)}$, $z_{\mathrm{hi}} = e^{-\Delta\tau(1-\Delta)}$, $z_0 = \frac{1}{2}(z_{\mathrm{lo}} + z_{\mathrm{hi}})$, and $r = \frac{1}{2}(z_{\mathrm{hi}} - z_{\mathrm{lo}})$. Define the $p+1$ Chebyshev–Lobatto nodes and weights
$$
x_k = \cos\!\left(\frac{\pi k}{p}\right), \qquad
z_k = z_0 + r x_k, \qquad
\omega_k = -\frac{1}{\Delta\tau}\ln z_k, \qquad
w_k = \frac{(-1)^k c_k}{p}
\quad (k = 0,\dots,p),
$$
where $c_0 = c_p = \frac{1}{2}$ and $c_k = 1$ for $1 \le k \le p-1$. Define the two discrete measures
$$
\mu_+ = 2 \sum_{k:\,w_k > 0} w_k\,\delta_{\omega_k},
\qquad
\mu_- = 2 \sum_{k:\,w_k < 0} (-w_k)\,\delta_{\omega_k}.
$$

**Statement.**
1. Both $\mu_+$ and $\mu_-$ are **non-negative probability measures** supported on $[1 - \Delta, 1 + \Delta]$ ($\int d\mu_\pm = 1$), with $\mu_+ - \mu_- = 2\sum_{k=0}^p w_k\delta_{\omega_k}$.
2. All Laplace moments for $0 \le j \le p - 1$ cancel identically: $\int z^j\,d(\mu_+ - \mu_-) = 0$ (so $C_\ell(\mu_+) = C_\ell(\mu_-)$ identically for all $0 \le \ell \le p - 2$).
3. For every $\ell \ge p - 1$ (setting $n = \ell + 1 \ge p$),
$$
\bigl|C_\ell(\mu_+) - C_\ell(\mu_-)\bigr|
\le 2\binom{n}{p} r^p (z_0 + r)^{n - p},
$$
with exact equality $|C_{p-1}(\mu_+) - C_{p-1}(\mu_-)| = 4(r/2)^p$ at $n = p$.
4. Under iid Gaussian noise $\xi \sim \mathcal{N}(0, \sigma^2 I_m)$ in the synthetic unweighted Laplace model, **every** estimator $\hat{H}$ (linear or nonlinear, including Bayesian, maximum-entropy, neural-network, or causal-bootstrap estimators) obeys the exact **worst-case** Le Cam two-point failure lower bound **over the constructed pair $\{\mu_+, \mu_-\}$**:
$$
\sup_{\mu \in \{\mu_+, \mu_-\}} \mathbb{P}\!\left(\bigl|\hat{H}(C(\mu) + \xi) - H_s(\mu)\bigr| \ge \frac{|\Delta H_s|}{2}\right)
\ge \frac{1}{2}\left(1 - \operatorname{erf}\!\left(\frac{\|\Delta C\|_2}{2\sqrt{2}\,\sigma}\right)\right),
$$
where $\Delta C = C(\mu_+) - C(\mu_-) \in \mathbb{R}^m$ and $\Delta H_s = \int K_s\,d(\mu_+ - \mu_-)$.

**Proof.**
Because $p$ is even, $\sum_{k:\,k\text{ even}} c_k = \frac{1}{2} + (\frac{p}{2} - 1) + \frac{1}{2} = \frac{p}{2}$ and $\sum_{k:\,k\text{ odd}} c_k = \frac{p}{2}$, so $\sum_{w_k>0} w_k = \frac{1}{2}$ and $\sum_{w_k<0} (-w_k) = \frac{1}{2}$, proving Part 1. For Part 2, note $(-1)^k = T_p(x_k)$, so discrete Chebyshev–Lobatto orthogonality gives
$$
L(T_s) \equiv \sum_{k=0}^p w_k T_s(x_k)
= \frac{1}{2p}\sum_{k=0}^p c_k\left[\cos\frac{\pi k(s+p)}{p} + \cos\frac{\pi k(s-p)}{p}\right]
= \begin{cases} 1 & \text{if } s \equiv p \pmod{2p}, \\ 0 & \text{otherwise.} \end{cases}
$$
Since every polynomial of degree $\le p - 1$ is a linear combination of $T_0, \dots, T_{p-1}$, $L(x^j) = 0$ for all $0 \le j \le p - 1$, and expanding $z^j = (z_0 + rx)^j$ proves Part 2. For Part 3, expanding $x^j$ in Chebyshev polynomials gives $x^j = \sum_{s=0}^j a_{j,s} T_s(x)$ with $a_{j,s} \ge 0$ and $\sum_{s=0}^j a_{j,s} = 1$ (since $(e^{i\theta} + e^{-i\theta})^j/2^j$ has non-negative binomial coefficients summing to $1$). Therefore $0 \le L(x^j) \le 1$ for all $j \ge p$, and $L(x^p) = a_{p,p} = 2^{1-p}$. By the binomial expansion and $\binom{n}{j} \le \binom{n}{p}\binom{n-p}{j-p}$ (equivalently $\binom{j}{p} \ge 1$) for $j \ge p$,
$$
|C_\ell(\mu_+) - C_\ell(\mu_-)|
= 2\left|\sum_{j=p}^n \binom{n}{j} z_0^{n-j} r^j L(x^j)\right|
\le 2\binom{n}{p} r^p \sum_{k=0}^{n-p} \binom{n-p}{k} z_0^{n-p-k} r^k
= 2\binom{n}{p} r^p (z_0 + r)^{n-p},
$$
with exact equality $2 \cdot r^p \cdot 2^{1-p} = 4(r/2)^p$ at $n = p$. For Part 4, the total variation distance between $\mathcal{N}(C(\mu_+), \sigma^2 I_m)$ and $\mathcal{N}(C(\mu_-), \sigma^2 I_m)$ is exactly $\mathrm{TV} = \operatorname{erf}\bigl(\|\Delta C\|_2/(2\sqrt{2}\sigma)\bigr)$; since the events $\{|\hat{H} - H_s(\mu_+)| < |\Delta H_s|/2\}$ and $\{|\hat{H} - H_s(\mu_-)| < |\Delta H_s|/2\}$ are disjoint, Le Cam's inequality yields $\max_\pm \mathbb{P}_\pm(\text{err} \ge |\Delta H_s|/2) \ge \frac{1}{2}(1 - \mathrm{TV})$. $\blacksquare$

### Certified Witnesses at $m = 20$, $\sigma = 10^{-5}$ (`verify.py`, `THM2B_CL`)

($\Delta H_{\mathrm{Im}}$ is evaluated on-pole at $E = 1.0$; because $K_{\mathrm{Re}}$ is odd about $E=1.0$, $\Delta H_{\mathrm{Re}}$ is evaluated at the off-pole peak $E = 1.0 + \eta$. The column "Le Cam LB (worst-case)" encloses the lower-bound formula $\frac{1}{2}(1 - \operatorname{erf}(\|\Delta C\|_2/(2\sqrt{2}\sigma)))$ for the supremum over the constructed pair $\{\mu_+, \mu_-\}$ under iid noise $\mathcal{N}(0, \sigma^2 I_{20})$.)

| $\Delta$ | $p$ | $\|\Delta C\|_2$ ($m=20$) | Le Cam LB (worst-case) | $|\Delta H_{\mathrm{Im}}(\eta=0.01)|$ | $|\Delta H_{\mathrm{Im}}(\eta=0.02)|$ | $|\Delta H_{\mathrm{Im}}(\eta=0.05)|$ | $|\Delta H_{\mathrm{Re}}(E=1.02,\eta=0.02)|$ |
|---|---|---|---|---|---|---|---|
| 0.05 | 6 | $[1.44915, 1.44916]\times 10^{-10}$ | $[0.499997, 0.499998]$ | $[26.1335, 26.1336]$ | $[7.2048, 7.2049]$ | $[0.2848, 0.2849]$ | $[4.0048, 4.0049]$ |
| 0.05 | 8 | $[3.17153, 3.17154]\times 10^{-14}$ | $[0.499999, 0.500000]$ | $[16.6202, 16.6203]$ | $[3.2731, 3.2732]$ | $[0.0487, 0.0488]$ | $[0.2896, 0.2897]$ |
| 0.05 | 10 | $[3.93171, 3.93172]\times 10^{-18}$ | $[0.499999, 0.500000]$ | $[10.8929, 10.8930]$ | $[1.4947, 1.4948]$ | $[0.0083, 0.0084]$ | $[0.9323, 0.9324]$ |
| 0.10 | 6 | $[9.39390, 9.39391]\times 10^{-9}$ | $[0.499812, 0.499813]$ | $[29.9004, 29.9005]$ | $[12.9215, 12.9216]$ | $[1.9829, 1.9830]$ | $[10.8112, 10.8113]$ |
| 0.10 | 8 | $[8.21736, 8.21737]\times 10^{-12}$ | $[0.499999, 0.500000]$ | $[21.3775, 21.3776]$ | $[8.1915, 8.1916]$ | $[0.7501, 0.7502]$ | $[7.4855, 7.4856]$ |
| 0.20 | 6 | $[6.32807, 6.32808]\times 10^{-7}$ | $[0.487379, 0.487380]$ | $[19.0310, 19.0311]$ | $[13.1462, 13.1463]$ | $[4.4261, 4.4262]$ | $[9.1737, 9.1738]$ |

At $(\Delta, p) = (0.10, 6)$, the two probability measures agree in synthetic Euclidean correlators to $\|\Delta C\|_2 < 9.4\times 10^{-9}$ (over $10^3\times$ below $\sigma = 10^{-5}$), yet for **every** estimator there exists at least one measure $\mu \in \{\mu_+, \mu_-\}$ (worst-case over the constructed pair) on which $|\hat{H}(C(\mu)+\xi) - H_{\mathrm{Im}}(\mu; 1.0, 0.02)| \ge 6.46$ with probability $\ge 0.499812$. Even positivity and exact mass normalization cannot rule out worst-case error across a narrow aperture in this synthetic iid model without prior spectral input ([2, Secs. 4.3–4.4, 5], [12]); applying this construction to physical HLT requires substituting the physical correlated covariance $\Sigma$ in place of $\sigma^2 I_m$ and evaluating the subtracted discrete kernel Eqs. (134), (141) on $[E^*, \infty)$.

---

## Theorem 3 — Exact Breit–Wigner Semigroup, $\varepsilon\to 0^+$ Extrapolation Obstruction, Subtracted Kernel Leakage, and Discrete $a/\sinh$ Distortion

**Statement.**
1. *(Exact Cauchy/Breit–Wigner semigroup and Taylor radius.)* For a Lorentzian resonance $\rho_{\mathrm{BW}}(\omega; \omega_0, \gamma) = \frac{\gamma}{\pi((\omega-\omega_0)^2 + \gamma^2)}$ ($\gamma > 0$) and $\eta > 0$,
$$
H_\eta^{\mathrm{BW}}(E; \omega_0, \gamma)
= \int_{-\infty}^{\infty} \frac{\rho_{\mathrm{BW}}(\omega; \omega_0, \gamma)}{\omega - E - i\eta}\,d\omega
= \frac{1}{\omega_0 - E - i(\gamma + \eta)}.
$$
Writing $z = \omega_0 - E - i\gamma$, the Taylor series in $\eta$ around $\eta = 0$ has **exact** radius of convergence
$$
R_{\mathrm{conv}}(E) = |z| = \sqrt{(E - \omega_0)^2 + \gamma^2},
$$
and for every degree $d \ge 0$ satisfies the exact geometric remainder identity
$$
H_\eta^{\mathrm{BW}}(E) - \sum_{k=0}^d \frac{(i\eta)^k}{z^{k+1}}
= \frac{(i\eta)^{d+1}}{z^{d+1}(z - i\eta)}.
$$
On resonance ($E = \omega_0$), $f(\eta) \equiv \operatorname{Im} H_\eta^{\mathrm{BW}}(\omega_0) = (\gamma + \eta)^{-1}$ is strictly decreasing and strictly convex on $[0, \infty)$. Consequently, for any two smearing values $0 < \eta_1 < \eta_2$, the secant extrapolant to $\eta = 0$ lies at or below the tangent extrapolant at $\eta_1$:
$$
L_{\mathrm{sec}}(0) \le L_{\mathrm{tan}}(0) = f(\eta_1) - \eta_1 f'(\eta_1)
= \frac{\gamma + 2\eta_1}{(\gamma + \eta_1)^2}
< \frac{2}{\gamma + \eta_1} < \frac{2}{\eta_1}.
$$
Hence **any** linear (secant or tangent) extrapolation from $\eta \ge \eta_1 > 0$ underestimates the physical peak $\gamma^{-1}$ by a factor strictly greater than $\eta_1/(2\gamma)$. On a finite interval $[\omega_{\min}, \omega_{\max}]$, setting $z_1 = E + i\eta$, $z_2 = \omega_0 + i\gamma$, and $\bar{z}_2 = \omega_0 - i\gamma$,
$$
\int_{\omega_{\min}}^{\omega_{\max}} \frac{\rho_{\mathrm{BW}}(\omega)}{\omega - z_1}\,d\omega
= \frac{1}{2\pi i}\bigl[I(z_1, z_2) - I(z_1, \bar{z}_2)\bigr],
\qquad
I(z_a, z_b) = \begin{cases}
\frac{1}{z_a - z_b}\Bigl[\operatorname{Log}(\omega - z_a) - \operatorname{Log}(\omega - z_b)\Bigr]_{\omega_{\min}}^{\omega_{\max}} & (z_a \ne z_b), \\
\Bigl[-\frac{1}{\omega - z_a}\Bigr]_{\omega_{\min}}^{\omega_{\max}} & (z_a = z_b),
\end{cases}
$$
where $\operatorname{Log}$ denotes the principal complex logarithm (branch cut $(-\infty, 0]$), evaluated as the **difference of two continuous logarithms** rather than the single principal logarithm of the ratio $(\omega - z_a)/(\omega - z_b)$.
2. *(Exact three-times-subtracted identity and finite-$\varepsilon$ leakage.)* With $u = E - i\varepsilon$ ([1, Sec. VII.A, Eq. (75); Sec. VIII.A, Eq. (134)]),
$$
K_\varepsilon(E, m) = \frac{1}{u - m} - \frac{3}{u} + \frac{3}{u + m} - \frac{1}{u + 2m}
= \frac{6m^3}{(u - m)u(u + m)(u + 2m)}.
$$
Although the three subtraction poles at $0, -m, -2m$ lie strictly below the physical threshold $E_{\mathrm{th}} > 0$, at finite $\varepsilon > 0$ they contribute nonzero imaginary and real leakage into $K_\varepsilon(E, m)$.
3. *(Exact discrete `a/sinh` kernel distortion.)* Replacing $(x - i\varepsilon)^{-1} \to a/\sinh(a(x - i\varepsilon))$ ([1, Sec. VIII.A, Eq. (141)]) gives the exact complex decomposition
$$
\frac{a}{\sinh(a(x - i\varepsilon))}
= \frac{a\bigl[\sinh(ax)\cos(a\varepsilon) + i\cosh(ax)\sin(a\varepsilon)\bigr]}{\sinh^2(ax) + \sin^2(a\varepsilon)},
$$
with small-$a$ expansion $\frac{1}{z} - \frac{a^2 z}{6} + \frac{7a^4 z^3}{360} + O(a^6)$ ($z = x - i\varepsilon$). On the pole ($x = 0$), the imaginary part is inflated by the exact factor $a\varepsilon/\sin(a\varepsilon)$ (diverging at $a\varepsilon = \pi$), and the real part vanishes identically at $\varepsilon = \pi/(2a)$ for all $x$.

**Proof.**
Part 1 follows by closing the contour in the lower half-plane, where the integrand encloses only the simple pole of $\rho_{\mathrm{BW}}$ at $\omega = \omega_0 - i\gamma$ (clockwise orientation), yielding $(-2\pi i)\frac{\gamma}{\pi(-2i\gamma)}\frac{1}{\omega_0 - i\gamma - E - i\eta} = \frac{1}{\omega_0 - E - i(\gamma+\eta)}$. The geometric identity follows from $\frac{1}{z-i\eta} = \frac{1}{z}\frac{1}{1 - i\eta/z} = \sum_{k=0}^d \frac{(i\eta)^k}{z^{k+1}} + \frac{(i\eta)^{d+1}}{z^{d+1}(z-i\eta)}$, and its pole lies at $\eta = -iz$, distance $|z| = \sqrt{(E-\omega_0)^2 + \gamma^2}$ from $0$. The finite-interval formula follows from partial fractions $\frac{\gamma}{\pi((\omega-\omega_0)^2+\gamma^2)} = \frac{1}{2\pi i}\bigl(\frac{1}{\omega-z_2} - \frac{1}{\omega-\bar{z}_2}\bigr)$ and $\frac{1}{(\omega-z_a)(\omega-z_b)} = \frac{1}{z_a-z_b}(\frac{1}{\omega-z_a}-\frac{1}{\omega-z_b})$. For $\omega \in [\omega_{\min}, \omega_{\max}]$, $\operatorname{Im}(\omega - z_1) = -\eta < 0$, $\operatorname{Im}(\omega - z_2) = -\gamma < 0$, and $\operatorname{Im}(\omega - \bar{z}_2) = +\gamma > 0$ never vanish, so $\operatorname{Log}(\omega - z_1)$, $\operatorname{Log}(\omega - z_2)$, and $\operatorname{Log}(\omega - \bar{z}_2)$ each stay strictly off $(-\infty, 0]$ and are individually holomorphic and continuous on $[\omega_{\min}, \omega_{\max}]$; differentiating $\operatorname{Log}(\omega - z_a) - \operatorname{Log}(\omega - z_b)$ recovers $\frac{1}{\omega - z_a} - \frac{1}{\omega - z_b}$. (By contrast, the single principal logarithm $\operatorname{Log}\!\bigl(\frac{\omega - z_1}{\omega - \bar{z}_2}\bigr)$ crosses $(-\infty, 0]$ because $z_1$ and $\bar{z}_2$ lie in opposite half-planes: at $(E, \omega_0, \gamma, \eta) = (1.0, 1.0, 0.01, 0.05)$ on $[0.1, 3.0]$, it jumps by $-2\pi i/(z_1 - \bar{z}_2)$ and incurs error $[104.719755, 104.719756]$, whereas the difference of two continuous logarithms matches `acb.integral` to $\le 3.565\times 10^{-24}$; `THM3_BRANCH_CUT`.) Parts 2 and 3 follow by elementary algebra (`sympy` and `arb` certified in `verify.py`). $\blacksquare$

### Certified Consequences for `arXiv:2508.03655v2` (`verify.py`, `THM3_*`)

Using the ETMC B64 ensemble parameters in [1, Sec. VIII, Table I and caption] ($a = 0.07948\,\mathrm{fm}$, $L/a = 64$, $m_\pi = 140.2(3)\,\mathrm{MeV}$ — note Table I's header prints `[GeV]` as a unit typo for $m_\pi$, and caption gives $m_K = 494.6\,\mathrm{MeV}$), Sec. VIII.A prose ($m_{\eta_{ss'}} = 689.9(5)\,\mathrm{MeV}$), physical $m_B = 5.280\,\mathrm{GeV}$, $\hbar c = 0.1973269804\,\mathrm{GeV\,fm}$, and the charmonium resonance table in [1, Sec. VIII.C, Table II]:
- **Lattice scales:** $a^{-1} \in [2.482724, 2.482725]\,\mathrm{GeV}$, $L = 64a \in [5.08671, 5.08673]\,\mathrm{fm} = [25.77812, 25.77813]\,\mathrm{GeV}^{-1}$, $\pi/(2a) \in [3.89985, 3.89986]\,\mathrm{GeV}$.
- **Finite-interval vs. full-line benchmark tail (`THM3_BW`):** At $E=1.0, \gamma=0.01, \eta=0.01$, $\operatorname{Im} H_\eta^{\mathrm{BW}} \in [49.999999, 50.000001]$ (full line) vs. $[49.999984, 49.999985]$ (on $[0.1, 3.0]$, $|$tail$| \in [1.5668, 1.5669]\times 10^{-3}$). At $E=1.0, \gamma=0.05, \eta=0.18$: $[4.347826, 4.347827]$ vs. $[4.346430, 4.346431]$ ($|$tail$| \in [7.7639, 7.7640]\times 10^{-3}$).
- **Charmonium resonance scales and extrapolation radius (`THM3_RES`, at $\vec{q} = 0$, $E_V = m_V + m_K$):**

| Resonance | $\gamma = \Gamma_V/2$ [MeV] | $E_V$ [GeV] | $R_{\mathrm{conv}}(m_B)$ [GeV] | Peak ratio $0.1\,\mathrm{GeV}/\gamma$ | Peak ratio $0.8\,\mathrm{GeV}/\gamma$ | $\varepsilon_{\min}(E_V)/\gamma$ |
|---|---|---|---|---|---|---|
| $J/\psi$ ($m_V=3.05\,\mathrm{GeV}$) | $[0.0464, 0.0466]$ | $[3.5445, 3.5447]$ | $[1.7354, 1.7355]$ | $[2150.5, 2150.6]$ | $[17204.3, 17204.4]$ | $[2092.4, 2092.5]$ |
| $\psi(2S)$ ($3.69\,\mathrm{GeV}$) | $[0.1469, 0.1471]$ | $[4.1845, 4.1847]$ | $[1.0954, 1.0955]$ | $[680.2, 680.3]$ | $[5442.1, 5442.2]$ | $[2838.7, 2838.8]$ |
| $\psi(3770)$ ($3.77\,\mathrm{GeV}$) | $[13.5999, 13.6001]$ | $[4.2645, 4.2647]$ | $[1.0154, 1.0155]$ | $[7.3, 7.4]$ | $[58.8, 58.9]$ | $[33.6, 33.7]$ |
| $\psi(4040)$ ($4.04\,\mathrm{GeV}$) | $[39.9999, 40.0001]$ | $[4.5345, 4.5347]$ | $[0.7464, 0.7465]$ | $[2.4, 2.6]$ | $[19.9, 20.1]$ | $[14.8, 14.9]$ |
| $\psi(4170)$ ($4.19\,\mathrm{GeV}$ in Table II) | $[34.9999, 35.0001]$ | $[4.6845, 4.6847]$ | $[0.5964, 0.5965]$ | $[2.8, 2.9]$ | $[22.8, 22.9]$ | $[19.0, 19.1]$ |

  (See also Nakamura et al. [14] for coupled-channel charmonium pole structures with widths/separations of tens to hundreds of MeV, highlighted in [2, Sec. 5].)
- **$\alpha$-dependent smearing windows (`THM3_WIN_CRIT`, `THM3_WINDOW`, `THM3_WIN_WITNESS`):** Under the scaling schedule $\varepsilon(m) = \alpha(|m - E_{\mathrm{th}}| + \delta)$ with $\alpha \in \{0.5, 0.6, 0.8, 1, 1.25, 1.5, 2\}$, $\delta = 0.15\,\mathrm{GeV}$ ([1, Sec. VIII.B, Eq. (143)]), and $\Delta_{\psi(2S)}(m) = |m - P|$ ([1, Sec. VIII.C, Eqs. (153)–(154)]), where $P = m_{\psi(2S)} + m_{K(\eta_{ss'})}$ ($P_K = 4.1846\,\mathrm{GeV}$, $E_{\mathrm{th}} = 3.5\,\mathrm{GeV}$; $P_{\eta_{ss'}} = 4.3799\,\mathrm{GeV}$, $E_{\mathrm{th}} = 3.7\,\mathrm{GeV}$) and $P_J = m_{J/\psi} + m_{K(\eta_{ss'})}$ ($P_{J,K} = 3.5446\,\mathrm{GeV}$, $P_{J,\eta_{ss'}} = 3.7399\,\mathrm{GeV}$, all at $\vec{q}=0$ from Table II):
  - **Above-$\psi(2S)$ branch ($m > P$):** $\varepsilon(m) < m - P \iff (1 - \alpha)m > P - \alpha(E_{\mathrm{th}} - \delta)$. Because $P > E_{\mathrm{th}}$ and $\delta > 0$, at $m = P$ one has $\varepsilon(P) = \alpha(P - E_{\mathrm{th}} + \delta) > 0$ and the slope $\frac{d}{dm}[\varepsilon(m) - (m - P)] = \alpha - 1 \ge 0$ for $\alpha \ge 1$, so **the upper branch is strictly empty for all $\alpha \ge 1$** (in particular $\alpha \in \{1, 1.25, 1.5, 2\}$). For $0 < \alpha < 1$, it is $m > m_{\mathrm{hi}}(\alpha) = \frac{P - \alpha(E_{\mathrm{th}} - \delta)}{1 - \alpha}$, which enters $[E_{\mathrm{th}}, 5.5]\,\mathrm{GeV}$ only for $\alpha < \frac{5.5 - P}{5.5 - E_{\mathrm{th}} + \delta}$ ($\in [0.6118, 0.6119]$ for $B\to K$, $[0.5744, 0.5745]$ for $B_s\to\eta_{ss'}$).
  - **Lower branch ($E_{\mathrm{th}} \le m < P$):** $\varepsilon(m) < P - m \iff (1 + \alpha)m < P + \alpha(E_{\mathrm{th}} - \delta) \iff m < m_{\mathrm{lo}}(\alpha) = \frac{P + \alpha(E_{\mathrm{th}} - \delta)}{1 + \alpha}$.
  - **Joint narrow-resonance gap criterion ($\varepsilon(m) < \min(|m - P_J|, |m - P|)$):** Below $P_J$, the window is empty whenever $\alpha \ge (P_J - E_{\mathrm{th}})/\delta$ ($\in [0.2973, 0.2974]$ for $B\to K$, $[0.2659, 0.2661]$ for $B_s\to\eta_{ss'}$), hence empty for all simulated $\alpha \ge 0.5$ (so the near-$J/\psi$ edge, including $m = E_{\mathrm{th}}$, fails the $J/\psi$ gap). **Between $J/\psi$ and $\psi(2S)$ ($P_J < m < P$), however, a non-empty sub-interval satisfies both narrow-resonance gaps** whenever $\alpha < \frac{P - P_J}{P + P_J - 2(E_{\mathrm{th}} - \delta)}$ ($\in [0.6218, 0.6219]$ for $B\to K$, $[0.6275, 0.6276]$ for $B_s\to\eta_{ss'}$), namely $m \in \bigl(\frac{P_J - \alpha(E_{\mathrm{th}}-\delta)}{1-\alpha},\, \frac{P + \alpha(E_{\mathrm{th}}-\delta)}{1+\alpha}\bigr)$. For example, at $\alpha = 0.5$ and $m = 3.8\,\mathrm{GeV}$ in $B\to K$, $\varepsilon = [0.2249, 0.2251]\,\mathrm{GeV}$ lies below both $\Delta_{J/\psi} \in [0.2553, 0.2555]\,\mathrm{GeV}$ and $\Delta_{\psi(2S)} \in [0.3845, 0.3847]\,\mathrm{GeV}$ (and at $\alpha = 0.5, m = 4.0\,\mathrm{GeV}$ in $B_s\to\eta_{ss'}$, $\varepsilon \in [0.2249, 0.2251]$ lies below $[0.2600, 0.2602]$ and $[0.3798, 0.3800]\,\mathrm{GeV}$).

| Channel | $\alpha$ | $\psi(2S)$ lower $m_{\mathrm{lo}}(\alpha)$ [GeV] | $\psi(2S)$ upper $m_{\mathrm{hi}}(\alpha)$ [GeV] | Joint $J/\psi$ & $\psi(2S)$ between-window [GeV] |
|---|---|---|---|---|
| $B\to K$ | $0.5$ | $[3.9063, 3.9065]$ | $[5.0191, 5.0193]$ | $([3.7391, 3.7393],\, [3.9063, 3.9065])$ |
| $B\to K$ | $0.6$ | $[3.8716, 3.8717]$ | $[5.4364, 5.4366]$ | $([3.8364, 3.8366],\, [3.8716, 3.8717])$ |
| $B\to K$ | $0.8$ | $[3.8136, 3.8137]$ | $[7.5229, 7.5231]$ ($>5.5$) | empty |
| $B\to K$ | $1, 1.25, 1.5, 2$ | $3.7673, 3.7209, 3.6838, 3.6282$ | empty | empty |
| $B_s\to\eta_{ss'}$ | $0.5$ | $[4.1032, 4.1033]$ | $[5.2097, 5.2099]$ | $([3.9297, 3.9299],\, [4.1032, 4.1033])$ |
| $B_s\to\eta_{ss'}$ | $0.6$ | $[4.0686, 4.0687]$ | $[5.6247, 5.6248]$ ($>5.5$) | $([4.0247, 4.0248],\, [4.0686, 4.0687])$ |
| $B_s\to\eta_{ss'}$ | $0.8$ | $[4.0110, 4.0111]$ | $[7.6994, 7.6996]$ ($>5.5$) | empty |
| $B_s\to\eta_{ss'}$ | $1, 1.25, 1.5, 2$ | $3.9650, 3.9188, 3.8820, 3.8266$ | empty | empty |

  (Note: the table quotes the weaker strict inequality $\varepsilon(m) < \Delta(m)$, not $\varepsilon(m) \ll \Delta(m)$, uses $\vec{q}=0$ masses from Table II, and omits the broader higher charmonia $\psi(3770), \psi(4040), \psi(4170)$. For $\alpha \in \{1, 1.25, 1.5, 2\}$, the outward-rounded intervals for $m_{\mathrm{lo}}$ are printed in `check_output.txt`.)
- **Discrete $a/\sinh$ on-pole distortion (`THM3_SINH`, $a = 0.07948\,\mathrm{fm}$):**
  - $\varepsilon = 0.8\,\mathrm{GeV}$: $a\varepsilon \in [0.322226, 0.322227]$, ratio $\in [1.017516, 1.017517]$ ($+1.75\%$),
  - $\varepsilon = 1.5\,\mathrm{GeV}$: $a\varepsilon \in [0.604174, 0.604175]$, ratio $\in [1.063532, 1.063533]$ ($+6.35\%$),
  - $\varepsilon = 2.0\,\mathrm{GeV}$: $a\varepsilon \in [0.805566, 0.805567]$, ratio $\in [1.116944, 1.116945]$ ($+11.69\%$),
  - $\varepsilon = 3.0\,\mathrm{GeV}$: $a\varepsilon \in [1.208349, 1.208350]$, ratio $\in [1.292308, 1.292309]$ ($+29.23\%$),
  - $\varepsilon = 3.9\,\mathrm{GeV}$: $a\varepsilon \in [1.570854, 1.570855]$, ratio $\in [1.570854, 1.570855]$ ($+57.09\%$).
  For the pilot study's reported range $\varepsilon \sim 1.5\text{--}3\,\mathrm{GeV}$ (quoted in [2, Sec. 3.5]), the kernel replacement alone introduces a $6.4\%\text{--}29.2\%$ on-pole distortion before continuum extrapolation.
- **Three-times-subtracted leakage (`THM3_3SUBS`):** For $m = 4.5\,\mathrm{GeV}, \varepsilon = 0.8\,\mathrm{GeV}$:
  - At $E = 4.5\,\mathrm{GeV}$: $\operatorname{Im} t_1 \in [1.249999, 1.250001]$, $\operatorname{Im}(\text{rest}) \in [-0.089865, -0.089864]$ ($[-7.190, -7.189]\%$).
  - At $E = 3.5\,\mathrm{GeV}$ (threshold): $\operatorname{Im} t_1 \in [0.487804, 0.487805]$, $\operatorname{Im}(\text{rest}) \in [-0.154162, -0.154161]$ ($[-31.604, -31.603]\%$).
- **Two-pion finite-volume effective mass benchmark (`THM3_FV`):** Following Bresciani, Bruno, and Hansen [13] (`arXiv:2606.14349v2`, where this scale is denoted $m_{\mathrm{env}} = \operatorname{Im}[p_\kappa]$; quoted as $m_{\mathrm{eff}}(\omega^*,\sigma) = \frac{1}{2}\operatorname{Im}\sqrt{(\omega^* + i\sigma)^2 - 4m_\pi^2}$ in [2, Sec. 4.5] for elastic two-pion states — note this does not yet cover coupled-channel $\psi K / D^{(*)}D_s^{(*)}$ or three-body states in $B\to K\ell^+\ell^-$), at $m_\pi = 0.1402\,\mathrm{GeV}$ and $L = 64a \approx 5.0867\,\mathrm{fm}$:
  - $(\omega^*,\sigma) = (3.545, 0.1)\,\mathrm{GeV}$: $m_{\mathrm{eff}} \in [0.05015, 0.05016]\,\mathrm{GeV}$, $e^{-m_{\mathrm{eff}}L} \in [2.7445, 2.7446]\times 10^{-1}$ (poor FV suppression).
  - $(\omega^*,\sigma) = (3.545, 0.3)\,\mathrm{GeV}$: $m_{\mathrm{eff}} \in [0.15046, 0.15047]\,\mathrm{GeV}$, $e^{-m_{\mathrm{eff}}L} \in [2.0675, 2.0676]\times 10^{-2}$.
  - $(\omega^*,\sigma) = (3.545, 0.8)\,\mathrm{GeV}$: $m_{\mathrm{eff}} \in [0.40119, 0.40120]\,\mathrm{GeV}$, $e^{-m_{\mathrm{eff}}L} \in [3.2247, 3.2248]\times 10^{-5}$.
  - $(\omega^*,\sigma) = (5.28, 0.965)\,\mathrm{GeV}$: $m_{\mathrm{eff}} \in [0.48315, 0.48316]\,\mathrm{GeV}$, $e^{-m_{\mathrm{eff}}L} \in [3.8983, 3.8984]\times 10^{-6}$.
- **Two minor typographical notes verified in `arXiv:2508.03655v2` LaTeX source:** (i) In Sec. VIII.B, the displayed linear interpolation Eq. (147) reads $m(m_H) = (1-r)m_H + r m_B$, whereas the sentence two lines below swaps $r$ and $1-r$ (`m^{min} = r m_H^{min} + (1-r) m_B`); (ii) in Sec. VIII.C, the text and Table II header name $\psi(4170)$ while Table II lists mass $4.19\,\mathrm{GeV}$. (Table I's header also prints `[GeV]` for $m_\pi = 140.2(3)$, which is in MeV.)

---

## Theorem 4 — Full 32,768-Row Benchmark and Solver Audit

The four archived shards `data/results_{0..3}.json.gz` (8,192 rows per task, 32,768 rows total, deterministic `mt19937_64` seeding verified byte-identically against the source generator across all 4 tasks) pass all integrity, finiteness, parameter-range, and privacy checks (`CHECK DATA_INTEGRITY ... PASS`).

### Solver Implementation Audit
1. **Unused Gaussian noise generator:** The source generator declares a standard normal distribution `G()`, but never invokes it; `C[l]` is noiseless, and `Re_noise`, `Im_noise` equal $10^{-5}\|g_s\|_2$ assuming iid unit-normalized noise (neglecting the strong Euclidean time-slice correlations of lattice QCD correlators).
2. **Unpivoted Gauss–Jordan elimination in IEEE-754 `double`:** Across all 32,768 rows, comparing the archived outputs against `numpy.linalg.solve` (partial pivoting) yields maximum differences of `max_dTr` $\le 4.440\times 10^{-8}$ (dominated by 11-digit JSON truncation of $E, \eta$ multiplied by the sharp resonance slope), `max_dFit` $\le 6.274\times 10^{-6}$, and `max_dNoise` $\le 4.138\times 10^{-5}$ (at $\lambda \approx 1.01\times 10^{-11}$).
3. **Midpoint quadrature error — generic $O(h^2)$ endpoint term and $O(h^{3/2})$ cusp error (`THM4_CUSP`, `THM4_EM_BW`):** On a **finite**, non-periodic interval $[\omega_{\min}, \omega_{\max}]$, the composite midpoint error for a smooth function $g$ has the Euler–Maclaurin expansion
   $$
   M_N(g) - \int_{\omega_{\min}}^{\omega_{\max}} g(\omega)\,d\omega
   = -\frac{h^2}{24}\bigl(g'(\omega_{\max}) - g'(\omega_{\min})\bigr) + O(h^4)
   $$
   (in addition to exponentially small pole-aliasing contributions $O(e^{-2\pi\gamma/h})$ or $O(e^{-2\pi\eta/h})$ from complex poles). At $N = 2048$ ($h = 2.9/2048$), for the smooth Lorentzian $\rho_{\mathrm{BW}}(\omega; 1.0, 0.01)$ on $[0.1, 3.0]$ the actual midpoint error $+7.958857\times 10^{-10}$ matches the generic $O(h^2)$ endpoint term $[7.95887, 7.95888]\times 10^{-10}$ to ratio $[0.999997, 0.999998]$ (`THM4_EM_BW`). For the continuum integral $\int_{1.3}^{3.0} \sqrt{\omega - 1.3}\,e^{-\omega}\,d\omega = [0.160864051891, 0.160864051892]$ (exact `erf` formula), the composite midpoint errors are $-2.727033\times 10^{-7}$ ($N=2048$), $+1.220287\times 10^{-7}$ ($N=4096$), and $-4.413604\times 10^{-8}$ ($N=8192$); here the smooth upper-endpoint term $-\frac{h^2}{24}g'(3.0) \in [3.8282, 3.8283]\times 10^{-9}$ is accompanied by the larger oscillatory $O(h^{3/2})$ branch-point error at $\omega_{\mathrm{th}} = 1.3$. When a narrow resolvent kernel ($E \approx 1.3$, $\eta \sim 0.01$) sits directly atop that cusp, the $O(h^{3/2})$ error is amplified to $O(10^{-5})$ (see item 5).
4. **120-digit `arb` audit of the 8 selected extremal rows (`THM4_ARB`, `THM4_ARB_SEL8_MAX`):** Replaying **strictly** each task's `min_lam` row and narrowest/closest-to-pole row (8 rows total, *not* the full 32,768-row archive) in 120-digit `arb` yields maxima over those **8 checked rows**: Gauss–Jordan roundoff `gj_fit` $\le 2.025\times 10^{-6}$, `gj_noise` $\le 2.568\times 10^{-5}$, and combined midpoint quadrature error `quad_tr` $\le 2.045\times 10^{-6}$, `quad_fit` $\le 2.381\times 10^{-5}$. On the 4 `pole` rows (which hold every task's global maximum $|\mathrm{Im\_fit} - \mathrm{Im\_truth}|$), these numerical artifacts are **$1.17\times 10^6\text{--}4.73\times 10^6\times$ smaller** than the maximum component bias (and $3.79\times 10^4\text{--}1.00\times 10^5\times$ smaller on the 4 `min_lam` rows across `max(gj, quad)`):
   - $t=0, i=6252$: exact bias Im $\in [-29.55977, -29.55976]$, exact noise Im $\in [0.39451, 0.39452]$;
   - $t=1, i=7174$: exact bias Re $\in [20.83896, 20.83897]$, Im $\in [-27.78538, -27.78537]$, exact noise Im $\in [1.01861, 1.01862]$;
   - $t=2, i=1835$: exact bias Im $\in [-39.39303, -39.39302]$, exact noise Im $\in [0.00068, 0.00069]$ ($57{,}217.9\sigma$ discrepancy!);
   - $t=3, i=5157$: exact bias Im $\in [-31.67666, -31.67665]$, exact noise Im $\in [0.00855, 0.00856]$.
5. **Wider 32,768-row floating-point quadrature screen and `arb`-certified values at the three screen-selected rows (`THM4_QSCR_32K`, `THM4_ARB_QSEL`):** Screening all 32,768 rows in `float64` against composite Gauss–Legendre (120/170 panels of 16-pt GL on $[0.1,1.3]\cup[1.3,3.0]$ plus graded $u = \sqrt{\omega-1.3}$ substitution) and exact continuous-log Breit–Wigner integrals selects three candidate rows whose quadrature errors substantially exceed the 8-row maxima. **Only those three screen-selected rows are interval-certified in 120-digit `arb`;** because competing rows are evaluated only by the `float64` screen without certified interval exclusion bounds, these values are **not** certified as global maxima across all 32,768 rows (note, e.g., the `9.4e-8` drift between the `float64` screen `1.237079e-04` and the `arb` value `[1.23613, 1.23614]e-04` at `t=3, i=2176`, reflecting finite-precision linear-solve rounding at $\lambda = 3.157\times 10^{-11}$):
   - **Screen-selected truth-Re row (`t=1, i=6390`):** $E=1.312067, \eta=0.010498, \lambda=1.222\times 10^{-7}$ (cusp-aligned) — screen `1.341776e-05`, certified `arb` `quad_tr_Re` $\in [1.34177, 1.34178]\times 10^{-5}$, `quad_tr_Im` $\in [1.38134, 1.38135]\times 10^{-5}$.
   - **Screen-selected truth-Im row (`t=2, i=5287`):** $E=1.303764, \eta=0.012549, \lambda=1.005\times 10^{-8}$ (cusp-aligned) — screen `2.233101e-05`, certified `arb` `quad_tr_Im` $\in [2.23310, 2.23311]\times 10^{-5}$, `quad_tr_Re` $\in [2.97471, 2.97472]\times 10^{-6}$, `quad_fit_Re` $\in [2.48749, 2.48750]\times 10^{-5}$ (also above the 8-row `quad_fit` maximum), vs. exact bias Re $\in [0.22566, 0.22567]$, Im $\in [2.46362, 2.46363]$.
   - **Screen-selected fit row (`t=3, i=2176`):** $E=0.481158, \eta=0.017820, \lambda=3.157\times 10^{-11}$ — screen `1.237079e-04` (Re), certified `arb` `quad_fit_Re` $\in [1.23613, 1.23614]\times 10^{-4}$ (vs. exact bias Re $\in [-0.12802, -0.12801]$, Im $\in [-1.54279, -1.54278]$; ratio $\approx 1.25\times 10^4\times$).
6. **Per-row ridge-tuning counterexample (`THM4_TUNE`, task 0 row 2261):** At $x=0.16616718438, E=0.44695171147, \eta=0.040891499593$, the archived draw $\lambda = 3.6417486225\times 10^{-5}$ gives `Im_bias` $= +0.927087$, hypothetical propagated `Im_noise` $= 1.46483\times 10^{-3}$, and $z_{\mathrm{Im}} = 632.8959$ (`arb`: $[632.9005, 632.9006]$). Changing **only** $\lambda$ gives (`float64` $N=2048$ / exact `arb`):
   - $\lambda = 10^{-7}$: $\Delta\mathrm{Im} = +4.00717\times 10^{-2}$, $\sigma_{\mathrm{Im}} = 8.55859\times 10^{-3}$, $z_{\mathrm{Im}} = 4.6820$ (`arb`: $[4.6847, 4.6848]$), $z_{\mathrm{Re}} = 56.7144$;
   - $\lambda = 10^{-8}$: $\Delta\mathrm{Im} = +4.40747\times 10^{-3}$, $\sigma_{\mathrm{Im}} = 1.48491\times 10^{-2}$, **$z_{\mathrm{Im}} = 0.2968$** (`arb`: $[0.2981, 0.2982]$), $z_{\mathrm{Re}} = 14.3467$;
   - $\lambda = 10^{-9}$: $\Delta\mathrm{Im} = -5.41807\times 10^{-2}$, $\sigma_{\mathrm{Im}} = 1.09611\times 10^{-1}$, $z_{\mathrm{Im}} = 0.4943$ (`arb`: $[0.4941, 0.4942]$), $z_{\mathrm{Re}} = 7.3259$;
   - $\lambda = 10^{-11}$: $\Delta\mathrm{Im} = -0.743576$, $\sigma_{\mathrm{Im}} = 1.46802$, $z_{\mathrm{Im}} = 0.5065$ (`arb`: $[0.5065, 0.5066]$), $z_{\mathrm{Re}} = 0.4317$.
   (Notice $\Delta\mathrm{Im}$ passes through zero between $\lambda = 10^{-8}$ and $10^{-9}$, while $\mathrm{Re}$ remains at $14.3\sigma$ at $\lambda = 10^{-8}$; nevertheless, individual-row $z_s$ discrepancies in the archived sweep **cannot** be treated as independent of bad ridge tuning.)

### Global Bias-Dominance Summary Across All 32,768 Rows (`THM4_TASK`)

| $t$ ($m$) | $\mathrm{med}|\Delta\mathrm{Re}|$ | $\max|\Delta\mathrm{Re}|$ | $\mathrm{med}\,z_{\mathrm{Re}}$ | $\%>3\sigma$ (Re) | $\mathrm{med}|\Delta\mathrm{Im}|$ | $\max|\Delta\mathrm{Im}|$ | $\mathrm{med}\,z_{\mathrm{Im}}$ | $\%>3\sigma$ (Im) | $\max\sigma_{\mathrm{Im}}$ | On-pole $\mathrm{med}\,\mathrm{Im}_{\mathrm{fit}} / \mathrm{Im}_{\mathrm{truth}}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 (8) | 0.88539 | 18.74576 | 34.702 | 82.81% | 1.03946 | 29.55976 | 35.601 | 83.34% | 2.15135 | $3.52666 / 7.68101$ ($n=632$) |
| 1 (12) | 0.82150 | 20.83894 | 31.822 | 80.47% | 0.96631 | 27.78535 | 37.753 | 78.36% | 2.45723 | $3.73352 / 7.75190$ ($n=636$) |
| 2 (16) | 0.80186 | 20.81253 | 30.979 | 78.56% | 0.91424 | 39.39302 | 29.676 | 79.47% | 3.55204 | $3.86389 / 7.59933$ ($n=652$) |
| 3 (20) | 0.82159 | 17.40622 | 29.786 | 78.56% | 0.88339 | 31.67664 | 31.796 | 75.85% | 2.63100 | $4.04483 / 7.94671$ ($n=630$) |

Here $z_s = |\hat{H}_s - H_s^{\mathrm{truth}}|/\sigma_s$, and "On-pole" denotes $|E - 1.0| < 0.05$. Across every task, $75.85\%\text{--}83.34\%$ of rows exceed $3\sigma$ and $63.60\%\text{--}70.23\%$ exceed $10\sigma$ (versus $0.27\%$ for calibrated Gaussian errors). Confirming Theorem 1's $d_{\mathrm{eff}}$ saturation, increasing $m$ from $8$ to $20$ raises the median on-pole peak recovery only from $3.53/7.68$ ($46\%$) to $4.04/7.95$ ($51\%$).

### Nine Physical Gaps Preventing Standalone Solution of PC-008795

1. No continuum limit ($a \to 0$) or lattice discretization error control (including Eq. (141) $a/\sinh$ distortion).
2. No infinite-volume limit ($L \to \infty$) or finite-volume quantization/rescattering analysis ($D^{(*)}D_s^{(*)}$, $\psi K$, $K\pi\pi$).
3. No $\eta \to 0^+$ extrapolation across narrow charmonium poles ($J/\psi, \psi(2S)$) or hybrid resonant modeling.
4. No measured QCD Euclidean four-point correlators and no correlated time-slice covariance matrix $\mathrm{Cov}(an_1, an_2)$.
5. No weak effective operators $O_{1,2}^{(c)}$ (color-allowed/color-suppressed contractions), electromagnetic current $J_{\mathrm{em}}^\nu$, power-divergence subtractions, or RI-SMom-to-$\overline{\mathrm{MS}}$ matching.
6. No contact-term three-times-subtracted reconstruction combined with the $t < 0$ time ordering (and cancellation of quadratic UV divergences).
7. No physical $b$-quark mass ($m_B = 5.280\,\mathrm{GeV}$) extrapolation or physical $q^2$ dependence across the dilepton spectrum.
8. Non-positivity of physical $\rho_{1,2}^{\nu+}(E, \vec{q})$ invalidates positivity-based spectral bounds (e.g., [12]).
9. No coupled-channel charmonium resonance pole extraction on the second Riemann sheet [14].

---

## References

1. R. Frezzotti, G. Gagliardi, V. Lubicz, G. Martinelli, C. T. Sachrajda, F. Sanfilippo, L. Silvestrini, S. Simula, and N. Tantalo, *Theoretical framework for lattice QCD computations of $B\to K \ell^+ \ell^-$ and $\bar{B}_s\to \ell^+\ell^- \gamma$ decays rates, including contributions from charming penguin diagrams*, Phys. Rev. D **113**, 034509 (2026), [arXiv:2508.03655](https://arxiv.org/abs/2508.03655) (v2), [doi:10.1103/qk4f-1dv5](https://doi.org/10.1103/qk4f-1dv5).
2. S. Hashimoto, *Smeared spectral functions from lattice QCD: opportunities and challenges*, PoS LATTICE2026, [arXiv:2609.02239](https://arxiv.org/abs/2609.02239) (v1).
3. F. De Fazio et al., *The Semileptonic B Frontier: LHC, B-factories, Lattice QCD & the Hunt for Precision* (2026), [arXiv:2610.19917](https://arxiv.org/abs/2610.19917) (v1).
4. G. Martinelli, *At last: Charming Penguins in $B$ Decays from LQCD*, EPJ Web Conf. **394**, 01039 (2026), [InspireHEP PDF](https://inspirehep.net/files/e683c4a0cdaaa572512649d4a720bd4e), `doi:10.1051/epjconf/202639401039`.
5. M. Hansen, A. Lupo, and N. Tantalo, *On the extraction of spectral densities from lattice correlators*, Phys. Rev. D **99**, 094508 (2019), [arXiv:1903.06476](https://arxiv.org/abs/1903.06476), `doi:10.1103/PhysRevD.99.094508`.
6. R. Frezzotti, G. Gagliardi, V. Lubicz, F. Sanfilippo, S. Simula, and N. Tantalo, *Spectral-function determination of complex electroweak amplitudes with lattice QCD*, Phys. Rev. D **108**, 074510 (2023), [arXiv:2306.07228](https://arxiv.org/abs/2306.07228), `doi:10.1103/PhysRevD.108.074510`.
7. J. Bulava and M. T. Hansen, *Scattering amplitudes from finite-volume spectral functions*, Phys. Rev. D **100**, 034521 (2019), [arXiv:1903.11735](https://arxiv.org/abs/1903.11735), `doi:10.1103/PhysRevD.100.034521`.
8. M. T. Hansen, H. B. Meyer, and D. Robaina, *From deep inelastic scattering to heavy-flavor semileptonic decays: Total rates into multihadron final states from lattice QCD*, Phys. Rev. D **96**, 094513 (2017), [arXiv:1704.08993](https://arxiv.org/abs/1704.08993), `doi:10.1103/PhysRevD.96.094513`.
9. J. C. A. Barata and K. Fredenhagen, *Particle scattering in Euclidean Lattice Field Theories*, Commun. Math. Phys. **138**, 507–519 (1991), [doi:10.1007/BF02102039](https://doi.org/10.1007/BF02102039).
10. A. Patella and N. Tantalo, *Scattering amplitudes from Euclidean correlators: Haag-Ruelle theory and approximation formulae*, JHEP **01** (2025) 091, [arXiv:2407.02069](https://arxiv.org/abs/2407.02069), [doi:10.1007/JHEP01(2025)091](https://doi.org/10.1007/JHEP01(2025)091).
11. M. Bruno, L. Giusti, and M. Saccardi, *Spectral densities from Euclidean lattice correlators via the Mellin transform*, Phys. Rev. D **111**, 094515 (2025), [arXiv:2407.04141](https://arxiv.org/abs/2407.04141), `doi:10.1103/PhysRevD.111.094515`.
12. S. Lawrence, *Model-free spectral reconstruction via Lagrange duality* (2024), [arXiv:2408.11766](https://arxiv.org/abs/2408.11766).
13. F. A. Bresciani, M. Bruno, and M. T. Hansen, *Finite-volume effects on smeared spectral densities* (2026), [arXiv:2606.14349](https://arxiv.org/abs/2606.14349) (v2).
14. S. X. Nakamura, X.-H. Li, H.-P. Peng, Z.-T. Sun, and X.-R. Zhou, *Global coupled-channel analysis of $e^+e^-\to c\bar{c}$ processes in $\sqrt{s} = 3.75$ to $4.7~\text{GeV}$*, Phys. Rev. D **112**, 054027 (2025), [arXiv:2312.17658](https://arxiv.org/abs/2312.17658), `doi:10.1103/fch8-xwb8`.
15. B. Beckermann and A. Townsend, *On the Singular Values of Matrices with Displacement Structure*, SIAM J. Matrix Anal. Appl. **38**, 1227–1248 (2017), `doi:10.1137/16M1096426`; and *Bounds on the Singular Values of Matrices with Displacement Structure*, SIAM Rev. **61**, 319–344 (2019), `doi:10.1137/19M1244433`.
