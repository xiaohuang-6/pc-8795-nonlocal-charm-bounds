# PC-008795 — Certified Inverse-Problem Bounds, Analytic Continuation Obstructions, and Benchmark Audit for Nonlocal Charm Amplitudes in $B \to K\ell^+\ell^-$ (Partial Result)

Honest **`partial_result`** for **PC-008795** (*Physical nonlocal charm amplitudes for $B\to K\ell^+\ell^-$ from lattice QCD*). This package does **not** perform physical-mass lattice QCD simulations or compute $C_9^{\mathrm{eff}}(q^2)$; it establishes four certified analytical theorems (verified in 120-digit FLINT `arb` arithmetic with exact `arf.man_exp()` outward rounding) and a complete 32,768-row audit of the synthetic HLT/Backus–Gilbert benchmark.

## Key Results

1. **Theorem 1 (Exact Hankel–Gram conditioning & mode saturation):** Two-sided non-asymptotic bounds on $\lambda_{\min}(G^{(m)})$ with exact Bernstein-ellipse base $\rho = (\sqrt{1+b}+\sqrt{1+a})/(\sqrt{1+b}-\sqrt{1+a}) \in [9.499135295568, 9.499135295569]$ ($2\ln\rho \in [4.502401545889, 4.502401545890]$), certified Sylvester-inertia `LDL^T` enclosures for every eigenvalue of $G^{(m)}$ ($m \in \{2,4,8,12,16,20\}$; $\kappa$ grows from $1.90\times 10^{13}$ at $m=8$ to $3.63\times 10^{36}$ at $m=20$), effective degrees of freedom saturation ($d_{\mathrm{eff}}(10^{-11})$ rises only $6.897 \to 9.028$ from $m=8$ to $20$), and certified IEEE-754 negative Rayleigh witnesses for the $N=2048$ numerical Gram matrix at $m = 12, 16, 20$.
2. **Theorem 2 (Exact minimax optimality on synthetic signed-$L^2$ class & worst-case positivity-constrained Le Cam bounds):** Exact complex $E_1$ projections, exact Woodbury identity, and minimax optimality of HLT/Tikhonov on the deterministic noise-bounded signed-$L^2(\Omega)$ ellipsoid $\mathcal{E}(M, \delta)$ (synthetic unweighted iid model class only; relative error at $E=1.0, \eta=0.05, m=20$ stays $> 42.9\%$ even at $\lambda = 10^{-40}$). Notes that $\delta = \sqrt{m}\sigma$ is a Gaussian RMS scale ($\mathbb{P}(\|\xi\|_2 > \sqrt{m}\sigma) \in [0.4335, 0.4579]$), not a deterministic noise bound, that $M = \|\rho\|_{L^2}$ leaves zero room for noise in $\mathcal{E}(M, \delta)$, and that the heuristic ratio $\lambda_{\mathrm{RMS}} \in [5.02\times 10^{-11}, 6.24\times 10^{-10}]$ lies inside the sweep **without** excluding bad ridge tuning on individual rows (e.g., task 0 row 2261). Gives the generalized weighted/correlated physical-HLT minimax transfer remark for `arXiv:2508.03655v2` Eqs. (134), (138)–(141), using $E^*$ as the lower integration limit in the residual norm, Gram matrix, kernel projection, and $\lambda_{\mathrm{eff}}(E^*) = \delta^2\widetilde{C}(0)^2/(M^2 A_{R,I}^{\beta,E^*}[\boldsymbol{0}])$ on the fixed-support $[E^*, \infty)$ class, and noting that the $E_{\mathrm{th}}$-integrated formula applies to the larger $[E_{\mathrm{th}}, \infty)$ class and gives an upper bound $R_{R,I}^{\mathrm{HLT}}(E^*; M, \delta) \le R_{R,I}^{\mathrm{HLT}}(E_{\mathrm{th}}; M, \delta)$ (no quantitative physical-HLT bound claimed without $\Sigma$ and $M$). For non-negative unit-mass probability measures, explicit Chebyshev–Lobatto pairs on $[1-\Delta, 1+\Delta]$ cancel all moments $j = 0,\dots,p-1$ and achieve $\|\Delta C\|_2 < 9.4\times 10^{-9}$ at $(\Delta, p) = (0.10, 6)$ while differing by $|\Delta H_{\mathrm{Im}}(\eta=0.02)| \in [12.9215, 12.9216]$ (**worst-case** Le Cam failure lower bound $\ge 0.499812$ over the constructed pair $\{\mu_+, \mu_-\}$ at $\sigma = 10^{-5}$).
3. **Theorem 3 (Breit–Wigner semigroup, continuous-log antiderivative, $\varepsilon\to 0^+$ obstruction, & `arXiv:2508.03655v2` audit):** Exact Cauchy semigroup $H_\eta^{\mathrm{BW}}(E) = (\omega_0 - E - i(\gamma+\eta))^{-1}$, exact Taylor radius $R_{\mathrm{conv}}(E) = \sqrt{(E-\omega_0)^2 + \gamma^2}$ ($J/\psi$: $\gamma \approx 0.0465\,\mathrm{MeV}$, peak ratio $0.1\,\mathrm{GeV}/\gamma > 2150$), exact finite-interval antiderivative via differences of two continuous principal logarithms (avoiding the branch-cut jump of `Log((w-za)/(w-zb))`), exact $\alpha$-dependent smearing windows for `arXiv:2508.03655v2` Eq. (143) (above-$\psi(2S)$: $(1-\alpha)m > P - \alpha(E_{\mathrm{th}}-\delta)$, empty for $\alpha \ge 1$, giving $m > 5.0192 / 5.2098\,\mathrm{GeV}$ at $\alpha = 0.5$ and $m > 5.4365 / 5.6248\,\mathrm{GeV}$ at $\alpha = 0.6$; joint $J/\psi$ & $\psi(2S)$ between-resonance window non-empty for $\alpha < 0.6218 / 0.6275$, e.g., $B\to K, \alpha=0.5, m=3.8\,\mathrm{GeV}$ has $\varepsilon = 0.225 < 0.2554, 0.3846\,\mathrm{GeV}$), exact discrete $a/\sinh$ on-pole distortion ($+6.35\%$ at $\varepsilon = 1.5\,\mathrm{GeV}$, $+29.23\%$ at $\varepsilon = 3.0\,\mathrm{GeV}$; Eq. (141)) and $O(e^{-aE})$ asymptotic decay, three-times-subtracted imaginary leakage ($-7.19\%$ at $E=m=4.5$, $-31.60\%$ at $E=3.5$), and two-pion finite-volume $m_{\mathrm{env}}$ (quoted as $m_{\mathrm{eff}}$ in `arXiv:2609.02239v1`) benchmark values (`arXiv:2606.14349v2`).
4. **Theorem 4 (Complete 32,768-row data & solver audit):** Full SHA-256 verification and `float64` replay of `data/results_{0..3}.json.gz`, Euler–Maclaurin generic $O(h^2)$ finite-interval endpoint check (`ratio` $[0.999997, 0.999998]$ on $\rho_{\mathrm{BW}}$) plus $O(h^{3/2})$ cusp error ($-2.727\times 10^{-7}$ at $N=2048$), 120-digit `arb` replays of the **8 selected extremal rows** (`gj_fit` $\le 2.025\times 10^{-6}$, `gj_noise` $\le 2.568\times 10^{-5}$, `quad_tr` $\le 2.045\times 10^{-6}$, `quad_fit` $\le 2.381\times 10^{-5}$ on those 8 rows only), full 32,768-row `float64` quadrature screening with 120-digit `arb` certification restricted to the three rows selected by that screen (not certified as global archive maxima): task 2 row 5287 (`quad_tr_Im` $\in [2.23310, 2.23311]\times 10^{-5}$, `quad_fit_Re` $\in [2.48749, 2.48750]\times 10^{-5}$), task 1 row 6390 (`quad_tr_Re` $\in [1.34177, 1.34178]\times 10^{-5}$), and task 3 row 2176 (`quad_fit_Re` $\in [1.23613, 1.23614]\times 10^{-4}$), task 0 row 2261 ridge-tuning counterexample (`lam=3.64e-5 -> 1e-8` drops `z_Im` from `632.9` to `0.2968` `float64` / `[0.2981, 0.2982]` `arb`), global bias statistics ($75.85\%\text{--}83.34\%$ of rows exceed $3\sigma$, max $57{,}217.9\sigma$), and a 9-item physical-gap checklist.

## Reproduction

```sh
sh verify.sh
```

Expected exit code `0`, output byte-identical to `check_output.txt` (~8.9 s runtime), ending with:

```text
SUMMARY_JSON {"arb_dps": 120, "claim_type": "partial_result", "problem": "PC-008795", "rows_verified": 32768, "status": "PASS", "tasks": 4}
```

Dependencies: Python 3.13+, `python-flint`, `numpy`, `sympy`, `mpmath` (used only to generate initial floating-point eigenvalue guesses before certified FLINT `arb` `LDL^T` Sylvester-inertia bracketing).

## Files

- `README.md` — this summary.
- `proof.md` — full self-contained proofs of Theorems 1–4, certified tables, physical gaps, and verified references.
- `verify.py`, `verify.sh` — self-contained verifier (strictly outward-rounded 120-digit FLINT `arb` + exact symbolic checks + full 32,768-row replay).
- `check_output.txt` — canonical output of `sh verify.sh`.
- `log.md` — concise verification and audit log.
- `candidate.json` — machine-readable summary and honest scope metadata.
- `data/results_0.json.gz` .. `data/results_3.json.gz` — deterministic gzip-compressed (`mtime=0`) numeric benchmark shards (32,768 rows total).

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
