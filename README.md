# PC-008795 — Certified Inverse-Problem Bounds, Analytic Continuation Obstructions, and Benchmark Audit for Nonlocal Charm Amplitudes in $B \to K\ell^+\ell^-$ (Partial Result)

Honest **`partial_result`** for **PC-008795** (*Physical nonlocal charm amplitudes for $B\to K\ell^+\ell^-$ from lattice QCD*). This package does **not** perform physical-mass lattice QCD simulations or compute $C_9^{\mathrm{eff}}(q^2)$; it establishes four certified analytical theorems (verified in 120-digit FLINT `arb` arithmetic with exact `arf.man_exp()` outward rounding) and a complete 32,768-row audit of the synthetic HLT/Backus–Gilbert benchmark.

## Key Results

1. **Theorem 1 (Exact Hankel–Gram conditioning & mode saturation):** Two-sided non-asymptotic bounds on $\lambda_{\min}(G^{(m)})$ with exact Bernstein-ellipse base $\rho = (\sqrt{1+b}+\sqrt{1+a})/(\sqrt{1+b}-\sqrt{1+a}) \in [9.499135295568, 9.499135295569]$ ($2\ln\rho \in [4.502401545889, 4.502401545890]$), certified Sylvester-inertia `LDL^T` enclosures for every eigenvalue of $G^{(m)}$ ($m \in \{2,4,8,12,16,20\}$; $\kappa$ grows from $1.90\times 10^{13}$ at $m=8$ to $3.63\times 10^{36}$ at $m=20$), effective degrees of freedom saturation ($d_{\mathrm{eff}}(10^{-11})$ rises only $6.897 \to 9.028$ from $m=8$ to $20$), and certified IEEE-754 negative Rayleigh witnesses for the $N=2048$ numerical Gram matrix at $m = 12, 16, 20$.
2. **Theorem 2 (Exact minimax optimality & positivity-constrained indistinguishability):** Exact complex $E_1$ projections, exact Woodbury identity, and minimax optimality of HLT/Tikhonov on signed-$L^2$ spectral classes (relative error at $E=1.0, \eta=0.05, m=20$ stays $> 42.9\%$ even at $\lambda = 10^{-40}$; $\lambda_\star \in [5.02\times 10^{-11}, 6.24\times 10^{-10}]$ matches the benchmark sweep). For non-negative unit-mass probability measures, explicit Chebyshev–Lobatto pairs on $[1-\Delta, 1+\Delta]$ cancel all moments $j = 0,\dots,p-1$ and achieve $\|\Delta C\|_2 < 9.4\times 10^{-9}$ at $(\Delta, p) = (0.10, 6)$ while differing by $|\Delta H_{\mathrm{Im}}(\eta=0.02)| \in [12.9215, 12.9216]$ (Le Cam failure probability $\ge 49.98\%$ at $\sigma = 10^{-5}$).
3. **Theorem 3 (Breit–Wigner semigroup, $\varepsilon\to 0^+$ obstruction, & `arXiv:2508.03655v2` audit):** Exact Cauchy semigroup $H_\eta^{\mathrm{BW}}(E) = (\omega_0 - E - i(\gamma+\eta))^{-1}$, exact Taylor radius $R_{\mathrm{conv}}(E) = \sqrt{(E-\omega_0)^2 + \gamma^2}$ ($J/\psi$: $\gamma \approx 0.0465\,\mathrm{MeV}$, peak ratio $0.1\,\mathrm{GeV}/\gamma > 2150$), exact above-$\psi(2S)$ window $m > 5.0192\,\mathrm{GeV}$ ($B\to K$) and $m > 5.2098\,\mathrm{GeV}$ ($B_s\to\eta_{ss'}$) for $\varepsilon(m) < \Delta(m)$ in `arXiv:2508.03655v2` (noting the lower branch is obstructed by $J/\psi$), exact discrete $a/\sinh$ on-pole distortion ($+6.35\%$ at $\varepsilon = 1.5\,\mathrm{GeV}$, $+29.23\%$ at $\varepsilon = 3.0\,\mathrm{GeV}$; Eq. (141)), three-times-subtracted imaginary leakage ($-7.19\%$ at $E=m=4.5$, $-31.60\%$ at $E=3.5$), and two-pion finite-volume $m_{\mathrm{env}}$ (quoted as $m_{\mathrm{eff}}$ in `arXiv:2609.02239v1`) benchmark values (`arXiv:2606.14349v2`).
4. **Theorem 4 (Complete 32,768-row data & solver audit):** Full SHA-256 verification and `float64` replay of `data/results_{0..3}.json.gz`, 120-digit `arb` replays of 8 extremal rows separating unpivoted Gauss–Jordan roundoff ($\le 4.14\times 10^{-5}$), combined midpoint quadrature error ($\le 2.381\times 10^{-5}$ on fit, $\le 2.045\times 10^{-6}$ on truth; $O(h^{3/2})$ cusp error $-2.727\times 10^{-7}$ at $N=2048$), and dominant $O(1\text{--}39)$ bias ($75.85\%\text{--}83.34\%$ of rows exceed $3\sigma$, max $57{,}217.9\sigma$), plus a 9-item physical-gap checklist.

## Reproduction

```sh
sh verify.sh
```

Expected exit code `0`, output byte-identical to `check_output.txt` (~5 s runtime), ending with:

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
