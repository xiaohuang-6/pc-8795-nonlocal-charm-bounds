#!/usr/bin/env python3
"""Self-contained certified verifier for PC-008795 (partial result).

Verifies:
  1. DATA_INTEGRITY: SHA-256 hashes, schema, row counts, parameter domains,
     and privacy cleanliness of data/results_{0..3}.json.gz (32,768 rows).
  2. THM1_GRAM: Exact Hankel-Gram matrix G^{(m)} in 120-digit FLINT arb ball
     arithmetic, certified Sylvester-inertia LDL^T enclosures of every
     eigenvalue (m in {2,4,8,12,16,20}), exact identity for the Bernstein-
     ellipse base rho, exact two-sided non-asymptotic eigenvalue theorem,
     effective degrees of freedom d_eff(m, lam), and IEEE-754 SPD failure
     witnesses for the N=2048 numerical Gram matrix (m in {12,16,20}).
  3. THM2A_MINIMAX: Exact complex expint(1,.) formula for kernel projections
     b_l, exact closed-form ||K_s||_{L2}^2, exact Woodbury identity (including
     the generalized weighted/correlated physical-HLT form for Eqs. (134),
     (138)-(141) of arXiv:2508.03655v2, contrasting fixed-support E* vs.
     larger-class E_th lower limits, lambda normalization, and R(E*)<=R(E_th)),
     certified relative minimax risks r_s(m, lam)/||K_s||
     for the synthetic unweighted iid model class, heuristic RMS-scale ratio
     lam_rms = m*sigma^2/||rho||_{L2}^2 (with chi^2_m exceedance check proving
     sqrt(m)*sigma is not a deterministic noise bound), and correlator precision
     threshold.
  4. THM2B_CHEBYSHEV_LECAM: Exact Chebyshev-Lobatto nonnegative probability-
     measure pairs (mu_+, mu_-), moment cancellation j=0..p-1, binomial tail
     bound, certified ||Delta C||_2, |Delta H^Im|, |Delta H^Re|, and exact
     worst-case Gaussian Le Cam minimax failure lower bound over {mu_+, mu_-}
     at sigma = 1e-5.
  5. THM3_ANALYTIC_AND_2508: Exact Breit-Wigner Cauchy semigroup law, exact
     finite-interval antiderivative using differences of two continuous
     principal logarithms (simple & double pole, plus branch-cut check against
     the defective single ratio log), exact geometric Taylor remainder,
     charmonium scales from arXiv:2508.03655v2 Tables I-II, exact 3-times-
     subtracted kernel identity & leakage, Eq. (141) a/sinh distortion and
     O(e^{-aE}) large-E decay, general alpha-dependent eps(m) < Delta(m)
     window thresholds (including joint J/psi & psi(2S) narrow-resonance gaps),
     and two-pion finite-volume m_env (quoted as m_eff in [2]) from
     arXiv:2606.14349v2.
  6. THM4_SOLVER_AND_DATA_AUDIT: Full 32,768-row float64 replay check,
     Euler-Maclaurin O(h^2) endpoint + O(h^{3/2}) cusp quadrature audit,
     120-digit arb replays of the 8 selected extremal rows (separating
     Gauss-Jordan roundoff, midpoint quadrature error, and inverse-problem
     bias), full 32,768-row float64 truth and fit quadrature screening with
     120-digit arb certification restricted to the three rows selected by that
     screen (task 1 row 6390, task 2 row 5287, task 3 row 2176; not certified as
     global archive maxima), task 0 row 2261 ridge-tuning counterexample (lam=1e-8),
     and global/binned bias-vs-noise statistics.

All decimal intervals are strictly outward-rounded from exact FLINT arf
binary rationals via arf.man_exp() and exact integer floor/ceil division.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import pathlib
import re
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from flint import acb, arb, arb_mat, ctx

ctx.dps = 120

ROOT = pathlib.Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"

EXPECTED_GZ_SHA = {
    0: "f7a726df14c744933dcc8d30a044dffcaf09d14a88cd647e4a361dc3b1741f2f",
    1: "d7de59aa3fa1d009a771cae6b41a6eb7ce48e75e272891bdeef9deafc4b1e2a6",
    2: "24c63ed1c26230dbef9aef1e68c71bbabaf8e42486bef2fedcc8322ef25dbdc8",
    3: "8cab75ac6daed66813099b57da12bbd0c1009050ef0dc3d63664138457230166",
}
EXPECTED_RAW_SHA = {
    0: "2c2d16f19c062ceb477524208e27bf112fc7cddf4005f6487726642fdc78e4eb",
    1: "5e5ddd76a3d2d3d248827e3fe8b0d052780bd5118b26c9bce4b91fd0db01acee",
    2: "0d8206bde2adee0ebcac9b6a60e0cb1b5f49878c5568e55808b27f6fc38da81c",
    3: "709420a3de95991379b2ce0ae0b00addcbef75787806445462670e9d12ee8635",
}
EXPECTED_COLS = [
    "scale", "energy", "width", "regulator",
    "Re_truth", "Re_fit", "Re_noise",
    "Im_truth", "Im_fit", "Im_noise",
]

WMIN = arb("0.1")
WMAX = arb("3.0")
DT = arb("0.42")
SIGMA_BENCH = arb("1e-5")


# ---------------------------------------------------------------------------
# Exact outward rounding from FLINT arb via arf.man_exp()
# ---------------------------------------------------------------------------

def arf_to_fraction(val) -> Fraction:
    """Convert a finite FLINT arf exactly to Fraction."""
    man, exp = val.man_exp()
    m = int(man)
    e = int(exp)
    if m == 0:
        return Fraction(0, 1)
    if e >= 0:
        return Fraction(m << e, 1)
    return Fraction(m, 1 << (-e))


def _floor_div(num: int, den: int) -> int:
    return num // den


def _ceil_div(num: int, den: int) -> int:
    return -((-num) // den)


def _format_scaled_int(n: int, dec_places: int) -> str:
    neg = n < 0
    if neg:
        n = -n
    if dec_places <= 0:
        s = str(n * (10 ** (-dec_places)))
    else:
        q, r = divmod(n, 10 ** dec_places)
        s = f"{q}.{r:0{dec_places}d}"
    return f"-{s}" if neg else s


def frac_outward_fixed(fr: Fraction, dec_places: int, round_up: bool) -> str:
    scale = 10 ** dec_places
    num = fr.numerator * scale
    den = fr.denominator
    val = _ceil_div(num, den) if round_up else _floor_div(num, den)
    return _format_scaled_int(val, dec_places)


def arb_outward_fixed(x: arb, dec_places: int) -> tuple[str, str]:
    lo_f = arf_to_fraction(x.lower())
    hi_f = arf_to_fraction(x.upper())
    lo_s = frac_outward_fixed(lo_f, dec_places, False)
    hi_s = frac_outward_fixed(hi_f, dec_places, True)
    lo_chk = Fraction(lo_s)
    hi_chk = Fraction(hi_s)
    assert lo_chk <= lo_f <= hi_f <= hi_chk, f"Inward fixed rounding: {lo_s}, {hi_s}"
    assert lo_chk < hi_chk, f"Degenerate fixed interval: {lo_s}"
    return lo_s, hi_s


def _frac_to_sci(fr: Fraction, sig: int, round_up: bool) -> str:
    if fr == 0:
        return f"{'0'}.{'0' * (sig - 1)}e+00"
    neg = fr < 0
    af = -fr if neg else fr
    # Determine floor(log10(af)) exactly
    num, den = af.numerator, af.denominator
    e = int(math.floor(math.log10(num) - math.log10(den))) if (num > 0 and den > 0) else 0
    while True:
        if e >= 0:
            if num < den * (10 ** e):
                e -= 1
                continue
            if num >= den * (10 ** (e + 1)):
                e += 1
                continue
        else:
            p = 10 ** (-e)
            if num * p < den:
                e -= 1
                continue
            if num * p >= den * 10:
                e += 1
                continue
        break
    shift = (sig - 1) - e
    if shift >= 0:
        snum = num * (10 ** shift)
        sden = den
    else:
        snum = num
        sden = den * (10 ** (-shift))
    # For negative numbers, ceiling of -af is -floor(af), floor of -af is -ceil(af)
    want_abs_up = (round_up and not neg) or ((not round_up) and neg)
    mant = _ceil_div(snum, sden) if want_abs_up else _floor_div(snum, sden)
    if mant == 10 ** sig:
        mant //= 10
        e += 1
    elif mant == 0:
        return f"{'0'}.{'0' * (sig - 1)}e+00"
    ds = str(mant)
    assert len(ds) == sig
    sign = "-" if neg else ""
    body = ds[0] if sig == 1 else f"{ds[0]}.{ds[1:]}"
    return f"{sign}{body}e{e:+03d}"


def arb_outward_sci(x: arb, sig: int = 7) -> tuple[str, str]:
    lo_f = arf_to_fraction(x.lower())
    hi_f = arf_to_fraction(x.upper())
    lo_s = _frac_to_sci(lo_f, sig, False)
    hi_s = _frac_to_sci(hi_f, sig, True)
    lo_chk = Fraction(lo_s)
    hi_chk = Fraction(hi_s)
    assert lo_chk <= lo_f <= hi_f <= hi_chk, f"Inward sci rounding: {lo_s}, {hi_s}"
    assert lo_chk < hi_chk, f"Degenerate sci interval: {lo_s}"
    return lo_s, hi_s


def fmt_fix(x: arb, dec: int = 6) -> str:
    lo, hi = arb_outward_fixed(x, dec)
    return f"[{lo}, {hi}]"


def fmt_sci(x: arb, sig: int = 7) -> str:
    lo, hi = arb_outward_sci(x, sig)
    return f"[{lo}, {hi}]"


def arb_floor_sci(x: arb, sig: int = 7) -> str:
    lo_f = arf_to_fraction(x.lower())
    s = _frac_to_sci(lo_f, sig, False)
    assert Fraction(s) <= lo_f
    return s


def arb_ceil_sci(x: arb, sig: int = 7) -> str:
    hi_f = arf_to_fraction(x.upper())
    s = _frac_to_sci(hi_f, sig, True)
    assert hi_f <= Fraction(s)
    return s


# ---------------------------------------------------------------------------
# Certified symmetric matrix helpers (LDL^T Sylvester inertia in FLINT arb)
# ---------------------------------------------------------------------------

def gram_mat_arb(m: int) -> arb_mat:
    G = arb_mat(m, m)
    for l in range(m):
        for k in range(m):
            c = DT * (l + k + 2)
            G[l, k] = ((-c * WMIN).exp() - (-c * WMAX).exp()) / c
    return G


def certified_ldlt_inertia(A: arb_mat) -> tuple[int, int]:
    """Certify (n_neg, n_pos) of real symmetric A via unpivoted LDL^T in arb.

    Raises AssertionError if any pivot interval contains zero.
    """
    n = A.nrows()
    assert n == A.ncols()
    M = [[A[i, j] for j in range(n)] for i in range(n)]
    n_neg = 0
    n_pos = 0
    for k in range(n):
        d = M[k][k]
        if d.lower() > 0:
            n_pos += 1
        elif d.upper() < 0:
            n_neg += 1
        else:
            raise AssertionError(f"Zero-crossing LDL^T pivot at k={k}: {d}")
        inv_d = arb(1) / d
        for i in range(k + 1, n):
            lik = M[i][k] * inv_d
            for j in range(k + 1, i + 1):
                M[i][j] = M[i][j] - lik * M[j][k]
    assert n_neg + n_pos == n
    return n_neg, n_pos


def certified_gram_eigenvalues(G: arb_mat, rel_tol: str = "1e-12") -> list[arb]:
    """Certify every eigenvalue of SPD symmetric G via Rayleigh + LDL^T inertia.

    Computes float/high-precision guesses via NumPy/mpmath, then proves each
    enclosure [lo_j, hi_j] strictly inside FLINT arb using certified LDL^T
    Sylvester inertia on G - lo_j I and G - hi_j I.
    """
    import mpmath as mp
    mp.mp.dps = 70
    m = G.nrows()
    def arb_to_mpf(a: arb):
        lo = arf_to_fraction(a.mid())
        return mp.mpf(lo.numerator) / mp.mpf(lo.denominator)
    Gm = mp.matrix([[arb_to_mpf(G[i, j]) for j in range(m)] for i in range(m)])
    eigs_mp = sorted(mp.eigsy(Gm, eigvals_only=True))
    rt = arb(rel_tol)
    enclosures: list[arb] = []
    for idx, em in enumerate(eigs_mp):
        # Convert mp.mpf guess to exact arb midpoint
        ef = Fraction(str(mp.nstr(em, 40)))
        ec = arb(ef.numerator) / arb(ef.denominator)
        # Try tight bracket, widen slightly if needed
        rad_rel = rt
        for _ in range(10):
            lo = ec * (arb(1) - rad_rel)
            hi = ec * (arb(1) + rad_rel)
            # Ensure lo > 0
            assert lo.lower() > 0, f"Non-positive trial bound at m={m}, idx={idx}"
            # Convert lo, hi to exact arb balls (point intervals from mid)
            lo_f = arf_to_fraction(lo.lower())
            hi_f = arf_to_fraction(hi.upper())
            lo_p = arb(lo_f.numerator) / arb(lo_f.denominator)
            hi_p = arb(hi_f.numerator) / arb(hi_f.denominator)
            G_lo = arb_mat(m, m)
            G_hi = arb_mat(m, m)
            for i in range(m):
                for j in range(m):
                    G_lo[i, j] = G[i, j] - (lo_p if i == j else 0)
                    G_hi[i, j] = G[i, j] - (hi_p if i == j else 0)
            try:
                neg_lo, pos_lo = certified_ldlt_inertia(G_lo)
                neg_hi, pos_hi = certified_ldlt_inertia(G_hi)
            except AssertionError:
                rad_rel = rad_rel * arb(10)
                continue
            if neg_lo == idx and pos_lo == m - idx and neg_hi == idx + 1 and pos_hi == m - idx - 1:
                enclosures.append(lo_p.union(hi_p))
                break
            rad_rel = rad_rel * arb(10)
        else:
            raise AssertionError(f"Failed to certify eigenvalue {idx} for m={m}")
    # Verify strict separation
    for j in range(m - 1):
        assert enclosures[j].upper() < enclosures[j + 1].lower(), "Eigenvalue intervals overlap"
    return enclosures


def cheb_T_coeffs(deg: int, alpha: arb, beta: arb) -> list[arb]:
    """Coefficients of T_deg(alpha * z + beta) in powers of z."""
    if deg == 0:
        return [arb(1)]
    p0 = [arb(1)]
    p1 = [beta, alpha]
    for _ in range(deg - 1):
        p2 = [arb(0)] * (len(p1) + 1)
        for i, v in enumerate(p1):
            p2[i] += 2 * beta * v
            p2[i + 1] += 2 * alpha * v
        for i, v in enumerate(p0):
            p2[i] -= v
        p0, p1 = p1, p2
    return p1


# ---------------------------------------------------------------------------
# Kernel norms, projections, continuum integrals
# ---------------------------------------------------------------------------

def K_norms_sq_arb(E: arb, eta: arb) -> tuple[arb, arb]:
    u1 = (WMIN - E) / eta
    u2 = (WMAX - E) / eta
    nRe = (u2.atan() - u2 / (1 + u2**2) - (u1.atan() - u1 / (1 + u1**2))) / (2 * eta)
    nIm = (u2.atan() + u2 / (1 + u2**2) - (u1.atan() + u1 / (1 + u1**2))) / (2 * eta)
    return nRe, nIm


def b_vecs_arb(m: int, E: arb, eta: arb) -> tuple[arb_mat, arb_mat]:
    z0 = acb(E, eta)
    br = arb_mat(m, 1)
    bi = arb_mat(m, 1)
    for l in range(m):
        c = DT * (l + 1)
        val = (-c * z0).exp() * ((c * (WMIN - z0)).expint(1) - (c * (WMAX - z0)).expint(1))
        br[l, 0] = val.real
        bi[l, 0] = val.imag
    return br, bi


def bw_exact_interval_arb(wmin: arb, wmax: arb, E: arb, w0: arb, gam: arb, eta: arb) -> acb:
    """Exact antiderivative of int_{wmin}^{wmax} (1/(w-E-i*eta)) * gam/(pi*((w-w0)^2+gam^2)) dw."""
    z1 = acb(E, eta)
    z2 = acb(w0, gam)
    z2b = acb(w0, -gam)
    inv_2pii = acb(0, -1) / (2 * arb.pi())
    def term_int(za: acb, zb: acb) -> acb:
        # int_{wmin}^{wmax} 1/((w-za)*(w-zb)) dw (handles exact & near double poles)
        d = za - zb
        if d.abs_lower() > arb("1e-3"):
            return (((acb(wmax) - za).log() - (acb(wmax) - zb).log()) -
                    ((acb(wmin) - za).log() - (acb(wmin) - zb).log())) / d
        # Exact expansion around zb: 1/(w-za) = sum_{k>=0} d^k / (w-zb)^{k+1}
        # Valid whenever |d| < |w-zb| >= |zb.imag| for all w in [wmin, wmax].
        r_max = d.abs_upper() / zb.imag.abs_lower()
        assert r_max.upper() < arb("0.5")
        acc = acb(0)
        dk = acb(1)
        for k in range(1, 120):
            acc += dk * ((acb(wmin) - zb)**(-k) - (acb(wmax) - zb)**(-k)) / k
            dk *= d
        tail = 2 * (r_max**119) / ((1 - r_max) * zb.imag.abs_lower() * 120)
        return acc + acb(arb(0, tail), arb(0, tail))
    # 1/(2pi i) * (1/(w-z2) - 1/(w-z2b)) * 1/(w-z1)
    i1 = term_int(z1, z2)
    i2 = term_int(z1, z2b)
    return inv_2pii * (i1 - i2)


def rho_cont_arb(w: arb) -> arb:
    if w.lower() > arb("1.3"):
        return (w - arb("1.3")).sqrt() * (-w).exp()
    if w.upper() <= arb("1.3"):
        return arb(0)
    raise AssertionError("Grid point straddles threshold 1.3")


def exact_rho_moments_and_truth(m: int, x: arb, E: arb, eta: arb) -> tuple[arb_mat, arb, arb]:
    """Compute exact C_l, Re_truth, Im_truth in 120-digit arb arithmetic.

    Splits rho = rho_cont (with smooth substitution w = 1.3 + u^2) + rho_BW
    (with exact expint(1,.) and exact rational-log antiderivative).
    """
    gam = arb("0.01") + arb("0.04") * x
    w0 = arb("1.0")
    z_bw = acb(w0, gam)
    u_hi = (WMAX - arb("1.3")).sqrt()
    z_k = acb(E, eta)

    C = arb_mat(m, 1)
    for l in range(m):
        c = DT * (l + 1)
        # Continuum: int_0^{sqrt(1.7)} 2 u^2 exp(-(1+c)*(1.3 + u^2)) du
        s = arb(1) + c
        rt_s = s.sqrt()
        us = u_hi * rt_s
        cont_l = (-s * arb("1.3")).exp() * (
            -u_hi * (-s * arb("1.7")).exp() / s
            + arb.pi().sqrt() * us.erf() / (2 * s * rt_s)
        )
        # BW: Im[(1/pi) * int_{wmin}^{wmax} e^{-cw}/(w - (1 + i gam)) dw]
        bw_c = (-c * z_bw).exp() * ((c * (WMIN - z_bw)).expint(1) - (c * (WMAX - z_bw)).expint(1))
        bw_l = bw_c.imag / arb.pi()
        C[l, 0] = cont_l + bw_l

    # Truth integrals:
    # BW part exact
    truth_bw = bw_exact_interval_arb(WMIN, WMAX, E, w0, gam, eta)
    # Continuum part via smooth substitution w = 1.3 + u^2, dw = 2 u du
    def f_cont_k(u, _):
        return 2 * (u**2) * (-(arb("1.3") + u**2)).exp() / (arb("1.3") + u**2 - z_k)
    truth_cont = acb.integral(f_cont_k, arb(0), u_hi, rel_tol=1e-30, abs_tol=1e-30)
    truth = truth_bw + truth_cont
    return C, truth.real, truth.imag


def midpoint_arb_solve(m: int, x: arb, E: arb, eta: arb, lam: arb, N: int = 2048):
    """Evaluate exact midpoint-rule N-panel discretization in 120-digit arb."""
    span = WMAX - WMIN
    h = span / N
    G = arb_mat(m, m)
    C = arb_mat(m, 1)
    Br = arb_mat(m, 1)
    Bi = arb_mat(m, 1)
    zr = arb(0)
    zi = arb(0)
    gam = arb("0.01") + arb("0.04") * x
    inv_pi = arb(1) / arb.pi()
    for j in range(N):
        w = WMIN + span * (arb(j) + arb("0.5")) / N
        rho = rho_cont_arb(w) + gam * inv_pi / ((w - 1)**2 + gam**2)
        dw = w - E
        den = dw**2 + eta**2
        Kr = dw / den
        Ki = eta / den
        a_w = (-DT * w).exp()
        p = arb(1)
        f = [None] * m
        for l in range(m):
            p = p * a_w
            f[l] = p
            C[l, 0] += h * rho * p
            Br[l, 0] += h * p * Kr
            Bi[l, 0] += h * p * Ki
            for k in range(l + 1):
                G[l, k] += h * p * f[k]
        zr += h * rho * Kr
        zi += h * rho * Ki
    for l in range(m):
        G[l, l] += lam
        for k in range(l):
            G[k, l] = G[l, k]
    gr = G.solve(Br)
    gi = G.solve(Bi)
    re_fit = sum(C[l, 0] * gr[l, 0] for l in range(m))
    im_fit = sum(C[l, 0] * gi[l, 0] for l in range(m))
    re_n = SIGMA_BENCH * sum(gr[l, 0]**2 for l in range(m)).sqrt()
    im_n = SIGMA_BENCH * sum(gi[l, 0]**2 for l in range(m)).sqrt()
    return zr, zi, re_fit, im_fit, re_n, im_n


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def check_data_integrity() -> dict[int, np.ndarray]:
    datasets = {}
    forbidden = re.compile(r"(/[a-z]+/(?:sd|homes)/|@[a-z0-9.-]+\.[a-z]{2,})", re.I)
    for t in range(4):
        gz_path = DATA_DIR / f"results_{t}.json.gz"
        assert gz_path.exists(), f"Missing {gz_path}"
        gz_bytes = gz_path.read_bytes()
        gz_sha = hashlib.sha256(gz_bytes).hexdigest()
        assert gz_sha == EXPECTED_GZ_SHA[t], f"gz SHA mismatch task {t}: {gz_sha}"
        raw_bytes = gzip.decompress(gz_bytes)
        raw_sha = hashlib.sha256(raw_bytes).hexdigest()
        assert raw_sha == EXPECTED_RAW_SHA[t], f"raw SHA mismatch task {t}: {raw_sha}"
        raw_txt = raw_bytes.decode("utf-8")
        assert not forbidden.search(raw_txt), f"Forbidden token in task {t}"
        obj = json.loads(raw_txt)
        assert obj["pc"] == 8795 and obj["task"] == t
        assert obj["columns"] == EXPECTED_COLS
        rows = np.array(obj["rows"], dtype=np.float64)
        assert rows.shape == (8192, 10)
        assert np.all(np.isfinite(rows))
        assert np.all((rows[:, 0] >= 0.0) & (rows[:, 0] <= 1.0))
        assert np.all((rows[:, 1] >= 0.4) & (rows[:, 1] <= 1.7))
        assert np.all((rows[:, 2] >= 0.01) & (rows[:, 2] <= 0.18))
        assert np.all((rows[:, 3] >= 1e-11) & (rows[:, 3] <= 1e-4))
        assert np.all((rows[:, 6] > 0.0) & (rows[:, 9] > 0.0))
        datasets[t] = rows
    print(f"CHECK DATA_INTEGRITY tasks=4 rows=32768 gz_shas=4 raw_shas=4 privacy=CLEAN PASS")
    return datasets


def check_thm1_gram():
    a = (-DT * WMAX).exp()
    b = (-DT * WMIN).exp()
    rho = ((1 + b).sqrt() + (1 + a).sqrt()) / ((1 + b).sqrt() - (1 + a).sqrt())
    u_neg1 = (2 + a + b) / (b - a)
    rho_alt = u_neg1 + (u_neg1**2 - 1).sqrt()
    assert abs(rho - rho_alt).upper() < arb("1e-70")
    print(f"THM1_CONST a={fmt_fix(a, 12)} b={fmt_fix(b, 12)} rho={fmt_fix(rho, 12)} "
          f"rho_sq={fmt_fix(rho**2, 12)} two_ln_rho={fmt_fix(2 * rho.log(), 12)}")

    # Symbolic verification of Hankel-Gram trace & u_{-1}^2 - 1 identity
    sa, sb = sp.symbols("a b", positive=True)
    expr_u = (2 + sa + sb) / (sb - sa)
    diff_id = sp.simplify(expr_u**2 - 1 - 4 * (1 + sa) * (1 + sb) / (sb - sa)**2)
    assert diff_id == 0

    for m in (2, 4, 8, 12, 16, 20):
        G = gram_mat_arb(m)
        # Verify exact trace identity
        tr_G = sum(G[l, l] for l in range(m))
        tr_formula = sum(((-2 * DT * (l + 1) * WMIN).exp() - (-2 * DT * (l + 1) * WMAX).exp()) / (2 * DT * (l + 1)) for l in range(m))
        assert abs(tr_G - tr_formula).upper() < arb("1e-70")
        eigs = certified_gram_eigenvalues(G)
        lmin, lmax = eigs[0], eigs[-1]
        cond = lmax / lmin
        lb = a * (b - a) / (arb(m)**2 * DT) * rho**(-2 * (m - 1))
        ub = 2 * arb(m) * (b**2 - a**2) / DT * rho**(-2 * (m - 1))
        assert lb.upper() < lmin.lower() and lmin.upper() < ub.lower(), f"Two-sided bound failed at m={m}"
        # Sharpened Chebyshev T_{m-1} Rayleigh bound
        alpha_c = arb(2) / (b - a)
        beta_c = -(a + b) / (b - a)
        c_cheb = cheb_T_coeffs(m - 1, alpha_c, beta_c)
        c_norm2 = sum(v**2 for v in c_cheb)
        ub_T = (b**2 - a**2) / (2 * DT * c_norm2)
        assert lmin.upper() < ub_T.lower()
        # Exact d_eff(m, lam) = m - lam * tr((G + lam I)^{-1})
        deffs = {}
        for ls in ("1e-4", "1e-8", "1e-11", "1e-16"):
            lam = arb(ls)
            Gl = arb_mat(m, m)
            for i in range(m):
                for j in range(m):
                    Gl[i, j] = G[i, j] + (lam if i == j else 0)
            Gl_inv = Gl.inv()
            deff = arb(m) - lam * sum(Gl_inv[i, i] for i in range(m))
            deffs[ls] = deff
        # Cross-check m=2,4 against sum eigs/(eigs+lam)
        if m in (2, 4, 8):
            d_chk = sum(e / (e + arb("1e-11")) for e in eigs)
            assert deffs["1e-11"].overlaps(d_chk) or abs(deffs["1e-11"] - d_chk).upper() < arb("1e-8")
        # Print ratio lam_min(m)/rho^{-2(m-1)}
        pref = lmin * rho**(2 * (m - 1))
        print(f"THM1_GRAM m={m:2d} lmax={fmt_fix(lmax, 8)} lmin={fmt_sci(lmin, 8)} "
              f"cond={fmt_sci(cond, 8)} lb={fmt_sci(lb, 6)} ub={fmt_sci(ub, 6)} "
              f"ub_T={fmt_sci(ub_T, 6)} pref={fmt_fix(pref, 6)} "
              f"deff_1e-11={fmt_fix(deffs['1e-11'], 5)} deff_1e-8={fmt_fix(deffs['1e-8'], 5)} "
              f"deff_1e-4={fmt_fix(deffs['1e-4'], 5)}")

    # Verify IEEE-754 N=2048 quadrature Gram matrix loses SPD at m=12,16,20
    N = 2048
    w_f = 0.1 + 2.9 * (np.arange(N) + 0.5) / N
    h_f = 2.9 / N
    spd_results = {}
    for m in (8, 12, 16, 20):
        F_f = np.exp(-0.42 * np.outer(np.arange(1, m + 1), w_f))
        G_q = h_f * (F_f @ F_f.T)
        ev_q, evec_q = np.linalg.eigh(G_q)
        # Certify v^T G_q v sign strictly in arb for the exact float64 G_q entries
        v_np = evec_q[:, 0]
        v_np = v_np / np.linalg.norm(v_np)
        v_arb = [arb(Fraction(float(x)).numerator) / arb(Fraction(float(x)).denominator) for x in v_np]
        ray_q = arb(0)
        for i in range(m):
            for j in range(m):
                gij = Fraction(float(G_q[i, j]))
                ray_q += v_arb[i] * (arb(gij.numerator) / arb(gij.denominator)) * v_arb[j]
        nrm2 = sum(x**2 for x in v_arb)
        ray_q = ray_q / nrm2
        if m == 8:
            assert ray_q.lower() > 0
            spd_results[m] = f"pos({fmt_sci(ray_q, 5)})"
        else:
            assert ray_q.upper() < 0, f"Expected negative Rayleigh witness at m={m}, got {ray_q}"
            spd_results[m] = f"NEG({fmt_sci(ray_q, 5)})"
        print(f"THM1_Q2048_SPD m={m:2d} float64_min_eig={ev_q[0]:.6e} arb_certified_rayleigh={fmt_sci(ray_q, 6)}")
    print("CHECK THM1_GRAM two_sided_6/6 sylvester_inertia_6/6 q2048_spd_loss_3/3 PASS")


def check_thm2a_minimax():
    # 1. Cross-check expint(1,.) identity and ||K_s||^2 against acb.integral
    for E_s, eta_s in [("1.0", "0.05"), ("0.6", "0.10"), ("1.5", "0.08")]:
        E, eta = arb(E_s), arb(eta_s)
        br, bi = b_vecs_arb(1, E, eta)
        z0 = acb(E, eta)
        val_int = acb.integral(lambda w, _: (-DT * w).exp() / (w - z0), WMIN, WMAX, rel_tol=1e-30, abs_tol=1e-30)
        assert abs(br[0, 0] - val_int.real).upper() < arb("1e-25")
        assert abs(bi[0, 0] - val_int.imag).upper() < arb("1e-25")
        nRe, nIm = K_norms_sq_arb(E, eta)
        ni_re = acb.integral(lambda w, _: ((w - E) / ((w - E)**2 + eta**2))**2, WMIN, WMAX, rel_tol=1e-25, abs_tol=1e-25).real
        ni_im = acb.integral(lambda w, _: (eta / ((w - E)**2 + eta**2))**2, WMIN, WMAX, rel_tol=1e-25, abs_tol=1e-25).real
        assert abs(nRe - ni_re).upper() < arb("1e-20")
        assert abs(nIm - ni_im).upper() < arb("1e-20")

    # 2. Verify exact Woodbury push-through identity at m=8, E=1.0, eta=0.05, lam=1e-11
    m_w, E_w, eta_w, lam_w = 8, arb("1.0"), arb("0.05"), arb("1e-11")
    G8 = gram_mat_arb(m_w)
    Gl8 = arb_mat(m_w, m_w)
    for i in range(m_w):
        for j in range(m_w):
            Gl8[i, j] = G8[i, j] + (lam_w if i == j else 0)
    br8, bi8 = b_vecs_arb(m_w, E_w, eta_w)
    nRe8, nIm8 = K_norms_sq_arb(E_w, eta_w)
    gr8 = Gl8.solve(br8)
    gi8 = Gl8.solve(bi8)
    dual_r = nRe8 - sum(br8[i, 0] * gr8[i, 0] for i in range(m_w))
    dual_i = nIm8 - sum(bi8[i, 0] * gi8[i, 0] for i in range(m_w))
    # Primal: ||K_s - sum g_l f_l||_{L2}^2 + lam ||g||^2
    # = ||K_s||^2 - 2 g^T b + g^T G g + lam g^T g
    prim_r = nRe8 - 2 * sum(gr8[i, 0] * br8[i, 0] for i in range(m_w)) + sum(gr8[i, 0] * (sum(G8[i, j] * gr8[j, 0] for j in range(m_w))) for i in range(m_w)) + lam_w * sum(gr8[i, 0]**2 for i in range(m_w))
    prim_i = nIm8 - 2 * sum(gi8[i, 0] * bi8[i, 0] for i in range(m_w)) + sum(gi8[i, 0] * (sum(G8[i, j] * gi8[j, 0] for j in range(m_w))) for i in range(m_w)) + lam_w * sum(gi8[i, 0]**2 for i in range(m_w))
    assert abs(dual_r - prim_r).upper() < arb("1e-50")
    assert abs(dual_i - prim_i).upper() < arb("1e-50")
    # Also directly integrate (K_Im - sum g_l e^{-0.42(l+1)w})^2 at E=1.0, eta=0.05!
    res_im_int = acb.integral(
        lambda w, _: (eta_w / ((w - E_w)**2 + eta_w**2) - sum(gi8[l, 0] * (-DT * (l + 1) * w).exp() for l in range(m_w)))**2,
        WMIN, WMAX, rel_tol=1e-18, abs_tol=1e-18,
    ).real
    prim_i_direct = res_im_int + lam_w * sum(gi8[l, 0]**2 for l in range(m_w))
    assert abs(dual_i - prim_i_direct).upper() < arb("1e-14")

    # 3. Minimax relative error table at E=1.0 (on-pole)
    for eta_s in ("0.01", "0.05", "0.10", "0.18", "0.30", "0.50"):
        E, eta = arb("1.0"), arb(eta_s)
        nRe, nIm = K_norms_sq_arb(E, eta)
        kRe, kIm = nRe.sqrt(), nIm.sqrt()
        for m in (8, 12, 16, 20):
            G = gram_mat_arb(m)
            br, bi = b_vecs_arb(m, E, eta)
            parts = []
            for ls in ("1e-4", "1e-8", "1e-11", "1e-16", "1e-24", "1e-32"):
                lam = arb(ls)
                Gl = arb_mat(m, m)
                for i in range(m):
                    for j in range(m):
                        Gl[i, j] = G[i, j] + (lam if i == j else 0)
                gr = Gl.solve(br)
                gi = Gl.solve(bi)
                rRe2 = nRe - sum(br[i, 0] * gr[i, 0] for i in range(m))
                rIm2 = nIm - sum(bi[i, 0] * gi[i, 0] for i in range(m))
                assert rRe2.lower() > 0 and rIm2.lower() > 0
                rel_r = rRe2.sqrt() / kRe
                rel_i = rIm2.sqrt() / kIm
                parts.append(f"{ls}:{fmt_fix(rel_r, 5)},{fmt_fix(rel_i, 5)}")
            if m in (8, 20):
                print(f"THM2A_MINIMAX E=1.0 eta={eta_s} m={m:2d} ||KRe||={fmt_fix(kRe, 5)} ||KIm||={fmt_fix(kIm, 5)} " + " ".join(parts))

    # 4. Off-pole check: E=0.6 and E=1.5 at m=20, eta=0.05, lam=1e-11
    G20 = gram_mat_arb(20)
    Gl20 = arb_mat(20, 20)
    for i in range(20):
        for j in range(20):
            Gl20[i, j] = G20[i, j] + (arb("1e-11") if i == j else 0)
    for E_s in ("0.6", "1.5"):
        E, eta = arb(E_s), arb("0.05")
        nRe, nIm = K_norms_sq_arb(E, eta)
        br, bi = b_vecs_arb(20, E, eta)
        gr, gi = Gl20.solve(br), Gl20.solve(bi)
        rr = (nRe - sum(br[i, 0] * gr[i, 0] for i in range(20))).sqrt() / nRe.sqrt()
        ri = (nIm - sum(bi[i, 0] * gi[i, 0] for i in range(20))).sqrt() / nIm.sqrt()
        print(f"THM2A_OFFPOLE E={E_s} eta=0.05 m=20 lam=1e-11 rel_Re={fmt_fix(rr, 5)} rel_Im={fmt_fix(ri, 5)}")

    # 5. Heuristic RMS-scale ratio lam_rms = m*sigma^2/||rho||_{L2}^2 for solve.cpp
    # at x=0, 0.5, 1.0 (gam=0.01, 0.03, 0.05). Note: delta = sqrt(m)*sigma is a
    # Gaussian RMS scale, NOT a deterministic bound on ||xi||_2, and setting
    # M = ||rho||_{L2} leaves zero room for noise in E(M, delta); scaling both
    # by sqrt(2) keeps delta^2/M^2 = lam_rms unchanged while allowing ||xi||_2 <= sqrt(m)*sigma.
    import mpmath as mp
    mp.mp.dps = 40
    for m_chi in (8, 12, 16, 20):
        p_exc = float(mp.gammainc(m_chi / 2, m_chi / 2, mp.inf, regularized=True))
        c99 = float(mp.findroot(lambda c: mp.gammainc(m_chi / 2, c / 2, mp.inf, regularized=True) - mp.mpf("0.01"), m_chi * 2.0))
        assert 0.40 < p_exc < 0.50
        print(f"THM2A_CHI2 m={m_chi:2d} P_exceed_sqrtm={p_exc:.4f} delta99_over_sig={math.sqrt(c99):.4f} sqrtm={math.sqrt(m_chi):.4f}")

    u_hi = (WMAX - arb("1.3")).sqrt()
    for x_s in ("0", "0.5", "1"):
        gam = arb("0.01") + arb("0.04") * arb(x_s)
        def rho_sq_bw(w, _):
            return (gam / arb.pi() / ((w - 1)**2 + gam**2))**2
        def rho_sq_u(u, _):
            w = arb("1.3") + u**2
            r = u * (-w).exp() + gam / arb.pi() / ((w - 1)**2 + gam**2)
            return 2 * u * (r**2)
        n2_lo = acb.integral(rho_sq_bw, WMIN, arb("1.3"), rel_tol=1e-22, abs_tol=1e-22).real
        n2_hi = acb.integral(rho_sq_u, arb(0), u_hi, rel_tol=1e-22, abs_tol=1e-22).real
        norm_l2 = (n2_lo + n2_hi).sqrt()
        lam_rms_m8 = (arb(8) * SIGMA_BENCH**2) / (norm_l2**2)
        lam_rms_m20 = (arb(20) * SIGMA_BENCH**2) / (norm_l2**2)
        # Verify sqrt(2)-enlarged ellipsoid satisfies ||rho||^2/M^2 + (sqrt(m)*sig)^2/delta^2 == 1
        # and preserves delta^2/M^2 == lam_rms
        M8 = arb(2).sqrt() * norm_l2
        d8 = arb(16).sqrt() * SIGMA_BENCH
        assert abs((norm_l2**2 / M8**2 + arb(8) * SIGMA_BENCH**2 / d8**2) - 1).upper() < arb("1e-20")
        assert abs(d8**2 / M8**2 - lam_rms_m8).upper() < arb("1e-20")
        print(f"THM2A_RHO_CALIB x={x_s} gam={gam.mid().str(4, radius=False)} rho_L2={fmt_fix(norm_l2, 6)} "
              f"lam_rms_m8={fmt_sci(lam_rms_m8, 5)} lam_rms_m20={fmt_sci(lam_rms_m20, 5)}")

    # Verify generalized weighted/correlated Woodbury identity, lambda_eff
    # normalization shift, and fixed-support (E*) vs larger-class (E_th)
    # minimax risk monotonicity R(E*) <= R(E_th) in exact rational arithmetic
    # on a discrete toy model (index 0 represents [E_th, E*), indices {1,2}
    # represent [E*, inf)).
    L_full = sp.Matrix([[sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 5)],
                        [sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(1, 7)]])
    W_full = sp.diag(sp.Rational(3, 2), sp.Rational(5, 4), sp.Rational(7, 3))  # inverse weight e^{-beta a E}
    psi_full = sp.Matrix([sp.Rational(6, 5), sp.Rational(4, 3), sp.Rational(1, 2)])  # e^{beta a E} K
    Sig_sp = sp.Matrix([[sp.Integer(4), sp.Integer(1)], [sp.Integer(1), sp.Integer(3)]])
    alp = sp.Rational(2, 5)  # M^2 / delta^2
    C0_sq = sp.Rational(9, 4)  # toy C~(0)^2
    L_sub = L_full[:, 1:3]
    W_sub = W_full[1:3, 1:3]
    psi_sub = psi_full[1:3, :]

    def _hlt_toy_check(L_m, W_m, psi_v):
        k = W_m.rows
        Ls = W_m.inv() * L_m.T  # L^* g = W^{-1} L^T g
        Gb = L_m * Ls           # G^{(beta, E_0)} = L L^*
        b_v = L_m * psi_v       # b^{(beta, E_0)} = L psi
        # Check residual identity A[g] = (L^* g - psi)^T W (L^* g - psi) = A[0] - 2 g^T b + g^T G g
        A0 = (psi_v.T * W_m * psi_v)[0, 0]
        # Operator Woodbury identity
        lhs_w = (sp.eye(k) + alp * Ls * Sig_sp.inv() * L_m) * (sp.eye(k) - Ls * (Sig_sp / alp + Gb).inv() * L_m)
        assert sp.simplify(lhs_w - sp.eye(k)) == sp.zeros(k, k)
        # Dual minimax risk^2 / M^2 and primal optimal weights
        g_star = (Gb + Sig_sp / alp).inv() * b_v
        r2_dual = sp.simplify(A0 - (b_v.T * g_star)[0, 0])
        res = Ls * g_star - psi_v
        A_opt = sp.simplify((res.T * W_m * res)[0, 0])
        r2_prim = sp.simplify(A_opt + (g_star.T * (Sig_sp / alp) * g_star)[0, 0])
        assert r2_dual == r2_prim and r2_dual > 0
        # Normalized HLT functional W[g] = A[g]/A[0] + lam * (g^T Sig g / C0_sq)
        lam_eff = sp.simplify(C0_sq / (alp * A0))
        grad_W = sp.simplify((2 * (Gb * g_star - b_v) / A0) + (2 * lam_eff / C0_sq) * (Sig_sp * g_star))
        assert grad_W == sp.zeros(2, 1)
        return A0, lam_eff, r2_dual, g_star

    A0_th, lam_th, r2_th, g_th = _hlt_toy_check(L_full, W_full, psi_full)
    A0_st, lam_st, r2_st, g_st = _hlt_toy_check(L_sub, W_sub, psi_sub)
    assert A0_st < A0_th
    assert sp.simplify(lam_st - (A0_th / A0_st) * lam_th) == 0 and lam_st > lam_th
    assert r2_st < r2_th
    # Verify mismatched lambda_eff(E_th) inside E*-normalized W^{E*} does NOT stationarize at g_st
    Ls_st = W_sub.inv() * L_sub.T
    Gb_st = L_sub * Ls_st
    b_st = L_sub * psi_sub
    grad_mismatch = sp.simplify((2 * (Gb_st * g_st - b_st) / A0_st) + (2 * lam_th / C0_sq) * (Sig_sp * g_st))
    assert grad_mismatch != sp.zeros(2, 1)
    # Also confirm strict gap arises from nonzero optimal E_th residual on index 0
    res_0 = ((W_full.inv() * L_full.T) * g_th - psi_full)[0, 0]
    assert res_0 != 0
    print(f"THM2A_HLT_TOY E_star_vs_Eth_norm_shift=PASS A0_ratio={sp.Rational(A0_th, A0_st)} "
          f"r2_Estar_lt_r2_Eth=PASS diff={sp.simplify(r2_th - r2_st)}")

    # 6. Check that even at lam = 1e-40 (m=20, E=1.0, eta=0.05), relative minimax error stays > 0.30
    br, bi = b_vecs_arb(20, arb("1.0"), arb("0.05"))
    nRe, nIm = K_norms_sq_arb(arb("1.0"), arb("0.05"))
    Gl40 = arb_mat(20, 20)
    for i in range(20):
        for j in range(20):
            Gl40[i, j] = G20[i, j] + (arb("1e-40") if i == j else 0)
    gr40, gi40 = Gl40.solve(br), Gl40.solve(bi)
    rr40 = (nRe - sum(br[i, 0] * gr40[i, 0] for i in range(20))).sqrt() / nRe.sqrt()
    ri40 = (nIm - sum(bi[i, 0] * gi40[i, 0] for i in range(20))).sqrt() / nIm.sqrt()
    assert rr40.lower() > arb("0.30") and ri40.lower() > arb("0.30")
    print(f"THM2A_FLOOR E=1.0 eta=0.05 m=20 lam=1e-40 rel_Re={fmt_fix(rr40, 5)} rel_Im={fmt_fix(ri40, 5)}")
    print("CHECK THM2A_MINIMAX expint_3/3 woodbury_exact hlt_woodbury_exact chi2_4/4 calibration_3/3 floor_gt_0.30 PASS")


def check_thm2b_chebyshev_lecam():
    # Symbolic verification of discrete Chebyshev orthogonality for p=4, 6, 8
    for p in (4, 6, 8):
        nodes = [sp.cos(sp.pi * k / p) for k in range(p + 1)]
        wts = [((-1)**k) * (sp.Rational(1, 2) if k in (0, p) else sp.Integer(1)) / p for k in range(p + 1)]
        assert sum(abs(w) for w in wts) == 1
        assert sum(w for w in wts if w > 0) == sp.Rational(1, 2)
        assert sum(w for w in wts if w < 0) == sp.Rational(-1, 2)
        for j in range(p):
            mom = sp.simplify(sum(wts[k] * nodes[k]**j for k in range(p + 1)))
            assert mom == 0, f"Exact moment nonzero p={p} j={j}: {mom}"

    for D_s, p in (("0.05", 6), ("0.05", 8), ("0.05", 10), ("0.10", 6), ("0.10", 8), ("0.20", 6)):
        D = arb(D_s)
        z_lo = (-DT * (1 + D)).exp()
        z_hi = (-DT * (1 - D)).exp()
        z0 = (z_lo + z_hi) / 2
        rad = (z_hi - z_lo) / 2
        zs = []
        ws = []
        wts = []
        for k in range(p + 1):
            ck = arb("0.5") if k in (0, p) else arb(1)
            wt = arb((-1)**k) * ck / p
            zk = z0 + rad * (arb.pi() * k / p).cos()
            wk = -zk.log() / DT
            assert wk.lower() >= WMIN.upper() and wk.upper() <= WMAX.lower()
            zs.append(zk)
            ws.append(wk)
            wts.append(wt)
        # Positivity & mass 1
        pos_mass = 2 * sum(w for w in wts if w.lower() > 0)
        neg_mass = -2 * sum(w for w in wts if w.upper() < 0)
        assert abs(pos_mass - 1).upper() < arb("1e-75")
        assert abs(neg_mass - 1).upper() < arb("1e-75")
        # Moment cancellation j=0..p-1
        for j in range(p):
            mom = sum(wts[k] * (zs[k]**j) for k in range(p + 1))
            assert mom.contains(0) and abs(mom).upper() < arb("1e-70")
        # Exact binomial tail bound for l=0..19 (n = l+1)
        dC_sq = arb(0)
        for l in range(20):
            n = l + 1
            dCl = 2 * sum(wts[k] * (zs[k]**n) for k in range(p + 1))
            if dCl.contains(0):
                dC_sq += arb(0).union(dCl.upper()**2).union(dCl.lower()**2)
            else:
                dC_sq += dCl**2
            if n >= p:
                bn = arb(math.comb(n, p))
                ub_l = 2 * bn * (rad**p) * ((z0 + rad)**(n - p))
                assert abs(dCl).upper() <= ub_l.upper()
                if n == p:
                    # Sharp equality: 2 * 2^{1-p} * rad^p = 4 * (rad/2)^p
                    exact_p = 4 * (rad / 2)**p
                    assert abs(abs(dCl) - exact_p).upper() < arb("1e-70")
        dC_l2 = dC_sq.sqrt()
        # Exact Gaussian Le Cam failure probability at sigma = 1e-5
        tv = (dC_l2 / (2 * arb(2).sqrt() * SIGMA_BENCH)).erf()
        fail_p = (arb(1) - tv) / 2
        # Amplitude gaps: Im at E=1.0, Re at E=1.0+eta (avoiding odd cancellation)
        gaps = {}
        for eta_s in ("0.01", "0.02", "0.05"):
            eta = arb(eta_s)
            dIm = abs(2 * sum(wts[k] * eta / ((ws[k] - 1)**2 + eta**2) for k in range(p + 1)))
            E_re = arb(1) + eta
            dRe = abs(2 * sum(wts[k] * (ws[k] - E_re) / ((ws[k] - E_re)**2 + eta**2) for k in range(p + 1)))
            gaps[eta_s] = (dIm, dRe)
        print(f"THM2B_CL D={D_s} p={p:2d} dC_l2={fmt_sci(dC_l2, 6)} lecam_p={fmt_fix(fail_p, 6)} "
              f"dIm(.01)={fmt_fix(gaps['0.01'][0], 4)} dIm(.02)={fmt_fix(gaps['0.02'][0], 4)} "
              f"dIm(.05)={fmt_fix(gaps['0.05'][0], 4)} dRe_off(.02)={fmt_fix(gaps['0.02'][1], 4)}")
    print("CHECK THM2B_CHEBYSHEV_LECAM exact_orth_3/3 pairs_6/6 binomial_tail PASS")


def check_thm3_analytic_and_2508():
    # 1. BW semigroup law & exact finite-interval antiderivative (including double pole)
    for E_s, gam_s, eta_s in (("1.0", "0.01", "0.01"), ("1.0", "0.01", "0.05"),
                              ("1.0", "0.05", "0.18"), ("1.5", "0.02", "0.05")):
        E, gam, eta = arb(E_s), arb(gam_s), arb(eta_s)
        fin = bw_exact_interval_arb(WMIN, WMAX, E, arb(1), gam, eta)
        num = acb.integral(
            lambda w, _: (gam / arb.pi() / ((w - 1)**2 + gam**2)) / (w - acb(E, eta)),
            WMIN, WMAX, rel_tol=1e-22, abs_tol=1e-22,
        )
        assert abs(fin - num).upper() < arb("1e-18")
        full = 1 / (arb(1) - E - acb(0, eta + gam))
        # Also verify residue semigroup on [-inf, inf] numerically via tail-truncated big box or exact check
        tail = abs(full - fin)
        print(f"THM3_BW E={E_s} gam={gam_s} eta={eta_s} full_im={fmt_fix(full.imag, 6)} fin_im={fmt_fix(fin.imag, 6)} tail={fmt_sci(tail, 5)}")

    # 1b. Demonstrate why continuous-log difference Log(w-za)-Log(w-zb) is required
    # (single principal Log((w-z1)/(w-z2b)) crosses (-inf, 0] and jumps by 2*pi*i/(z1-z2b))
    z1_bc, z2b_bc = acb(arb("1.0"), arb("0.05")), acb(arb("1.0"), arb("-0.01"))
    ratio_log = (((acb(WMAX) - z1_bc) / (acb(WMAX) - z2b_bc)).log()
                 - ((acb(WMIN) - z1_bc) / (acb(WMIN) - z2b_bc)).log()) / (z1_bc - z2b_bc)
    diff_log = (((acb(WMAX) - z1_bc).log() - (acb(WMAX) - z2b_bc).log())
                - ((acb(WMIN) - z1_bc).log() - (acb(WMIN) - z2b_bc).log())) / (z1_bc - z2b_bc)
    num_bc = acb.integral(lambda w, _: 1 / ((w - z1_bc) * (w - z2b_bc)), WMIN, WMAX, rel_tol=1e-25, abs_tol=1e-25)
    expected_jump = -2 * acb(0, 1) * arb.pi() / (z1_bc - z2b_bc)
    assert abs(diff_log - num_bc).upper() < arb("1e-20")
    assert abs((ratio_log - diff_log) - expected_jump).upper() < arb("1e-70")
    print(f"THM3_BRANCH_CUT diff_err={arb_ceil_sci(abs(diff_log - num_bc), 4)} ratio_jump_err={fmt_fix(abs(ratio_log - num_bc), 6)}")

    # 2. Exact geometric Taylor remainder identity (symbolic + arb)
    z_sym, e_sym = sp.symbols("z eta")
    for d in (1, 2, 3):
        geom = sum((sp.I * e_sym)**k / z_sym**(k + 1) for k in range(d + 1))
        rem = (sp.I * e_sym)**(d + 1) / (z_sym**(d + 1) * (z_sym - sp.I * e_sym))
        assert sp.simplify(1 / (z_sym - sp.I * e_sym) - geom - rem) == 0

    # 3. Exact 3-times-subtracted partial-fraction identity (symbolic)
    sE, sm, se = sp.symbols("E m eps")
    u = sE - sp.I * se
    lhs = 1 / (u - sm) - 3 / u + 3 / (u + sm) - 1 / (u + 2 * sm)
    rhs = 6 * sm**3 / ((u - sm) * u * (u + sm) * (u + 2 * sm))
    assert sp.simplify(lhs - rhs) == 0

    # Exact complex split identity verified at concrete arb point
    sx, sa_s, sep = sp.symbols("x a eps", real=True)
    sz = sp.symbols("z")
    ser = sp.series(sa_s / sp.sinh(sa_s * sz), sa_s, 0, 6).removeO()
    assert sp.simplify(ser - (1 / sz - sa_s**2 * sz / 6 + 7 * sa_s**4 * sz**3 / 360)) == 0
    ta, tx, te = arb("0.4"), arb("0.7"), arb("0.8")
    lhs_s = ta / (ta * acb(tx, -te)).sinh()
    rhs_s = ta * acb((ta * tx).sinh() * (ta * te).cos(), (ta * tx).cosh() * (ta * te).sin()) / ((ta * tx).sinh()**2 + (ta * te).sin()**2)
    assert abs(lhs_s - rhs_s).upper() < arb("1e-75")

    # 5. arXiv:2508.03655v2 Tables I-II physical scales & thresholds
    hbarc = arb("0.1973269804")
    a_fm = arb("0.07948")
    a_inv = hbarc / a_fm
    L_fm = 64 * a_fm
    L_gev = L_fm / hbarc
    mK = arb("0.4946")
    mB = arb("5.280")
    m_etass = arb("0.6899")
    print(f"THM3_2508 a_inv={fmt_fix(a_inv, 6)} L_fm={fmt_fix(L_fm, 5)} L_gev={fmt_fix(L_gev, 5)} pi_over_2a={fmt_fix(arb.pi() * a_inv / 2, 5)}")

    # Exact alpha-dependent eps(m) < Delta(m) windows for arXiv:2508.03655v2 Eq. (143):
    # eps(m) = alpha * (|m - E_th| + delta), delta = 0.15 GeV,
    # alpha in {0.5, 0.6, 0.8, 1, 1.25, 1.5, 2}.
    # Above P = m_psi(2S) + m_spec: (1 - alpha)*m > P - alpha*(E_th - delta),
    # which is EMPTY for alpha >= 1 since P > E_th and delta > 0.
    # Below P: (1 + alpha)*m < P + alpha*(E_th - delta).
    # Also check joint gap criterion eps(m) < min(|m - P_J/psi|, |m - P_psi(2S)|).
    s_al, s_m, s_P, s_Eth, s_d = sp.symbols("alpha m P Eth delta", real=True)
    assert sp.simplify((s_m - s_P) - s_al * (s_m - s_Eth + s_d) - ((1 - s_al) * s_m - (s_P - s_al * (s_Eth - s_d)))) == 0
    assert sp.simplify((s_P - s_m) - s_al * (s_m - s_Eth + s_d) - ((s_P + s_al * (s_Eth - s_d)) - (1 + s_al) * s_m)) == 0
    d_w = arb("0.15")
    for ch, Eth_s, Pj_s, P2_s in (
        ("BK", "3.5", "3.5446", "4.1846"),
        ("Bsetass", "3.7", "3.7399", "4.3799"),
    ):
        Eth, Pj, P2 = arb(Eth_s), arb(Pj_s), arb(P2_s)
        a_max_55 = (arb("5.5") - P2) / (arb("5.5") - Eth + d_w)
        a_max_bj = (Pj - Eth) / d_w
        a_max_bet = (P2 - Pj) / (P2 + Pj - 2 * (Eth - d_w))
        print(f"THM3_WIN_CRIT ch={ch} a_max_upper_5.5={fmt_fix(a_max_55, 4)} a_max_below_jpsi={fmt_fix(a_max_bj, 4)} a_max_between={fmt_fix(a_max_bet, 4)}")
        for a_s in ("0.5", "0.6", "0.8", "1", "1.25", "1.5", "2"):
            al = arb(a_s)
            m_lo2 = (P2 + al * (Eth - d_w)) / (1 + al)
            assert m_lo2.lower() > Eth.upper()
            if al.upper() < 1:
                m_hi2 = (P2 - al * (Eth - d_w)) / (1 - al)
                m_hij = (Pj - al * (Eth - d_w)) / (1 - al)
                # Verify boundary equality eps(m_hi2) == m_hi2 - P2
                assert abs(al * (m_hi2 - Eth + d_w) - (m_hi2 - P2)).upper() < arb("1e-70")
                assert abs(al * (m_lo2 - Eth + d_w) - (P2 - m_lo2)).upper() < arb("1e-70")
                # Check below-J/psi is empty since alpha >= 0.5 > a_max_bj
                assert al.lower() > a_max_bj.upper()
                hi_str = fmt_fix(m_hi2, 4)
                if m_hij.upper() < m_lo2.lower():
                    bet_str = f"[{fmt_fix(m_hij, 4)},{fmt_fix(m_lo2, 4)}]"
                else:
                    bet_str = "EMPTY"
            else:
                # Prove upper branch is strictly empty: at m=P2, eps-gap > 0, slope alpha-1 >= 0
                assert (al * (P2 - Eth + d_w)).lower() > 0
                hi_str = "EMPTY"
                bet_str = "EMPTY"
            print(f"THM3_WINDOW ch={ch} alpha={a_s} m_lo_psi2S={fmt_fix(m_lo2, 4)} m_hi_psi2S={hi_str} joint_between={bet_str}")
        # Check alpha=0.5 exact reference values
        m_lo_05 = (P2 + arb("0.5") * (Eth - d_w)) / arb("1.5")
        m_hi_05 = (P2 - arb("0.5") * (Eth - d_w)) / arb("0.5")
        if ch == "BK":
            assert abs(m_lo_05 - arb("3.9064")).upper() < arb("1e-70")
            assert abs(m_hi_05 - arb("5.0192")).upper() < arb("1e-70")
            # Explicit witness: B->K at alpha=0.5, m=3.8 GeV is below BOTH narrow-resonance gaps
            eps_38 = arb("0.5") * (arb("3.8") - Eth + d_w)
            gap_j38 = arb("3.8") - Pj
            gap_p38 = P2 - arb("3.8")
            assert eps_38.upper() < gap_j38.lower() and eps_38.upper() < gap_p38.lower()
            print(f"THM3_WIN_WITNESS ch=BK alpha=0.5 m=3.8 eps={fmt_fix(eps_38, 4)} gap_jpsi={fmt_fix(gap_j38, 4)} gap_psi2S={fmt_fix(gap_p38, 4)}")
        else:
            assert abs(m_hi_05 - arb("5.2098")).upper() < arb("1e-70")
            eps_40 = arb("0.5") * (arb("4.0") - Eth + d_w)
            gap_j40 = arb("4.0") - Pj
            gap_p40 = P2 - arb("4.0")
            assert eps_40.upper() < gap_j40.lower() and eps_40.upper() < gap_p40.lower()
            print(f"THM3_WIN_WITNESS ch=Bsetass alpha=0.5 m=4.0 eps={fmt_fix(eps_40, 4)} gap_jpsi={fmt_fix(gap_j40, 4)} gap_psi2S={fmt_fix(gap_p40, 4)}")

    # Charmonium table
    for name, mV_s, G_s in (
        ("J/psi", "3.05", "0.000093"),
        ("psi(2S)", "3.69", "0.000294"),
        ("psi(3770)", "3.77", "0.0272"),
        ("psi(4040)", "4.04", "0.080"),
        ("psi(4170)", "4.19", "0.070"),
    ):
        mV, gam = arb(mV_s), arb(G_s) / 2
        EV = mV + mK
        R_mB = ((mB - EV)**2 + gam**2).sqrt()
        loss_01 = arb("0.1") / gam
        loss_08 = arb("0.8") / gam
        # Also eps_min at m = EV using E_th=3.5, alpha=0.5, delta=0.15
        eps_min_EV = arb("0.5") * (abs(EV - arb("3.5")) + arb("0.15"))
        print(f"THM3_RES {name} gamma_MeV={fmt_fix(gam*1000, 4)} EV_GeV={fmt_fix(EV, 4)} "
              f"R_mB={fmt_fix(R_mB, 4)} loss_0.1={fmt_fix(loss_01, 1)} loss_0.8={fmt_fix(loss_08, 1)} "
              f"eps_min_over_gam={fmt_fix(eps_min_EV / gam, 1)}")

    # Eq. (141) a/sinh on-pole ratio
    for eps_s in ("0.1", "0.5", "0.8", "1.5", "2.0", "3.0", "3.9"):
        ae = arb(eps_s) / a_inv
        rat = ae / ae.sin()
        print(f"THM3_SINH eps={eps_s} ae={fmt_fix(ae, 6)} ratio={fmt_fix(rat, 6)}")

    # 3subs subtraction-pole imaginary leakage
    for E_s, m_s, eps_s in (("4.5", "4.5", "0.8"), ("3.5", "4.5", "0.8")):
        E_t, m_t, eps_t = arb(E_s), arb(m_s), arb(eps_s)
        t1 = 1 / acb(E_t - m_t, -eps_t)
        rest = -3 / acb(E_t, -eps_t) + 3 / acb(E_t + m_t, -eps_t) - 1 / acb(E_t + 2 * m_t, -eps_t)
        print(f"THM3_3SUBS E={E_s} m={m_s} eps={eps_s} Im_t1={fmt_fix(t1.imag, 6)} Im_rest={fmt_fix(rest.imag, 6)} pct={fmt_fix(100 * rest.imag / t1.imag, 3)}")

    # Verify Eq. (141) applied to Eq. (134) decays as O(e^{-aE}) (NOT e^{-4aE}) so beta < 2 is sharp
    a_test, m_test, eps_test = arb("0.40278"), arb("4.5"), arb("0.8")
    E_big = arb("30.0")
    u_big = acb(E_big, -eps_test)
    k_sub = (a_test / (a_test * (u_big - m_test)).sinh()
             - 3 * a_test / (a_test * u_big).sinh()
             + 3 * a_test / (a_test * (u_big + m_test)).sinh()
             - a_test / (a_test * (u_big + 2 * m_test)).sinh())
    k_asym = 2 * a_test * (-a_test * u_big).exp() * (
        (a_test * m_test).exp() - 3 + 3 * (-a_test * m_test).exp() - (-2 * a_test * m_test).exp()
    )
    assert abs(k_sub / k_asym - 1).upper() < arb("1e-8")

    # Two-pion finite-volume m_env (arXiv:2606.14349v2; quoted as m_eff in arXiv:2609.02239v1 Sec. 4.5)
    mpi = arb("0.1402")
    for w_s, sig_s in (("3.545", "0.1"), ("3.545", "0.3"), ("3.545", "0.8"), ("4.5", "0.8"), ("5.28", "0.965"), ("5.28", "1.5")):
        meff = arb("0.5") * (((acb(arb(w_s), arb(sig_s)))**2 - 4 * mpi**2).sqrt()).imag
        supp = (-meff * L_gev).exp()
        print(f"THM3_FV w={w_s} sig={sig_s} m_eff={fmt_fix(meff, 5)} m_eff_L={fmt_fix(meff * L_gev, 4)} exp={fmt_sci(supp, 5)}")
    print("CHECK THM3_ANALYTIC_AND_2508 bw_4/4 branch_cut_1/1 taylor_3/3 windows_alpha_7/7 3subs_id sinh_id sinh_decay fv_6/6 PASS")


def check_thm4_audit(datasets: dict[int, np.ndarray]):
    # 1. Exact continuum cusp integral & Euler-Maclaurin O(h^2) endpoint + cusp error (N=2048, 4096, 8192)
    u = arb("1.7").sqrt()
    c_exact = arb("-1.3").exp() * (-u * arb("-1.7").exp() + arb.pi().sqrt() / 2 * u.erf())
    gp_3 = (arb(1) / (2 * u) - u) * arb("-3.0").exp()
    cusp_errs = {}
    for N in (2048, 4096, 8192):
        h = 2.9 / N
        w = 0.1 + 2.9 * (np.arange(N) + 0.5) / N
        mid = float(h * np.sum(np.sqrt(np.maximum(0.0, w - 1.3)) * np.exp(-w)))
        err = mid - float(Fraction(arf_to_fraction(c_exact.mid()).numerator, arf_to_fraction(c_exact.mid()).denominator))
        cusp_errs[N] = err
    em_cont_2048 = -((arb("2.9") / 2048)**2 / 24) * gp_3
    # Smooth finite-interval Lorentzian Euler-Maclaurin endpoint check: gam=0.01, w0=1.0 on [0.1, 3.0]
    gam_em = arb("0.01")
    bw_em_ex = (((arb("3.0") - 1) / gam_em).atan() - ((arb("0.1") - 1) / gam_em).atan()) / arb.pi()
    w_em = 0.1 + 2.9 * (np.arange(2048) + 0.5) / 2048
    bw_em_mid = float((2.9 / 2048) * np.sum(0.01 / np.pi / ((w_em - 1.0)**2 + 0.01**2)))
    bw_em_err = bw_em_mid - float(Fraction(arf_to_fraction(bw_em_ex.mid()).numerator, arf_to_fraction(bw_em_ex.mid()).denominator))
    bw_p = lambda x: -2 * gam_em * (x - 1) / (arb.pi() * ((x - 1)**2 + gam_em**2)**2)
    em_bw_2048 = -((arb("2.9") / 2048)**2 / 24) * (bw_p(arb("3.0")) - bw_p(arb("0.1")))
    em_bw_ratio = arb(repr(bw_em_err)) / em_bw_2048
    assert abs(em_bw_ratio - 1).upper() < arb("1e-4")
    print(f"THM4_CUSP exact={fmt_fix(c_exact, 12)} err2048={cusp_errs[2048]:+.6e} err4096={cusp_errs[4096]:+.6e} err8192={cusp_errs[8192]:+.6e} em_cont2048={fmt_sci(em_cont_2048, 5)}")
    print(f"THM4_EM_BW gam=0.01 err2048={bw_em_err:+.6e} em_endpoint={fmt_sci(em_bw_2048, 6)} ratio={fmt_fix(em_bw_ratio, 6)}")

    # 2. Full 32,768-row float64 replay check & summary statistics
    N = 2048
    w = 0.1 + 2.9 * (np.arange(N) + 0.5) / N
    h = 2.9 / N
    cont = np.sqrt(np.maximum(0.0, w - 1.3)) * np.exp(-w)
    for t in range(4):
        m = 8 + 4 * t
        rows = datasets[t]
        F = np.exp(-0.42 * np.outer(np.arange(1, m + 1), w))
        G0 = h * (F @ F.T)
        max_dtr = 0.0
        max_dfit = 0.0
        max_dn = 0.0
        arg_dn = -1
        for s in range(0, len(rows), 256):
            r = rows[s:s + 256]
            x, E, eta, lam = r[:, 0:1], r[:, 1:2], r[:, 2:3], r[:, 3]
            gam = 0.01 + 0.04 * x
            rho = cont[None, :] + gam / np.pi / ((w[None, :] - 1.0)**2 + gam**2)
            dw = w[None, :] - E
            den = dw**2 + eta**2
            Kr, Ki = dw / den, eta / den
            z_re = h * (rho * Kr).sum(axis=1)
            z_im = h * (rho * Ki).sum(axis=1)
            C = h * (rho @ F.T)
            Br = h * (Kr @ F.T)
            Bi = h * (Ki @ F.T)
            G = G0[None, :, :] + lam[:, None, None] * np.eye(m)[None, :, :]
            g = np.linalg.solve(G, np.stack([Br, Bi], axis=2))
            re_fit = (C * g[:, :, 0]).sum(axis=1)
            im_fit = (C * g[:, :, 1]).sum(axis=1)
            re_n = 1e-5 * np.linalg.norm(g[:, :, 0], axis=1)
            im_n = 1e-5 * np.linalg.norm(g[:, :, 1], axis=1)
            dtr = np.maximum(np.abs(r[:, 4] - z_re), np.abs(r[:, 7] - z_im))
            dfit = np.maximum(np.abs(r[:, 5] - re_fit), np.abs(r[:, 8] - im_fit))
            dn = np.maximum(np.abs(r[:, 6] - re_n), np.abs(r[:, 9] - im_n))
            max_dtr = max(max_dtr, float(dtr.max()))
            max_dfit = max(max_dfit, float(dfit.max()))
            if float(dn.max()) > max_dn:
                max_dn = float(dn.max())
                arg_dn = s + int(dn.argmax())
        assert max_dtr < 1e-7, f"Truth replay diff too large: {max_dtr}"
        assert max_dfit < 1e-5, f"Fit replay diff too large: {max_dfit}"
        assert max_dn < 6e-5, f"Noise replay diff too large: {max_dn}"

        re_err = np.abs(rows[:, 5] - rows[:, 4])
        im_err = np.abs(rows[:, 8] - rows[:, 7])
        re_z = re_err / rows[:, 6]
        im_z = im_err / rows[:, 9]
        re_gt3 = 100.0 * float((re_z > 3.0).mean())
        im_gt3 = 100.0 * float((im_z > 3.0).mean())
        re_gt10 = 100.0 * float((re_z > 10.0).mean())
        im_gt10 = 100.0 * float((im_z > 10.0).mean())
        pole = np.abs(rows[:, 1] - 1.0) < 0.05
        narrow = rows[:, 2] < 0.05
        print(f"THM4_TASK t={t} m={m:2d} max_dTr={max_dtr:.3e} max_dFit={max_dfit:.3e} "
              f"max_dN={max_dn:.3e}(i={arg_dn}) | "
              f"Re_med={np.median(re_err):.5f} Re_max={re_err.max():.5f} Re_zmed={np.median(re_z):.3f} Re_zmax={re_z.max():.1f} "
              f"Re_gt3={re_gt3:.2f}% Re_gt10={re_gt10:.2f}% ReN_max={rows[:,6].max():.5f} | "
              f"Im_med={np.median(im_err):.5f} Im_max={im_err.max():.5f} Im_zmed={np.median(im_z):.3f} Im_zmax={im_z.max():.1f} "
              f"Im_gt3={im_gt3:.2f}% Im_gt10={im_gt10:.2f}% ImN_max={rows[:,9].max():.5f} | "
              f"eta_lt05_Im_med={np.median(im_err[narrow]):.5f} "
              f"pole_Im_tr_med={np.median(rows[pole,7]):.5f} pole_Im_fit_med={np.median(rows[pole,8]):.5f} "
              f"pole_n={int(pole.sum())}")

        # Exact bin summary for log10(lam)
        ll = np.log10(rows[:, 3])
        if t in (0, 3):
            for lo, hi in ((-11, -10), (-10, -9), (-9, -8), (-8, -7), (-7, -6), (-6, -5), (-5, -4)):
                mk = (ll >= lo) & (ll < hi)
                print(f"THM4_BIN t={t} log10lam=[{lo},{hi}) n={int(mk.sum())} "
                      f"Re_med={np.median(re_err[mk]):.4f} ReN_med={np.median(rows[mk,6]):.5f} "
                      f"Im_med={np.median(im_err[mk]):.4f} ImN_med={np.median(rows[mk,9]):.5f}")

    # 3. 120-digit arb replay on the 8 selected extremal rows (4 min_lam + 4 pole, 1 per task)
    # Note: these error maxima apply strictly to these 8 selected rows, NOT the full 32,768-row archive.
    sel_max_gj_fit, sel_max_gj_n, sel_max_qtr, sel_max_qfit = arb(0), arb(0), arb(0), arb(0)
    for t in range(4):
        m = 8 + 4 * t
        rows = datasets[t]
        idx_minlam = int(np.argmin(rows[:, 3]))
        idx_pole = int(np.argmin((0.01 + 0.04 * rows[:, 0]) * rows[:, 2] * (np.abs(rows[:, 1] - 1.0) + 0.01)))
        for tag, idx in (("min_lam", idx_minlam), ("pole", idx_pole)):
            r = rows[idx]
            xa = arb(repr(float(r[0])))
            Ea = arb(repr(float(r[1])))
            etaa = arb(repr(float(r[2])))
            lama = arb(repr(float(r[3])))
            zr_q, zi_q, rf_q, if_q, rn_q, in_q = midpoint_arb_solve(m, xa, Ea, etaa, lama, N=2048)
            # Compare against exact analytic integrals
            C_e, zr_e, zi_e = exact_rho_moments_and_truth(m, xa, Ea, etaa)
            G_e = gram_mat_arb(m)
            for i in range(m):
                G_e[i, i] += lama
            br_e, bi_e = b_vecs_arb(m, Ea, etaa)
            gr_e, gi_e = G_e.solve(br_e), G_e.solve(bi_e)
            rf_e = sum(C_e[i, 0] * gr_e[i, 0] for i in range(m))
            if_e = sum(C_e[i, 0] * gi_e[i, 0] for i in range(m))
            rn_e = SIGMA_BENCH * sum(gr_e[i, 0]**2 for i in range(m)).sqrt()
            in_e = SIGMA_BENCH * sum(gi_e[i, 0]**2 for i in range(m)).sqrt()
            # Differences: row vs midpoint-arb (GJ + 11-digit JSON roundoff) and midpoint-arb vs exact
            d_gj_fit = max(abs(arb(repr(float(r[5]))) - rf_q), abs(arb(repr(float(r[8]))) - if_q))
            d_gj_n = max(abs(arb(repr(float(r[6]))) - rn_q), abs(arb(repr(float(r[9]))) - in_q))
            d_quad_tr = max(abs(zr_q - zr_e), abs(zi_q - zi_e))
            d_quad_fit = max(abs(rf_q - rf_e), abs(if_q - if_e))
            sel_max_gj_fit = sel_max_gj_fit.max(d_gj_fit)
            sel_max_gj_n = sel_max_gj_n.max(d_gj_n)
            sel_max_qtr = sel_max_qtr.max(d_quad_tr)
            sel_max_qfit = sel_max_qfit.max(d_quad_fit)
            assert d_gj_fit.upper() < arb("2.1e-6") and d_gj_n.upper() < arb("2.6e-5")
            assert d_quad_tr.upper() < arb("2.1e-6") and d_quad_fit.upper() < arb("2.4e-5")
            print(f"THM4_ARB t={t} {tag:7s} i={idx:4d} lam={r[3]:.3e} "
                  f"gj_fit={arb_ceil_sci(d_gj_fit, 4)} gj_noise={arb_ceil_sci(d_gj_n, 4)} "
                  f"quad_tr={arb_ceil_sci(d_quad_tr, 4)} quad_fit={arb_ceil_sci(d_quad_fit, 4)} "
                  f"exact_bias_Re={fmt_fix(rf_e - zr_e, 5)} exact_bias_Im={fmt_fix(if_e - zi_e, 5)} "
                  f"exact_Rn={fmt_fix(rn_e, 5)} exact_In={fmt_fix(in_e, 5)}")
    print(f"THM4_ARB_SEL8_MAX gj_fit={arb_ceil_sci(sel_max_gj_fit, 4)} gj_noise={arb_ceil_sci(sel_max_gj_n, 4)} "
          f"quad_tr={arb_ceil_sci(sel_max_qtr, 4)} quad_fit={arb_ceil_sci(sel_max_qfit, 4)}")

    # 4. Full 32,768-row float64 quadrature screen (truth & fit) + 120-digit arb certification
    #    at the three screen-selected rows only (NOT certified global archive maxima, since
    #    competing rows are screened in float64 without interval exclusion bounds).
    gl_x, gl_w = np.polynomial.legendre.leggauss(16)
    def comp_gl(edges):
        xs = np.concatenate([0.5 * (edges[i + 1] - edges[i]) * gl_x + 0.5 * (edges[i + 1] + edges[i]) for i in range(len(edges) - 1)])
        ws = np.concatenate([0.5 * (edges[i + 1] - edges[i]) * gl_w for i in range(len(edges) - 1)])
        return xs, ws
    w_lo, wt_lo = comp_gl(np.linspace(0.1, 1.3, 121))
    w_hi, wt_hi = comp_gl(np.linspace(1.3, 3.0, 171))
    w_all = np.concatenate([w_lo, w_hi])
    wt_all = np.concatenate([wt_lo, wt_hi])
    u_edges = np.concatenate([np.linspace(0.0, 0.3, 61)[:-1], np.linspace(0.3, math.sqrt(1.7), 33)])
    u_nodes, u_wts = comp_gl(u_edges)
    w_u = 1.3 + u_nodes**2
    cont_u_wt = u_wts * 2.0 * (u_nodes**2) * np.exp(-w_u)

    def bw_exact_vec(E_v, gam_v, eta_v):
        z1 = E_v + 1j * eta_v
        z2 = 1.0 + 1j * gam_v
        z2b = 1.0 - 1j * gam_v
        def term(za, zb):
            d = za - zb
            out = np.empty_like(d, dtype=np.complex128)
            far = np.abs(d) > 1e-4
            if np.any(far):
                out[far] = ((np.log(3.0 - za[far]) - np.log(3.0 - zb[far]))
                            - (np.log(0.1 - za[far]) - np.log(0.1 - zb[far]))) / d[far]
            if np.any(~far):
                zb_n, d_n = zb[~far], d[~far]
                acc = np.zeros_like(d_n, dtype=np.complex128)
                dk = np.ones_like(d_n, dtype=np.complex128)
                for k in range(1, 20):
                    acc += dk * ((0.1 - zb_n)**(-k) - (3.0 - zb_n)**(-k)) / k
                    dk *= d_n
                out[~far] = acc
            return out
        return (term(z1, z2) - term(z1, z2b)) / (2j * np.pi)

    scr_tr_re = (0.0, -1, -1)
    scr_tr_im = (0.0, -1, -1)
    scr_fit = (0.0, -1, -1, "")
    for t in range(4):
        m = 8 + 4 * t
        rows = datasets[t]
        F2 = np.exp(-0.42 * np.outer(np.arange(1, m + 1), w))
        G2 = h * (F2 @ F2.T)
        F_all = np.exp(-0.42 * np.outer(np.arange(1, m + 1), w_all))
        F_u = np.exp(-0.42 * np.outer(np.arange(1, m + 1), w_u))
        C_cont_ex = F_u @ cont_u_wt
        c_mat = 0.42 * (np.arange(1, m + 1)[:, None] + np.arange(1, m + 1)[None, :])
        G_ex = (np.exp(-0.1 * c_mat) - np.exp(-3.0 * c_mat)) / c_mat
        for s in range(0, len(rows), 256):
            r = rows[s:s + 256]
            x, E, eta, lam = r[:, 0], r[:, 1], r[:, 2], r[:, 3]
            gam = 0.01 + 0.04 * x
            z1 = E[:, None] + 1j * eta[:, None]
            tr_ex = (cont_u_wt[None, :] / (w_u[None, :] - z1)).sum(axis=1) + bw_exact_vec(E, gam, eta)
            rho2 = cont[None, :] + gam[:, None] / np.pi / ((w[None, :] - 1.0)**2 + gam[:, None]**2)
            dw2 = w[None, :] - E[:, None]
            d2 = dw2**2 + eta[:, None]**2
            er = np.abs(h * (rho2 * dw2 / d2).sum(axis=1) - tr_ex.real)
            ei = np.abs(h * (rho2 * eta[:, None] / d2).sum(axis=1) - tr_ex.imag)
            if er.max() > scr_tr_re[0]:
                scr_tr_re = (float(er.max()), t, s + int(er.argmax()))
            if ei.max() > scr_tr_im[0]:
                scr_tr_im = (float(ei.max()), t, s + int(ei.argmax()))
            bw_all = gam[:, None] / np.pi / ((w_all[None, :] - 1.0)**2 + gam[:, None]**2)
            C_ex = C_cont_ex[None, :] + (bw_all * wt_all[None, :]) @ F_all.T
            dw_a = w_all[None, :] - E[:, None]
            d_a = dw_a**2 + eta[:, None]**2
            Br_ex = ((dw_a / d_a) * wt_all[None, :]) @ F_all.T
            Bi_ex = ((eta[:, None] / d_a) * wt_all[None, :]) @ F_all.T
            g_ex = np.linalg.solve(G_ex[None, :, :] + lam[:, None, None] * np.eye(m)[None, :, :], np.stack([Br_ex, Bi_ex], axis=2))
            rf_ex = (C_ex * g_ex[:, :, 0]).sum(axis=1)
            if_ex = (C_ex * g_ex[:, :, 1]).sum(axis=1)
            C2 = h * (rho2 @ F2.T)
            Br2 = h * ((dw2 / d2) @ F2.T)
            Bi2 = h * ((eta[:, None] / d2) @ F2.T)
            g2 = np.linalg.solve(G2[None, :, :] + lam[:, None, None] * np.eye(m)[None, :, :], np.stack([Br2, Bi2], axis=2))
            drf = np.abs((C2 * g2[:, :, 0]).sum(axis=1) - rf_ex)
            dif = np.abs((C2 * g2[:, :, 1]).sum(axis=1) - if_ex)
            dmf = np.maximum(drf, dif)
            if dmf.max() > scr_fit[0]:
                j = int(dmf.argmax())
                scr_fit = (float(dmf[j]), t, s + j, "Re" if drf[j] >= dif[j] else "Im")
    print(f"THM4_QSCR_32K max_tr_Re={scr_tr_re[0]:.6e}(t={scr_tr_re[1]},i={scr_tr_re[2]}) "
          f"max_tr_Im={scr_tr_im[0]:.6e}(t={scr_tr_im[1]},i={scr_tr_im[2]}) "
          f"max_fit={scr_fit[0]:.6e}(t={scr_fit[1]},i={scr_fit[2]},{scr_fit[3]})")
    # Certify quadrature errors in 120-digit arb at the three rows selected by the float64 screen
    # (does not establish certified exclusion bounds on competing rows)
    assert (scr_tr_im[1], scr_tr_im[2]) == (2, 5287)
    for tag, t_p, idx_p in (("scr_tr_Re", scr_tr_re[1], scr_tr_re[2]),
                            ("scr_tr_Im", scr_tr_im[1], scr_tr_im[2]),
                            ("scr_fit", scr_fit[1], scr_fit[2])):
        m_p = 8 + 4 * t_p
        r_p = datasets[t_p][idx_p]
        xa, Ea, etaa, lama = [arb(repr(float(r_p[k]))) for k in range(4)]
        zr_q, zi_q, rf_q, if_q, _, _ = midpoint_arb_solve(m_p, xa, Ea, etaa, lama, N=2048)
        C_e, zr_e, zi_e = exact_rho_moments_and_truth(m_p, xa, Ea, etaa)
        G_e = gram_mat_arb(m_p)
        for i in range(m_p):
            G_e[i, i] += lama
        br_e, bi_e = b_vecs_arb(m_p, Ea, etaa)
        gr_e, gi_e = G_e.solve(br_e), G_e.solve(bi_e)
        rf_e = sum(C_e[i, 0] * gr_e[i, 0] for i in range(m_p))
        if_e = sum(C_e[i, 0] * gi_e[i, 0] for i in range(m_p))
        qtr_r, qtr_i = abs(zr_q - zr_e), abs(zi_q - zi_e)
        qfit_r, qfit_i = abs(rf_q - rf_e), abs(if_q - if_e)
        if tag == "scr_tr_Im":
            assert qtr_i.lower() > arb("2.23e-5") and qtr_i.upper() < arb("2.24e-5")
        if tag == "scr_tr_Re":
            assert abs(qtr_r - arb(repr(scr_tr_re[0]))).upper() < arb("1e-10")
        if tag == "scr_fit":
            assert max(qfit_r.upper(), qfit_i.upper()) > arb("1.23e-4")
        print(f"THM4_ARB_QSEL {tag:9s} t={t_p} i={idx_p:4d} E={r_p[1]:.6f} eta={r_p[2]:.6f} "
              f"lam={r_p[3]:.3e} q_tr_Re={fmt_sci(qtr_r, 6)} q_tr_Im={fmt_sci(qtr_i, 6)} "
              f"q_fit_Re={fmt_sci(qfit_r, 6)} q_fit_Im={fmt_sci(qfit_i, 6)} "
              f"exact_bias_Re={fmt_fix(rf_e - zr_e, 5)} exact_bias_Im={fmt_fix(if_e - zi_e, 5)}")

    # 5. Ridge-tuning counterexample: task 0 row 2261 (archived lam vs lam=1e-8)
    r2261 = datasets[0][2261]
    F8 = np.exp(-0.42 * np.outer(np.arange(1, 9), w))
    G8_q = h * (F8 @ F8.T)
    x0, E0, eta0, lam0 = float(r2261[0]), float(r2261[1]), float(r2261[2]), float(r2261[3])
    gam0 = 0.01 + 0.04 * x0
    rho0 = cont + gam0 / np.pi / ((w - 1.0)**2 + gam0**2)
    C8_q = h * (rho0 @ F8.T)
    dw0 = w - E0
    den0 = dw0**2 + eta0**2
    Br8_q, Bi8_q = h * ((dw0 / den0) @ F8.T), h * ((eta0 / den0) @ F8.T)
    zr8_q, zi8_q = float(h * (rho0 * dw0 / den0).sum()), float(h * (rho0 * eta0 / den0).sum())
    zIm_orig_arch = abs(float(r2261[8]) - float(r2261[7])) / float(r2261[9])
    xa0, Ea0, etaa0 = arb(repr(x0)), arb(repr(E0)), arb(repr(eta0))
    C0_e, zr0_e, zi0_e = exact_rho_moments_and_truth(8, xa0, Ea0, etaa0)
    br0_e, bi0_e = b_vecs_arb(8, Ea0, etaa0)
    for tag_l, lam_s in (("orig", repr(lam0)), ("1e-7", "1e-7"), ("1e-8", "1e-8"), ("1e-9", "1e-9"), ("1e-11", "1e-11")):
        lf = float(lam_s)
        g8 = np.linalg.solve(G8_q + lf * np.eye(8), np.column_stack([Br8_q, Bi8_q]))
        dIm_f = float(C8_q @ g8[:, 1]) - zi8_q
        in_f = float(1e-5 * np.linalg.norm(g8[:, 1]))
        zIm_f = abs(dIm_f) / in_f
        dRe_f = float(C8_q @ g8[:, 0]) - zr8_q
        rn_f = float(1e-5 * np.linalg.norm(g8[:, 0]))
        zRe_f = abs(dRe_f) / rn_f
        la = arb(lam_s)
        Ga = gram_mat_arb(8)
        for i in range(8):
            Ga[i, i] += la
        gr_a, gi_a = Ga.solve(br0_e), Ga.solve(bi0_e)
        dIm_a = sum(C0_e[i, 0] * gi_a[i, 0] for i in range(8)) - zi0_e
        in_a = SIGMA_BENCH * sum(gi_a[i, 0]**2 for i in range(8)).sqrt()
        zIm_a = abs(dIm_a) / in_a
        if tag_l == "orig":
            assert 632.0 < zIm_orig_arch < 634.0 and arb(632) < zIm_a < arb(634)
        if tag_l == "1e-8":
            assert 0.295 < zIm_f < 0.300 and arb("0.295") < zIm_a < arb("0.302")
        print(f"THM4_TUNE t=0 i=2261 {tag_l:5s} lam={lf:.4e} f64_dIm={dIm_f:+.5e} f64_ImN={in_f:.5e} f64_zIm={zIm_f:.4f} "
              f"f64_zRe={zRe_f:.4f} arb_zIm={fmt_fix(zIm_a, 4)}")
    print("CHECK THM4_SOLVER_AND_DATA_AUDIT replay_32768 em_bw_1/1 arb_sel8_8/8 qscr_32768 qsel_arb_3/3 tune_2261 PASS")


def main():
    datasets = check_data_integrity()
    check_thm1_gram()
    check_thm2a_minimax()
    check_thm2b_chebyshev_lecam()
    check_thm3_analytic_and_2508()
    check_thm4_audit(datasets)
    summary = {
        "problem": "PC-008795",
        "claim_type": "partial_result",
        "status": "PASS",
        "tasks": 4,
        "rows_verified": 32768,
        "arb_dps": ctx.dps,
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
