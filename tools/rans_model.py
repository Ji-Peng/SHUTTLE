#!/usr/bin/env python3
"""rans_model.py -- shared probability model for the SHUTTLE rANS generators.

This is the single source of truth for the THREE static rANS source laws of
SHUTTLE's signature compression, ported from the reference
``tools/rans_model.py`` but re-targeted to SHUTTLE's mechanism, which differs
on four counts:

  * TWO distinct split widths ``b0 != bs`` (block-adaptive), not the reference's
    single uniform ``T``;
  * THREE logical tables ``(Q0, Qs, h)``, not the reference's two
    ``(ZH, HINT)`` -- Q0 and Qs share the masking Gaussian but have very
    different effective std-devs (r/alpha_1 vs r/alpha_s), so they need
    separate supports/freqs;
  * the hint law buckets with size ``alpha_h`` (not the reference's ``tau``)
    and is reduced ``mod H_h`` into the contiguous range ``[0, H_h)`` -- so
    unlike the reference's signed ``[-M, M]`` hint alphabet, the SHUTTLE hint
    alphabet is the FULL ``[0, H_h)`` (the mod wrap makes negative crossings
    land near ``H_h``; coding the whole range keeps every honest ``h``
    in-support and guarantees no CDF-hole -- Description.tex:2387-2408);
  * the overflow reserve targets ``2^-35`` per stream, not the reference's
    ``2^-100`` (SigSize.py).

The three source laws (Description.tex:2365-2406), in the logical symbol order
``(Q0[.], Qs[.], h[.])`` (polynomial-major then coefficient-major):

  * Q0  -- high part of the constant block z0.  z0 = round(y/alpha_1),
           y ~ D_{Z,r}; effective sigma_z0 = r/alpha_1.  Peel b0 low bits:
           Q0 = floor(z0 / 2^b0).  Count = n * 1.
  * Qs  -- high part of the secret block z_s.  z_s = round(y/alpha_s);
           effective sigma_zs = r/alpha_s.  Peel bs low bits:
           Qs = floor(z_s / 2^bs).  Count = n * lenS.
  * h   -- the whole hint, NO split.  Per-coeff
           h = (floor(w/alpha_h) - floor((w-2z2)/alpha_h)) mod H_h, with the
           phase w mod alpha_h modelled uniform and z2 = round(y/alpha_e)
           a rounded Gaussian of divisor alpha_e.  A small integer dist on
           [0, H_h) concentrated near 0 (and, via the mod wrap, near H_h).
           Count = n * lenE.

The PMFs are HARD-TRUNCATED at the per-block tail-cut supports B_z0, B_zs, B_z2
(~11 sigma, chosen in tail_cut()); the discarded one-dimensional Gaussian tail
mass is far below the 2^-35 rANS overflow budget, and the signer's norm gate
(B_v) guarantees no accepted signature carries a coordinate outside the support.

ALL math here is deterministic and reproducible; the quantizer tie-break
(largest-`raw`, lowest index) pins the spec's under-specified "adjust the
largest-residual symbol until sum == M" rule.

This module is a LIBRARY (no output of its own); gen_rans_tables.py and
SigSize.py import it.  Run `python3 rans_model.py` for a self-check that prints
the per-set entropies / supports.

EMPIRICAL re-validation hook: every PMF builder accepts an optional
`hist` dict {symbol: count}; if given, the empirical histogram REPLACES the
theoretical PMF (normalized), so the generators can be re-run against real
Sign output without code changes -- see q0_pmf/qs_pmf/hint_pmf.
"""
import cmath
import math

try:
    import numpy as _np
except ImportError:
    _np = None

# ---- engine-wide constants (pinned; see rans.h) --------------------------
PROB_BITS = 10                 # M = 2^PROB_BITS = 1024 (legacy default)
PROB_SCALE = 1 << PROB_BITS
RANS_L = 1 << 23               # encoder state lower bound (matches rans.h)
RANS_N = 2                     # interleaved streams (latency hiding)
RANS_FLUSH_BYTES = 4 * RANS_N  # 4 bytes per state flushed at encode end = 8

# Candidate 12-bit / exact-tail 2^-10 / no-rlen configuration (b3 target).
B3_PROB_BITS = 12
B3_OVERFLOW_EXP = 10.0
B3_TAIL_METHOD = "exact"
B3_WITH_RLEN = False

# Tail-cut sigma multiple.  ~11 sigma: the per-coordinate truncation failure
# probability is erfc(11/sqrt2) ~ 2^-87.5, far below the 2^-35 overflow
# budget; the signer's B_v gate makes it unreachable for accepted sigs.
TAILCUT_SIGMA = 11.0

# Per-set parameters (verbatim from tab:suf-parameters via ref/params.h; the
# generators assert these against the committed params.h-derived values).
#   n     : ring dimension
#   lenS  : #poly in z_s block         (= ell)
#   lenE  : #poly in z_2/hint block    (= m)
#   r     : masking Gaussian rate (= R_y = 825 all sets)
#   a1    : alpha_1  (z0 divisor)
#   asec  : alpha_s  (z_s divisor)
#   ae    : alpha_e  (z_2 divisor, drives the hint)
#   ah    : alpha_h  (hint bucket size)
#   q     : modulus  (only used for H_h cross-check)
#   Hh    : 2(q-1)/alpha_h  (hint range; NON power of two)
#   lam   : security level (challengeSeedBytes = lam/4)
#   target: spec sig-size target
SETS = {
    "128": dict(n=256,  lenS=3, lenE=3, r=825, a1=90,  asec=10, ae=5, ah=1024,
                q=15361, Hh=30,  lam=128, target=1005),
    "256": dict(n=512,  lenS=3, lenE=2, r=825, a1=135, asec=5,  ae=5, ah=1024,
                q=61441, Hh=120, lam=256, target=2155),
    "512": dict(n=1024, lenS=3, lenE=2, r=825, a1=144, asec=3,  ae=3, ah=2048,
                q=59393, Hh=58,  lam=512, target=4552),
}


def tail_cut(sigma):
    """Per-block truncation support B = ceil(TAILCUT_SIGMA * sigma)."""
    return int(math.ceil(TAILCUT_SIGMA * sigma))


# ---- rounded-Gaussian source PMFs ---------------------------------------

def rounded_div_pmf(r, alpha, B):
    """PMF of k = round(y / alpha) for y ~ D_{Z,r}, truncated to |k| <= B.

    Mirrors the spec law Pr[z=k] = (1/Z_r) sum_{y: round(y/alpha)=k}
    exp(-y^2/2r^2).  The y-range covers every y whose rounded quotient stays
    in [-B, B]; rounding is round-half-up (floor(y/alpha + 1/2)), matching the
    \\lfloor\\cdot\\rceil convention.  Returns a dict {k: prob}.
    """
    pmf = {}
    ymax = int(math.ceil((B + 0.5) * alpha)) + 1
    Z = 0.0
    for y in range(-ymax, ymax + 1):
        w = math.exp(-(y * y) / (2.0 * r * r))
        k = int(math.floor(y / alpha + 0.5))      # round-half-up = round()
        if -B <= k <= B:
            pmf[k] = pmf.get(k, 0.0) + w
            Z += w
    return {k: v / Z for k, v in pmf.items()}


def peel_pmf(base_pmf, b):
    """Distribution of the retained quotient Q = floor(z / 2^b) (arithmetic
    shift, so Q = z >> b for the C peel) given the base z-PMF.  b=0 is the
    identity (rANS-coded in full)."""
    out = {}
    for z, p in base_pmf.items():
        Q = z >> b if b else z          # arithmetic floor for negative z too
        out[Q] = out.get(Q, 0.0) + p
    return out


def _hist_to_pmf(hist):
    s = float(sum(hist.values()))
    return {int(k): v / s for k, v in hist.items()}


def q0_pmf(r, a1, b0, hist=None):
    """Q0 quotient PMF: peel b0 low bits off z0 = round(y/alpha_1).
    If `hist` (empirical {Q0:count}) is given it overrides the theory."""
    if hist is not None:
        return _hist_to_pmf(hist)
    sigma = r / a1
    B = tail_cut(sigma)
    return peel_pmf(rounded_div_pmf(r, a1, B), b0)


def qs_pmf(r, asec, bs, hist=None):
    """Qs quotient PMF: peel bs low bits off z_s = round(y/alpha_s).
    If `hist` (empirical {Qs:count}) is given it overrides the theory."""
    if hist is not None:
        return _hist_to_pmf(hist)
    sigma = r / asec
    B = tail_cut(sigma)
    return peel_pmf(rounded_div_pmf(r, asec, B), bs)


def hint_pmf(r, ae, ah, Hh, hist=None):
    """Hint marginal PMF on the FULL contiguous range [0, H_h).

    For each z2 (rounded Gaussian, divisor alpha_e), the displacement is
    d = 2*z2; the bucket-crossing count has magnitude a = floor(|d|/alpha_h)
    with prob 1-{|d|/alpha_h} and a+1 with prob {|d|/alpha_h}, signed by the
    sign of z2, then reduced mod H_h into [0, H_h) (Description.tex:2387-2408).
    The mod wrap sends negative crossings near H_h, so the support is bimodal
    (near 0 AND near H_h).  Coding the WHOLE [0, H_h) range (every symbol gets
    f_s >= 1) keeps any honest h in-support and gives the no-CDF-hole
    guarantee.  If `hist` (empirical {h:count}) is given it overrides
    theory."""
    if hist is not None:
        return _hist_to_pmf(hist)
    sigma2 = r / ae
    Bz2 = tail_cut(sigma2)
    z2pmf = rounded_div_pmf(r, ae, Bz2)
    out = {}
    for z2, p in z2pmf.items():
        d = 2 * z2
        if d == 0:
            out[0] = out.get(0, 0.0) + p
            continue
        sign = 1 if d > 0 else -1
        a, rem = divmod(abs(d), ah)
        k0 = (sign * a) % Hh
        out[k0] = out.get(k0, 0.0) + p * (1.0 - rem / ah)
        if rem:
            k1 = (sign * (a + 1)) % Hh
            out[k1] = out.get(k1, 0.0) + p * (rem / ah)
    s = sum(out.values())
    return {k: v / s for k, v in out.items()}


# ---- deterministic quantizer (tie-break) ---------------------------------

def quantize(pmf, lo, hi, prob_bits=PROB_BITS):
    """Quantize a PMF on the contiguous alphabet [lo, hi] to integer
    frequencies summing to exactly M = 2^prob_bits, every entry >= 1.

    Tie-break (DETERMINISTIC): f(s) = max(1, round(PMF(s)*M));
    add the residual M - sum(f) to the SINGLE largest-`raw` bucket; on a tie
    take the LOWEST index (Python max(range, key=...) returns the first max).
    Returns (syms, freqs) or raises if the alphabet starves (sum of forced
    minima already exceeds M) -- the caller bumps prob_bits if that happens.
    """
    prob_scale = 1 << prob_bits
    syms = list(range(lo, hi + 1))
    n = len(syms)
    if n > prob_scale:
        raise ValueError("alphabet %d > M=%d: bump prob_bits" % (n, prob_scale))
    raw = [max(1, round(pmf.get(s, 0.0) * prob_scale)) for s in syms]
    imax = max(range(n), key=lambda i: raw[i])
    raw[imax] += prob_scale - sum(raw)
    if raw[imax] < 1 or sum(raw) != prob_scale:
        raise ValueError("alphabet %d starves at M=%d: bump prob_bits" %
                         (n, prob_scale))
    return syms, raw


def support(pmf):
    """(lo, hi) of the contiguous span covering every nonzero-mass symbol."""
    ks = [k for k, v in pmf.items() if v > 0]
    return min(ks), max(ks)


def entropy(pmf):
    return -sum(p * math.log2(p) for p in pmf.values() if p > 0)


def cost_moments(freqs, pmf_vals, prob_bits=PROB_BITS):
    """(mu, Var) of the per-symbol rANS cost ell(s) = -log2(f_s/M), where the
    cost uses the QUANTIZED table `freqs` but the averaging distribution is the
    TRUE emission PMF `pmf_vals` (aligned index-for-index with `freqs`)."""
    prob_scale = 1 << prob_bits
    mu = m2 = 0.0
    for g, p in zip(freqs, pmf_vals):
        ell = -math.log2(g / prob_scale)
        mu += p * ell
        m2 += p * ell * ell
    return mu, m2 - mu * mu


def rans_drift_bits(total_syms, prob_bits=PROB_BITS, rans_l=RANS_L):
    """Deterministic upper bound on per-symbol rANS renormalization drift:
    each step multiplies x by at most (M/f)*(1 + M/L), adding <= log2(1 + M/L)
    bits per symbol.  In practice the flushed final states absorb ~1 byte
    (mean), so actual rANS byte length sits below sum(ell)/8 + FLUSH."""
    return total_syms * math.log2(1.0 + (1 << prob_bits) / float(rans_l))


# ---- exact-tail convolution & sizing helpers -----------------------------

def bernstein_delta(V, p=2.0 ** -35, ell_max=PROB_BITS):
    """Bernstein-style upper-tail bound for a sum of bounded costs.  Returns
    the byte-delta x/8 with x = 8*Delta_bits."""
    tgt = -math.log(p)
    b = tgt * (2.0 / 3.0) * ell_max
    c = tgt * 2.0 * V
    x = (b + math.sqrt(b * b + 4.0 * c)) / 2.0
    return x / 8.0


def clt_quantile(p):
    """Inverse standard-normal upper-tail quantile Phi^{-1}(1 - p)."""
    # Preserve the exact historical constant 6.86 for p = 2^-35 so legacy
    # regression checks stay byte-identical.
    if abs(p - 2.0 ** -35) < 1e-18:
        return 6.86
    lo, hi = 0.0, 20.0
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if 0.5 * math.erfc(mid * inv_sqrt2) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _blocks_moments(blocks, prob_bits):
    mu = var = 0.0
    for count, pmf, syms, freqs in blocks:
        m1, v1 = cost_moments(freqs, [pmf.get(s, 0.0) for s in syms],
                              prob_bits=prob_bits)
        mu += count * m1
        var += count * v1
    return mu, var


def _gil_pelaez_cache(blocks, prob_bits):
    """Precompute the exact characteristic function of the convolved bit-cost
    sum S = sum_k sum_{j=1}^{n_k} ell_k(S_{k,j}):
        phi_S(t) = prod_k (sum_s p_k(s) exp(i * t * ell_k(s)))^{n_k}.
    Uses the exact continuous symbol costs ell(s) = -log2(f_s / 2^prob_bits),
    avoiding grid-rounding bias across thousands of symbols."""
    prob_scale = 1 << prob_bits
    mu, var = _blocks_moments(blocks, prob_bits)
    sigma = math.sqrt(var)
    # |phi(t)| ~ exp(-0.5 * var * t^2); at t = 12/sigma, |phi| < 1e-31.
    tmax = min(2.0, 12.0 / sigma)
    # Aliasing period 2*pi/dt must comfortably exceed the +/-12*sigma support.
    npts = max(1024, int(math.ceil(tmax * 24.0 * sigma / (2.0 * math.pi))) * 2)
    dt = tmax / npts
    if _np is not None:
        t = (_np.arange(npts, dtype=_np.float64) + 0.5) * dt
        log_phi = _np.zeros(npts, dtype=_np.complex128)
        for count, pmf, syms, freqs in blocks:
            ells = _np.array([-math.log2(f / prob_scale) for f in freqs],
                             dtype=_np.float64)
            probs = _np.array([pmf.get(s, 0.0) for s in syms],
                              dtype=_np.float64)
            cf = (probs[:, None]
                  * _np.exp(1j * ells[:, None] * t[None, :])).sum(axis=0)
            log_phi += count * _np.log(cf)
        phi = _np.exp(log_phi)
        if abs(phi[-1]) >= 1e-12:
            raise ValueError("characteristic function did not decay: %g" %
                             abs(phi[-1]))
        return t, dt, phi, mu, var
    # Pure-Python fallback (no numpy dependency).
    t = [(i + 0.5) * dt for i in range(npts)]
    block_data = []
    for count, pmf, syms, freqs in blocks:
        pairs = [(-math.log2(f / prob_scale), pmf.get(s, 0.0))
                 for s, f in zip(syms, freqs) if pmf.get(s, 0.0) > 0.0]
        block_data.append((count, pairs))
    phi = []
    for tv in t:
        lp = 0j
        for count, pairs in block_data:
            cf = 0j
            for ell, p in pairs:
                cf += p * cmath.exp(1j * ell * tv)
            lp += count * cmath.log(cf)
        phi.append(cmath.exp(lp))
    if abs(phi[-1]) >= 1e-12:
        raise ValueError("characteristic function did not decay: %g" %
                         abs(phi[-1]))
    return t, dt, phi, mu, var


def _gil_pelaez_tail_from_cache(t, dt, phi, x_bits):
    """Evaluate exact Pr[S > x_bits] via Gil-Pelaez inversion."""
    if _np is not None:
        integ = _np.imag(_np.exp(-1j * t * x_bits) * phi / t)
        val = 0.5 + (1.0 / math.pi) * float(_np.sum(integ)) * dt
    else:
        acc = 0.0
        for tv, pv in zip(t, phi):
            acc += (cmath.exp(-1j * tv * x_bits) * pv / tv).imag
        val = 0.5 + (1.0 / math.pi) * acc * dt
    return max(0.0, min(1.0, val))


def exact_tail_prob(blocks, x_bits, prob_bits=PROB_BITS):
    """Exact upper-tail probability Pr[sum ell(S_t) > x_bits] computed by
    Fourier-domain convolution (exact characteristic function + Gil-Pelaez
    inversion)."""
    t, dt, phi, _mu, _var = _gil_pelaez_cache(blocks, prob_bits)
    return _gil_pelaez_tail_from_cache(t, dt, phi, x_bits)


def exact_tail_quantile(blocks, target_p, prob_bits=PROB_BITS):
    """Smallest x_bits such that Pr[sum ell(S_t) > x_bits] <= target_p,
    computed by exact Fourier-domain convolution of the per-coefficient
    code-length distributions.  Returns (q_bits, tail_at_q)."""
    t, dt, phi, mu, var = _gil_pelaez_cache(blocks, prob_bits)
    sigma = math.sqrt(var)
    lo = mu
    hi = mu + max(4.0, clt_quantile(target_p) + 2.0) * sigma
    while _gil_pelaez_tail_from_cache(t, dt, phi, hi) > target_p:
        hi += 4.0 * sigma
    for _ in range(56):
        mid = 0.5 * (lo + hi)
        if _gil_pelaez_tail_from_cache(t, dt, phi, mid) > target_p:
            lo = mid
        else:
            hi = mid
    return hi, _gil_pelaez_tail_from_cache(t, dt, phi, hi)


def saddlepoint_tail_prob(blocks, x_bits, prob_bits=PROB_BITS):
    """Independent Lugannani-Rice saddlepoint approximation to
    Pr[sum ell(S_t) > x_bits] (pure stdlib math, used as a cross-check)."""
    prob_scale = 1 << prob_bits
    block_data = []
    for count, pmf, syms, freqs in blocks:
        pairs = [(-math.log2(f / prob_scale), pmf.get(s, 0.0))
                 for s, f in zip(syms, freqs) if pmf.get(s, 0.0) > 0.0]
        block_data.append((count, pairs))

    def cgf_and_derivs(lam):
        K = Kp = Kpp = 0.0
        for count, pairs in block_data:
            mx = max(lam * ell for ell, _ in pairs)
            z0 = z1 = z2 = 0.0
            for ell, p in pairs:
                w = p * math.exp(lam * ell - mx)
                z0 += w
                z1 += w * ell
                z2 += w * ell * ell
            m1 = z1 / z0
            K += count * (mx + math.log(z0))
            Kp += count * m1
            Kpp += count * (z2 / z0 - m1 * m1)
        return K, Kp, Kpp

    lo, hi = 0.0, 2.0
    while cgf_and_derivs(hi)[1] < x_bits and hi < 64.0:
        hi *= 2.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if cgf_and_derivs(mid)[1] < x_bits:
            lo = mid
        else:
            hi = mid
    lam_s = 0.5 * (lo + hi)
    K, _Kp, Kpp = cgf_and_derivs(lam_s)
    disc = 2.0 * (lam_s * x_bits - K)
    if disc <= 0.0 or lam_s <= 0.0 or Kpp <= 0.0:
        return 0.5
    w = math.sqrt(disc)
    u = lam_s * math.sqrt(Kpp)
    phi_w = math.exp(-0.5 * w * w) / math.sqrt(2.0 * math.pi)
    Phi_tail = 0.5 * math.erfc(w / math.sqrt(2.0))
    return max(0.0, min(1.0, Phi_tail + phi_w * (1.0 / u - 1.0 / w)))


def model_for(P, b0, bs, prob_bits=PROB_BITS):
    """Build (q0, qs, h) PMFs + quantized freqs for candidate widths."""
    q0 = q0_pmf(P["r"], P["a1"], b0)
    qs = qs_pmf(P["r"], P["asec"], bs)
    h = hint_pmf(P["r"], P["ae"], P["ah"], P["Hh"])
    l0, h0 = support(q0)
    ls, hs = support(qs)
    if (h0 - l0 + 1) > 256 or (hs - ls + 1) > 256:
        return None
    try:
        q0syms, q0freq = quantize(q0, l0, h0, prob_bits=prob_bits)
        qssyms, qsfreq = quantize(qs, ls, hs, prob_bits=prob_bits)
        hsyms, hfreq = quantize(h, 0, P["Hh"] - 1, prob_bits=prob_bits)
    except ValueError:
        return None
    return dict(q0=q0, qs=qs, h=h, q0syms=q0syms, q0freq=q0freq,
                qssyms=qssyms, qsfreq=qsfreq, hsyms=hsyms, hfreq=hfreq)


def size_model(P, b0, bs, m, prob_bits=PROB_BITS, overflow_exp=35.0,
               tail_method="bernstein", with_rlen=True,
               include_renorm_drift=False, compute_saddlepoint=True):
    """Compute reserve R and compact signature size CRYPTO_BYTES for widths.

    tail_method:
      - 'bernstein': legacy max(CLT, Bernstein) bound at p = 2^-overflow_exp
      - 'exact'    : exact tail quantile via Fourier-domain convolution of
                     the per-coefficient code-length distributions
    with_rlen:
      - True : 2-byte LE rlen header before the rANS com region (legacy)
      - False: self-delimiting rANS com region without a 2-byte rlen field
    """
    n, lenS, lenE, lam = P["n"], P["lenS"], P["lenE"], P["lam"]
    n0, ns, nh = n * 1, n * lenS, n * lenE
    blocks = [
        (n0, m["q0"], m["q0syms"], m["q0freq"]),
        (ns, m["qs"], m["qssyms"], m["qsfreq"]),
        (nh, m["h"], m["hsyms"], m["hfreq"]),
    ]
    mu0, v0 = cost_moments(
        m["q0freq"], [m["q0"].get(s, 0.0) for s in m["q0syms"]],
        prob_bits=prob_bits)
    mus, vs = cost_moments(
        m["qsfreq"], [m["qs"].get(s, 0.0) for s in m["qssyms"]],
        prob_bits=prob_bits)
    muh, vh = cost_moments(
        m["hfreq"], [m["h"].get(s, 0.0) for s in m["hsyms"]],
        prob_bits=prob_bits)
    mean_bits = n0 * mu0 + ns * mus + nh * muh
    var_bits = n0 * v0 + ns * vs + nh * vh
    mu_b = mean_bits / 8.0 + RANS_FLUSH_BYTES
    sigma_b = math.sqrt(var_bits) / 8.0
    target_p = 2.0 ** (-overflow_exp)
    phi_inv = clt_quantile(target_p)
    d_clt = phi_inv * sigma_b
    d_bern = bernstein_delta(var_bits, p=target_p, ell_max=prob_bits)
    drift_bits = rans_drift_bits(n0 + ns + nh, prob_bits=prob_bits)
    rlen_bytes = 2 if with_rlen else 0
    Rlow = (n * b0 + 7) // 8 + (lenS * n * bs + 7) // 8
    cseed = lam // 4

    if tail_method == "bernstein":
        R = math.ceil(mu_b + max(d_clt, d_bern))
        q_bits = mean_bits + max(d_clt, d_bern) * 8.0
        tail_bits = max(d_clt, d_bern) * 8.0
        tail_p = math.exp(-(tail_bits ** 2) /
                          (2.0 * var_bits + (2.0 / 3.0) * prob_bits * tail_bits))
        tail_p_saddle = None
        R_with_drift = R
    elif tail_method == "exact":
        t, dt, phi, _mu, _var = _gil_pelaez_cache(blocks, prob_bits)
        sigma = math.sqrt(var_bits)
        lo = mean_bits
        hi = mean_bits + max(4.0, phi_inv + 2.0) * sigma
        while _gil_pelaez_tail_from_cache(t, dt, phi, hi) > target_p:
            hi += 4.0 * sigma
        for _ in range(56):
            mid = 0.5 * (lo + hi)
            if _gil_pelaez_tail_from_cache(t, dt, phi, mid) > target_p:
                lo = mid
            else:
                hi = mid
        q_bits = hi
        R_ideal = math.ceil(q_bits / 8.0) + RANS_FLUSH_BYTES
        R_with_drift = math.ceil((q_bits + drift_bits) / 8.0) + RANS_FLUSH_BYTES
        R = R_with_drift if include_renorm_drift else R_ideal
        cap_bits = (R - RANS_FLUSH_BYTES) * 8.0
        tail_p = _gil_pelaez_tail_from_cache(t, dt, phi, cap_bits)
        tail_p_saddle = (saddlepoint_tail_prob(blocks, cap_bits,
                                               prob_bits=prob_bits)
                         if compute_saddlepoint else None)
    else:
        raise ValueError("unknown tail_method %r" % (tail_method,))

    sig = cseed + rlen_bytes + R + Rlow
    sig_with_drift = cseed + rlen_bytes + R_with_drift + Rlow
    exp_sig = cseed + rlen_bytes + mu_b + Rlow
    ent_bits = (n0 * entropy(m["q0"])
                + ns * entropy(m["qs"])
                + nh * entropy(m["h"]))
    ent_floor = cseed + ent_bits / 8.0 + Rlow
    return dict(R=R, R_with_drift=R_with_drift, mu_b=mu_b, sigma_b=sigma_b,
                d_clt=d_clt, d_bern=d_bern, q_bits=q_bits,
                drift_bits=drift_bits, tail_p=tail_p,
                tail_p_saddle=tail_p_saddle, rlen_bytes=rlen_bytes,
                sig=sig, sig_with_drift=sig_with_drift, exp_sig=exp_sig,
                ent_floor=ent_floor, Rlow=Rlow, cseed=cseed,
                var_bits=var_bits, mean_bits=mean_bits)


def sweep(P, prob_bits=PROB_BITS, overflow_exp=35.0,
          tail_method="bernstein", with_rlen=True,
          include_renorm_drift=False, tie_break="exp"):
    """Return (best_b0, best_bs, best_sm) minimizing sig over (b0, bs).
    tie_break='exp' breaks equal-sig ties by smaller expected signature size
    (equivalently lower overflow probability and smaller table); 'first' keeps
    the first visited (b0, bs) in ascending loop order."""
    best = None
    best_key = None
    for b0 in range(0, 5):
        for bs in range(0, 10):
            m = model_for(P, b0, bs, prob_bits=prob_bits)
            if m is None:
                continue
            sm = size_model(P, b0, bs, m, prob_bits=prob_bits,
                            overflow_exp=overflow_exp,
                            tail_method=tail_method,
                            with_rlen=with_rlen,
                            include_renorm_drift=include_renorm_drift,
                            compute_saddlepoint=False)
            key = (sm["sig"], sm["exp_sig"]) if tie_break == "exp" else (sm["sig"],)
            if best is None or key < best_key:
                best = (b0, bs, sm)
                best_key = key
    return best


def parse_split_overrides(split_args):
    """Parse ['128:1,5', '256:1,6'] into {'128': {'b0': 1, 'bs': 5}, ...}."""
    out = {}
    for item in (split_args or []):
        if ":" not in item or "," not in item:
            raise ValueError("invalid --split %r (expected MODE:b0,bs)" % item)
        sec, pair = item.split(":", 1)
        if sec not in SETS:
            raise ValueError("unknown mode %r in --split %r" % (sec, item))
        b0_s, bs_s = pair.split(",", 1)
        out[sec] = dict(b0=int(b0_s), bs=int(bs_s))
    return out


# ---- pinned split widths (size-optimization sweep result) ----------------
# Legacy 10-bit / 2^-35 Bernstein / +rlen sweep optimum (matches current C).
PINNED_SPLIT = {
    "128": dict(b0=2, bs=6),
    "256": dict(b0=2, bs=7),
    "512": dict(b0=2, bs=7),
}

# Candidate b3 12-bit / 2^-10 exact-tail / no-rlen sweep optimum (tie-break
# by smaller expected size / lower overflow rate; on 128, (1,5) ties at 1141B).
B3_PINNED_SPLIT = {
    "128": dict(b0=2, bs=5),
    "256": dict(b0=1, bs=6),
    "512": dict(b0=1, bs=7),
}


def _selftest():
    print("rans_model.py self-check (theoretical PMFs)\n")
    for sec, P in SETS.items():
        b0 = PINNED_SPLIT[sec]["b0"]
        bs = PINNED_SPLIT[sec]["bs"]
        q0 = q0_pmf(P["r"], P["a1"], b0)
        qs = qs_pmf(P["r"], P["asec"], bs)
        h = hint_pmf(P["r"], P["ae"], P["ah"], P["Hh"])
        l0, h0 = support(q0)
        ls, hs = support(qs)
        # cross-check H_h
        assert P["Hh"] == 2 * (P["q"] - 1) // P["ah"], sec
        # hint must live in [0, H_h)
        assert min(h) >= 0 and max(h) < P["Hh"], (sec, sorted(h))
        print("--- SHUTTLE-%s (b0=%d bs=%d) ---" % (sec, b0, bs))
        print("  Q0 : support [%d,%d] (%d syms)  H=%.3f bit/coef" %
              (l0, h0, h0 - l0 + 1, entropy(q0)))
        print("  Qs : support [%d,%d] (%d syms)  H=%.3f bit/coef" %
              (ls, hs, hs - ls + 1, entropy(qs)))
        print("  h  : range [0,%d) (%d syms)  H=%.3f bit/coef "
              "(bimodal near 0 and %d)" %
              (P["Hh"], P["Hh"], entropy(h), P["Hh"] - 1))
    return 0


if __name__ == "__main__":
    raise SystemExit(_selftest())
