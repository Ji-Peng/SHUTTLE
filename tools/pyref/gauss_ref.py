#!/usr/bin/env python3
"""gauss_ref.py -- SampleY (exp63 Q63 + single-stream pool format) and ExpandS
(keygen noise) sampler mirrors for the SHUTTLE Python reference.

Byte/value-exact to:
  - ref/approx_exp.h / tools/approx_exp_poly.h  (shuttle_exp63_thr)
  - ref/sampler.h / ref/sampler.c               (gauss_pool_load, sampler_sigma2,
                                                 gauss_finalize_batch)
  - ref/polyvec.h / ref/polyvec.c               (sample_y_stream, noise_minibatch)
"""
import os
import re

from sampler_ref import cdt_scan96, rcdt_tables
import xof_ref

_HERE = os.path.dirname(os.path.abspath(__file__))
_TOOLS = os.path.normpath(os.path.join(_HERE, ".."))
EXP_H = os.path.join(_TOOLS, "approx_exp_poly.h")

_M32 = (1 << 32) - 1
_M64 = (1 << 64) - 1

_EXP63 = None


def _load_exp63():
    global _EXP63
    if _EXP63 is None:
        txt = open(EXP_H).read()

        def u64_macro(name):
            m = re.search(rf"#\s*define\s+{name}\s+UINT64_C\((0x[0-9A-Fa-f]+|\d+)\)", txt)
            assert m, f"missing {name} in {EXP_H}"
            return int(m.group(1), 0)

        def int_macro(name):
            m = re.search(rf"#\s*define\s+{name}\s+(\d+)", txt)
            assert m, f"missing {name} in {EXP_H}"
            return int(m.group(1))

        def u64_array(name):
            m = re.search(rf"{name}\[\d+\]\s*=\s*\{{(.*?)\}};", txt, re.S)
            assert m, f"missing {name} in {EXP_H}"
            return [int(v, 0) for v in re.findall(r"UINT64_C\((0x[0-9A-Fa-f]+|\d+)\)", m.group(1))]

        _EXP63 = {
            "BETA": int_macro("SHUTTLE_EXP63_BETA"),
            "B": int_macro("SHUTTLE_EXP63_B"),
            "DEG": int_macro("SHUTTLE_EXP63_DEGREE"),
            "I80": u64_macro("SHUTTLE_EXP63_I80"),
            "RCP": u64_macro("SHUTTLE_EXP63_RCP"),
            "LB": u64_macro("SHUTTLE_EXP63_LB"),
            "T": u64_array("SHUTTLE_EXP63_T"),
            "C": u64_array("SHUTTLE_EXP63_C"),
        }
    return _EXP63


def _mulh3(a, b):
    ah, al = (a >> 32) & _M32, a & _M32
    bh, bl = (b >> 32) & _M32, b & _M32
    return (ah * bh + ((ah * bl) >> 32) + ((al * bh) >> 32)) & _M64


def shuttle_gauss_a_q60(x, y):
    c = _load_exp63()
    num = (y & 0xFF) * ((y & 0xFF) + (x << 9))
    return (num * c["I80"]) >> 20


def shuttle_approx_exp63(a_q60):
    c = _load_exp63()
    beta = c["BETA"]
    b = c["B"]
    deg = c["DEG"]
    v = (a_q60 >> 32) * (c["RCP"] >> 32)
    m = ((v + (1 << 53) - 1) >> 53) + (b - 1)
    n, j = m >> beta, m & (b - 1)
    x_res = ((m * c["LB"] - (a_q60 << (beta + 4))) >> beta) & _M64
    p = c["C"][deg]
    for k in range(deg - 1, -1, -1):
        p = (_mulh3(p, x_res) + c["C"][k]) & _M64
    w = _mulh3(p, c["T"][j])
    return ((w << 1) & _M64) >> n


def shuttle_exp63_thr(x, y):
    """Exact mirror of ref/approx_exp.h shuttle_exp63_thr(x, y)."""
    return shuttle_approx_exp63(shuttle_gauss_a_q60(x, y))


def _ct_lt_u64(a, b):
    return 1 if (a & _M64) < (b & _M64) else 0


def gauss_finalize(x, y, thr63, u_h, tail_lo, fold_bit, sign_bit):
    """Mirror ref/sampler.c gauss_finalize.  Returns (keep, out_coeff)."""
    cand = (x << 8) | (y & 0xFF)
    u = ((u_h & 0xFF) << 55) | (tail_lo & ((1 << 55) - 1))
    accept = _ct_lt_u64(u, thr63)
    z0 = 1 if cand == 0 else 0
    keep = accept & (1 ^ (z0 & (fold_bit & 1)))
    out = -cand if (sign_bit & 1) else cand
    return keep, out


# ============================================================ #
#  ExpandS noise mini-batch (ref/polyvec.c noise_minibatch)    #
# ============================================================ #
NOISE_BATCH = 32
NOISE_CDT_BYTES = 384
NOISE_TAIL_BYTES = 8
NOISE_MINIBATCH_RAND_BYTES = NOISE_CDT_BYTES + NOISE_TAIL_BYTES


def noise_minibatch(gs, dst, want, Z, entries):
    """Mirror ref/polyvec.c noise_minibatch."""
    gs.ensure(NOISE_MINIBATCH_RAND_BYTES)
    pos = gs.pos
    buf = gs.buf
    mag = cdt_scan96(bytes(buf[pos:pos + NOISE_CDT_BYTES]), Z, entries, NOISE_BATCH)
    tailp = pos + NOISE_CDT_BYTES
    for j in range(NOISE_BATCH):
        f = (buf[tailp + (j >> 2)] >> (2 * (j & 3))) & 3
        reject = (1 if mag[j] == 0 else 0) & (f >> 1)
        r = -mag[j] if (f & 1) else mag[j]
        if len(dst) < want and not reject:
            dst.append(r)
    gs.pos += NOISE_MINIBATCH_RAND_BYTES


# ============================================================ #
#  SampleY single-stream pool format (ref/sampler.h, polyvec.c)#
# ============================================================ #
GAUSS_BATCH = 32
SAMPLE_Y_CDT_FRESH_BYTES = 2
SAMPLE_Y_CDT_POOL_BITS = 80
SAMPLE_Y_CDT_RAND_BYTES = GAUSS_BATCH * SAMPLE_Y_CDT_FRESH_BYTES    # 64
SAMPLE_Y_Y_RAND_BYTES = GAUSS_BATCH                                 # 32
SAMPLE_Y_TAIL_FRESH_BYTES = 1
SAMPLE_Y_TAIL_POOL_BITS = 55
SAMPLE_Y_TAIL_RAND_BYTES = GAUSS_BATCH * SAMPLE_Y_TAIL_FRESH_BYTES  # 32
SAMPLE_Y_BATCH_BYTES = (
    SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES + SAMPLE_Y_TAIL_RAND_BYTES
)  # 128

SAMPLE_Y_POOL_S_WORDS = {128: 33, 256: 37, 512: 45}
SAMPLE_Y_POOL_S_WORD_BYTES = 10
SAMPLE_Y_POOL_T_WORDS = {128: 80, 256: 99, 512: 136}
SAMPLE_Y_POOL_T_WORD_BYTES = 7
SAMPLE_Y_POOL_F_WORDS = {128: 1, 256: 1, 512: 2}
SAMPLE_Y_POOL_F_WORD_BYTES = 8


def sample_y_pool_bytes(set_id):
    return (
        SAMPLE_Y_POOL_S_WORDS[set_id] * SAMPLE_Y_POOL_S_WORD_BYTES
        + SAMPLE_Y_POOL_T_WORDS[set_id] * SAMPLE_Y_POOL_T_WORD_BYTES
        + SAMPLE_Y_POOL_F_WORDS[set_id] * SAMPLE_Y_POOL_F_WORD_BYTES
    )


SAMPLE_Y_BATCH_CAP = {128: 73, 256: 120, 512: 231}


class GaussPool:
    """Mirror ref/sampler.h gauss_pool (W_s x 80b CDT + W_t x 55b Bern + W_f fold)."""

    def __init__(self, raw, ws, wt, wf_words):
        s_bytes = ws * SAMPLE_Y_POOL_S_WORD_BYTES
        t_bytes = wt * SAMPLE_Y_POOL_T_WORD_BYTES
        f_bytes = wf_words * SAMPLE_Y_POOL_F_WORD_BYTES
        if len(raw) != s_bytes + t_bytes + f_bytes:
            raise ValueError("GaussPool raw length mismatch")
        self.ws = ws
        self.wt = wt
        self.wf_bits = 64 * wf_words
        self.s = [
            int.from_bytes(raw[10 * k:10 * k + 10], "little")
            for k in range(ws)
        ]
        tp = s_bytes
        tmask = (1 << SAMPLE_Y_TAIL_POOL_BITS) - 1
        self.t = [
            int.from_bytes(raw[tp + 7 * k:tp + 7 * k + 7], "little") & tmask
            for k in range(wt)
        ]
        fp = tp + t_bytes
        self.f = int.from_bytes(raw[fp:fp + f_bytes], "little")
        self.cnt_s = 0
        self.cnt_t = 0
        self.cnt_f = 0
        self.exhausted = 0

    def take_s(self, amb):
        w = self.s[self.cnt_s] if self.cnt_s < self.ws else 0
        if amb:
            if self.cnt_s >= self.ws:
                self.exhausted = 1
            self.cnt_s += 1
        return w

    def take_t(self, amb):
        w = self.t[self.cnt_t] if self.cnt_t < self.wt else 0
        if amb:
            if self.cnt_t >= self.wt:
                self.exhausted = 1
            self.cnt_t += 1
        return w

    def take_f(self, z0):
        b = ((self.f >> self.cnt_f) & 1) if self.cnt_f < self.wf_bits else 0
        if z0:
            if self.cnt_f >= self.wf_bits:
                self.exhausted = 1
            self.cnt_f += 1
        return b


class SampleYStream:
    """Lane-major L x U stream over XOF(0x08 || seedY || LE8(j))."""

    def __init__(self, sha3, seedY, set_id=None):
        if set_id is None:
            set_id = {32: 128, 64: 256, 128: 512}[len(seedY)]
        if sha3:
            self.lanes_n = 8
            if set_id == 128:
                self.unit = 168
                init_fn = xof_ref.xof128_init
            else:
                self.unit = 136
                init_fn = xof_ref.xof256_init
        else:
            self.lanes_n = 16
            self.unit = 128
            init_fn = xof_ref.xof256_init
        self.ctxs = [
            init_fn(sha3, bytes([0x08]) + bytes(seedY) + bytes([j]))
            for j in range(self.lanes_n)
        ]
        self.next_lane = 0
        self.buf = bytearray()
        self.pos = 0

    def ensure(self, need):
        while len(self.buf) - self.pos < need:
            self.buf += self.ctxs[self.next_lane].squeeze(self.unit)
            self.next_lane = (self.next_lane + 1) & (self.lanes_n - 1)

    def read(self, n):
        self.ensure(n)
        out = bytes(self.buf[self.pos:self.pos + n])
        self.pos += n
        return out


def rcdt_values(Z):
    return [r[0] | (r[1] << 32) | (r[2] << 64) for r in Z]


def sample_y_stream_vec(ys, total, cap, Z, ws, wt, wf_words):
    """Mirror ref/polyvec.c sample_y_stream_vec."""
    sign_bytes = (total + 7) // 8
    signs = ys.read(sign_bytes)
    pool_bytes = (
        ws * SAMPLE_Y_POOL_S_WORD_BYTES
        + wt * SAMPLE_Y_POOL_T_WORD_BYTES
        + wf_words * SAMPLE_Y_POOL_F_WORD_BYTES
    )
    pool = GaussPool(ys.read(pool_bytes), ws, wt, wf_words)
    zv = rcdt_values(Z)
    tops = {z >> SAMPLE_Y_CDT_POOL_BITS for z in zv} | {0}

    dst = []
    batches = 0
    while len(dst) < total and batches < cap:
        batch = ys.read(SAMPLE_Y_BATCH_BYTES)
        xs = []
        for j in range(GAUSS_BATCH):
            f = int.from_bytes(batch[2 * j:2 * j + 2], "little")
            low = pool.take_s(f in tops)
            v = (f << SAMPLE_Y_CDT_POOL_BITS) | low
            xs.append(sum(1 for z in zv if v < z))
        yv = batch[64:96]
        thr = [shuttle_exp63_thr(xs[j], yv[j]) for j in range(GAUSS_BATCH)]
        for j in range(GAUSS_BATCH):
            if len(dst) >= total:
                break
            uh = batch[96 + j]
            fold = pool.take_f(xs[j] == 0 and yv[j] == 0)
            tail_lo = pool.take_t(uh == (thr[j] >> SAMPLE_Y_TAIL_POOL_BITS))
            idx = len(dst)
            sgn = (signs[idx >> 3] >> (idx & 7)) & 1
            keep, val = gauss_finalize(
                xs[j], yv[j], thr[j], uh, tail_lo, fold, sgn
            )
            if keep:
                dst.append(val)
        batches += 1

    exhausted = 1 if (pool.exhausted != 0 or len(dst) < total) else 0
    return dst, exhausted


def sample_y_vec(sha3, set_id, seedY, Z, n, kvec):
    ys = SampleYStream(sha3, seedY, set_id)
    total = kvec * n
    flat, exhausted = sample_y_stream_vec(
        ys,
        total,
        SAMPLE_Y_BATCH_CAP[set_id],
        Z,
        SAMPLE_Y_POOL_S_WORDS[set_id],
        SAMPLE_Y_POOL_T_WORDS[set_id],
        SAMPLE_Y_POOL_F_WORDS[set_id],
    )
    if len(flat) < total:
        flat = flat + [0] * (total - len(flat))
    return [flat[i * n:(i + 1) * n] for i in range(kvec)], exhausted


def _selftest():
    t00 = shuttle_exp63_thr(0, 0)
    assert t00 >= (1 << 63), hex(t00)
    tmin = shuttle_exp63_thr(36, 255)
    assert 0 < tmin < (1 << 62), hex(tmin)
    keep, out = gauss_finalize(0, 0, t00, 0, 0, 1, 1)  # fold=1 -> drop z=0
    assert keep == 0 and out == 0
    keep, out = gauss_finalize(0, 0, t00, 0, 0, 0, 0)  # fold=0 -> keep z=0
    assert keep == 1 and out == 0
    print("gauss_ref.py self-test: exp63(0,0)>=2^63, exp63(36,255) small; "
          "gauss_finalize zero-fold OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(_selftest())
